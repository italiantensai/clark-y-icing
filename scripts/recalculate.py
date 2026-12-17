"""Additional steady cases and dimensional URANS gust/zero-gust controls."""
from pathlib import Path
import argparse,csv,fcntl,hashlib,json,math,os,re,shutil,subprocess,sys
import numpy as np
import study,settle
ROOT=Path(__file__).resolve().parents[1]
C=json.loads((ROOT/'config/study.json').read_text())
EXT=json.loads((ROOT/'config/extensions.json').read_text())
CASES=EXT['geometry_positions_x_c']

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def set_options(text, options):
    for key,value in options.items():
        pat=rf'^{re.escape(key)}\s*=.*$'
        text,n=re.subn(pat,lambda _:f'{key}= {value}',text,flags=re.M)
        if not n:text+=f'\n{key}= {value}\n'
        if n>1:raise ValueError(f'Duplicate option {key}')
    return text

def steady(name):
    c=dict(C,cases=CASES)
    study.settings=lambda:c
    study.prepare(name)
    study.solve(name)
    settle.settle(name)

def dimensional_seed(source, target):
    # SU2 CIncEulerSolver: INITIAL_VALUES uses Lref=1 m, rho_ref=rho, Uref=U.
    rows=[]
    with source.open() as f:
        rd=csv.reader(f,skipinitialspace=True);header=next(rd)
        if header!=['PointID','x','y','Pressure','Velocity_x','Velocity_y','Nu_Tilde']:
            raise ValueError(f'Unexpected steady restart schema: {header}')
        for row in rd:
            if len(row)!=len(header):break
            rows.append([float(x) for x in row])
    a=np.asarray(rows);assert len(a)>100 and np.all(np.isfinite(a))
    a[:,3]*=C['density_kg_m3']*C['speed_m_s']**2
    a[:,4:6]*=C['speed_m_s'];a[:,6]*=C['speed_m_s']
    with target.open('w') as f:
        f.write(','.join('"'+x+'"' if x!='PointID' else x for x in header)+'\n')
        np.savetxt(f,a,delimiter=', ',fmt=['%d']+['%.15e']*6)
    return len(a)

def _unsteady_impl(name,gust,dtstar=.1,endstar=12.,inner=25,label=None,run=True):
    parent=ROOT/'runs'/f'settled_{name}'
    kind='gust' if gust else 'control'
    tag=label or f'{kind}_{name}_dt{dtstar:g}'
    target=ROOT/'runs'/tag;target.mkdir(exist_ok=True)
    from analyze import case_result
    diagnostic,*_=case_result(f'settled_{name}',C)
    if not diagnostic['pilot_checks_passed']:raise ValueError('Steady checks failed')
    shutil.copyfile(parent/'mesh.su2',target/'mesh.su2')
    dimensional_seed(parent/'restart_flow.csv',target/'seed_flow_00000.csv')
    shutil.copyfile(target/'seed_flow_00000.csv',target/'seed_flow_00001.csv')
    U=C['speed_m_s'];chord=C['chord_m'];Ux=U*math.cos(math.radians(C['alpha_deg']))
    dt=dtstar*chord/U;g=EXT['gust'];L=g['full_length_over_c']*chord
    options={'INC_NONDIM':'DIMENSIONAL','TIME_DOMAIN':'YES',
      'TIME_MARCHING':'DUAL_TIME_STEPPING-2ND_ORDER','RESTART_SOL':'YES','RESTART_ITER':'2',
      'TIME_STEP':f'{dt:.16g}','TIME_ITER':str(math.ceil(endstar/dtstar)+1),
      'MAX_TIME':f'{(endstar+dtstar)*chord/U:.16g}','INNER_ITER':str(inner),
      'READ_BINARY_RESTART':'NO','SOLUTION_FILENAME':'seed_flow',
      'CFL_NUMBER':'30','CFL_ADAPT':'NO','CONV_STARTITER':'5','CONV_RESIDUAL_MINVAL':'-7',
      'GRID_MOVEMENT':'NONE','WIND_GUST':'YES','GUST_TYPE':'ONE_M_COSINE',
      'GUST_DIR':'Y_DIR','GUST_AMPL':f'{g["amplitude_over_U"]*U if gust else 0:.16g}',
      'GUST_WAVELENGTH':f'{L:.16g}','GUST_PERIODS':'1',
      'GUST_BEGIN_TIME':f'{g["begin_time_U_over_c"]*chord/U:.16g}',
      'GUST_BEGIN_LOC':f'{-L:.16g}',
      'OUTPUT_FILES':'(RESTART_ASCII, PARAVIEW_ASCII, SURFACE_CSV)',
      'OUTPUT_WRT_FREQ':'50','SCREEN_WRT_FREQ_INNER':str(inner),
      'SCREEN_OUTPUT':'(TIME_ITER, INNER_ITER, CUR_TIME, RMS_PRESSURE, LIFT, DRAG)'}
    # GRID_MOVEMENT=GUST resets the imposed field velocity at each physical step.
    options['GRID_MOVEMENT']='GUST'
    config=set_options(re.sub(r'^ITER=.*\n', '', (parent/'config.cfg').read_text(), flags=re.M),options)
    (target/'config.cfg').write_text(config)
    inputs={f:sha(target/f) for f in ['config.cfg','mesh.su2','seed_flow_00000.csv','seed_flow_00001.csv']}
    metadata=dict(settings=C,shape=name,gust=bool(gust),dtstar=dtstar,endstar=endstar,max_inner=inner,
      dimensional_seed=True,physical_dt_s=dt,parent_sha256={f:sha(parent/f) for f in ['mesh.su2','config.cfg','restart_flow.csv']},
      gust_parameters=g,solver_gust_propagation_speed_m_s=Ux,preparation_fingerprint=hashlib.sha256(config.encode()).hexdigest())
    (target/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    solver=ROOT/'.tools/su2/bin/SU2_CFD';receipt=target/'execution.json'
    if receipt.exists():
      old=json.loads(receipt.read_text())
      if old['inputs']==inputs and old['solver_sha256']==sha(solver) and all((target/f).exists() and sha(target/f)==h for f,h in old['outputs'].items()):
        print(tag,'matching completed run retained');return tag
    receipt.unlink(missing_ok=True)
    print('prepared',tag,'dt_s',dt,'steps',options['TIME_ITER'],flush=True)
    if not run:return tag
    with (target/'solver.log').open('w') as log:
      result=subprocess.run([str(solver),'-t',str(C['threads']),'config.cfg'],cwd=target,stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:raise RuntimeError(f'SU2 failed ({result.returncode}); see {target}/solver.log')
    outputs={f.name:sha(f) for f in target.glob('*') if f.is_file() and f.name.startswith(('flow_','restart_flow_','history'))}
    if not outputs:raise RuntimeError('Expected solver outputs missing')
    receipt.write_text(json.dumps(dict(inputs=inputs,solver_sha256=sha(solver),outputs=outputs),indent=2)+'\n')
    print('completed',tag,flush=True);return tag

def unsteady(name,gust,dtstar=.1,endstar=12.,inner=25,label=None,run=True):
    if name not in CASES:raise ValueError('Unknown geometry')
    if not math.isfinite(dtstar) or dtstar<=0 or not math.isfinite(endstar) or endstar<=2*dtstar or inner<5:
        raise ValueError('Positive time step, end time beyond the seeded states, and at least 5 inner iterations required')
    tag=label or f'{"gust" if gust else "control"}_{name}_dt{dtstar:g}'
    if Path(tag).name!=tag or tag in ('.','..'):raise ValueError('Run label must be a single directory name')
    target=ROOT/'runs'/tag;target.mkdir(exist_ok=True)
    with (target/'.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return _unsteady_impl(name,gust,dtstar,endstar,inner,label,run)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['steady','gust','control']);p.add_argument('--case',choices=list(CASES),required=True)
    p.add_argument('--dtstar',type=float,default=.1);p.add_argument('--endstar',type=float,default=12.);p.add_argument('--inner',type=int,default=25);p.add_argument('--label')
    a=p.parse_args()
    if a.action=='steady':steady(a.case)
    else:unsteady(a.case,a.action=='gust',a.dtstar,a.endstar,a.inner,a.label)

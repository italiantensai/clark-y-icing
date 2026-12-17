"""Check and export expanded steady and paired URANS results, never planned data."""
from pathlib import Path
import argparse,csv,hashlib,json,math,shutil,sys
import numpy as np
import meshio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from scipy.spatial import cKDTree
from analyze import case_result,wall_polygon
from compare_experiment import surface_mask
ROOT=Path(__file__).resolve().parents[1]
C=json.loads((ROOT/'config/study.json').read_text())
CASES=json.loads((ROOT/'config/extensions.json').read_text())['geometry_positions_x_c']
COLORS=['#252525','#0072B2','#D55E00','#009E73','#CC79A7','#E69F00']
OUT=ROOT/'results/2026-12-17';OUT.mkdir(exist_ok=True)

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check_run(run):
    r=json.loads((run/'execution.json').read_text())
    for group in ['inputs','outputs']:
        for file,h in r[group].items():
            if sha(run/file)!=h:raise ValueError(f'Provenance mismatch {run.name}/{file}')
    return r

def history(run):
    files=list(run.glob('history*.csv'))
    if len(files)!=1:raise ValueError(f'Expected one physical history: {run}')
    with files[0].open() as f:
        rows=[{k.strip(' "'):float(v) for k,v in row.items()} for row in csv.DictReader(f,skipinitialspace=True)]
    a=np.array([[r[k] for k in ['Time_Iter','Inner_Iter','CL','CD','rms[P]','rms[U]','rms[V]']] for r in rows])
    if not np.all(np.isfinite(a)) or np.any(np.diff(a[:,0])!=1):raise ValueError('Invalid physical history')
    meta=json.loads((run/'metadata.json').read_text())
    if a[-1,0]<math.ceil(meta['endstar']/meta['dtstar']):raise ValueError('Incomplete physical-time run')
    return a,meta

def triangulation(m):
    cells=[]
    for cell in m.cells:
        if cell.type=='triangle':cells.append(cell.data)
        elif cell.type=='quad':cells.extend([cell.data[:,[0,1,2]],cell.data[:,[0,2,3]]])
    return mtri.Triangulation(m.points[:,0]/C['chord_m'],m.points[:,1]/C['chord_m'],np.vstack(cells))

def flow_panel(m,p,ax,dimensional=False,kind='speed',gust_clock_tU_c=None):
    tri=triangulation(m)
    vel=np.asarray(m.point_data['Velocity'])[:,:2].copy()/(C['speed_m_s'] if dimensional else 1.)
    if gust_clock_tU_c is not None:
        if not dimensional:raise ValueError('Gust reconstruction requires dimensional solver output')
        # FVM prescribes grid velocity = -gust. Convert to the fixed-wing velocity.
        phase=(m.points[:,0]/C['chord_m']+5-math.cos(math.radians(C['alpha_deg']))*(gust_clock_tU_c-2))/5
        vel[:,1]+=np.where((phase>0)&(phase<1)&(gust_clock_tU_c>=2),.05*(1-np.cos(2*np.pi*phase)),0.)
    x=np.linspace(-.12,1.4,400);y=np.linspace(-.22,.36,200);xx,yy=np.meshgrid(x,y)
    ix=mtri.LinearTriInterpolator(tri,vel[:,0]);iy=mtri.LinearTriInterpolator(tri,vel[:,1])
    u,v=ix(xx,yy),iy(xx,yy)
    if kind=='speed':
        h=ax.pcolormesh(xx,yy,np.sqrt(u*u+v*v),vmin=0,vmax=1.8,cmap='viridis',shading='nearest',rasterized=True)
        ax.streamplot(x,y,u.filled(np.nan),v.filled(np.nan),color='white',density=.85,linewidth=.35,arrowsize=.45)
    else:
        _,du_dy=ix.gradient(xx,yy);dv_dx,_=iy.gradient(xx,yy)
        h=ax.pcolormesh(xx,yy,dv_dx-du_dy,vmin=-18,vmax=18,cmap='RdBu_r',shading='nearest',rasterized=True)
    ax.fill(p[:,0],p[:,1],color='#202020',zorder=10)
    ax.set(xlim=(-.12,1.4),ylim=(-.22,.36),xlabel='x/c',ylabel='y/c',aspect='equal')
    return h

def steady_results():
    results={};arrays={};raw={}
    for name in CASES:
        summary,m,p,cp,hist=case_result('settled_'+name,C)
        results[name]=summary;raw[name]=(m,p,cp,hist)
        mask=surface_mask(p,'upper');indices=cKDTree(m.points[:,:2]).query(p*C['chord_m'])[1]
        cf=np.asarray(m.point_data['Skin_Friction_Coefficient'])[indices]
        cf_x=cf[:,0] if cf.ndim==2 else cf
        ordered=np.argsort(p[mask,0]);upper=np.c_[p[mask][ordered],cp[mask][ordered],cf_x[mask][ordered]]
        arrays[name]=dict(upper=upper.tolist(),geometry=np.genfromtxt(ROOT/f'results/geometry_{name}.csv',delimiter=',',skip_header=1).tolist()
                         if (ROOT/f'results/geometry_{name}.csv').exists() else
                         np.genfromtxt(ROOT/f'results/extensions/geometry_{name}.csv',delimiter=',',skip_header=1).tolist(),
                         history=[[r['Inner_Iter'],r['CL'],r['CD'],r['rms[P]']] for r in hist])
    (OUT/'steady_summary.json').write_text(json.dumps(results,indent=2)+'\n')
    fig,axes=plt.subplots(1,2,figsize=(11,4.3))
    labels=['clean','2%','10%','30%','80%','95%']
    for ax,key,title in zip(axes,['cl_total_SU2','cd_total_SU2'],['Lift coefficient CL','Drag coefficient CD']):
        ax.bar(labels,[results[n][key] for n in CASES],color=COLORS);ax.set(ylabel=title);ax.grid(axis='y',alpha=.2)
    fig.suptitle('Steady pilots: U=16.02 m/s, alpha=5 deg, equal-area surrogates');fig.tight_layout();fig.savefig(OUT/'steady_lift_drag.png',dpi=180);plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(10,7))
    for name,color in zip(CASES,COLORS):
        a=np.asarray(arrays[name]['upper']);axes[0].plot(a[:,0],a[:,2],color=color,label=name,lw=1.2)
        axes[1].plot(a[:,0],a[:,3],color=color,label=name,lw=1.1)
    axes[0].invert_yaxis();axes[0].set(ylabel='Upper-surface Cp');axes[0].legend(ncol=3,fontsize=9)
    axes[1].axhline(0,color='black',lw=.6);axes[1].set(xlabel='x/c',ylabel='Streamwise skin friction coefficient Cfx')
    for ax in axes:ax.grid(alpha=.2);ax.set_xlim(0,1)
    fig.tight_layout();fig.savefig(OUT/'steady_cp_friction.png',dpi=180);plt.close(fig)
    for kind in ['speed','vorticity']:
        fig,axes=plt.subplots(3,2,figsize=(12,8))
        for (name,(m,p,*_)),ax in zip(raw.items(),axes.flat):
            h=flow_panel(m,p,ax,kind=kind);ax.set_title(name)
        fig.colorbar(h,ax=axes.ravel().tolist(),label='|u|/U' if kind=='speed' else 'omega_z c/U',shrink=.7,pad=.025,extend='neither' if kind=='speed' else 'both')
        fig.subplots_adjust(left=.06,right=.86,top=.95,bottom=.07,hspace=.6,wspace=.2)
        fig.savefig(OUT/f'steady_{kind}.png',dpi=180);plt.close(fig)
    return results,arrays

def unsteady_results():
    summaries={};histories={};fields={}
    for name in CASES:
        pair={}
        for kind in ['control','gust']:
            run=ROOT/'runs'/f'{kind}_{name}_dt0.1';check_run(run)
            a,meta=history(run);pair[kind]=a
            np.savetxt(OUT/f'{kind}_{name}_history.csv',np.c_[a[:,0]*meta['dtstar'],a[:,2:]],delimiter=',',
                       header='tU_c,CL,CD,rmsP,rmsU,rmsV',comments='')
        if not np.array_equal(pair['control'][:,0],pair['gust'][:,0]):raise ValueError('Unmatched physical times')
        a=pair['gust'];b=pair['control'];t=a[:,0]*meta['dtstar'];delta=a[:,2]-b[:,2]
        pre_gust=float(np.max(np.abs(delta[t<2.])))
        if pre_gust>1e-7:raise ValueError(f'Unexpected forcing response before gust arrival: {name}, {pre_gust}')
        duration=5./math.cos(math.radians(C['alpha_deg']));end=2.+duration
        after=t>end;tol=max(.002,.02*float(np.max(np.abs(delta))))
        recovery=None
        for i in np.where(after)[0]:
            if len(t)-i>=5 and np.all(np.abs(delta[i:])<=tol):recovery=float(t[i]-end);break
        summaries[name]=dict(pre_gust_max_abs_delta_CL=pre_gust,peak_CL=float(np.max(a[:,2])),min_CL=float(np.min(a[:,2])),
          peak_delta_CL=float(np.max(delta)),min_delta_CL=float(np.min(delta)),
          peak_tU_c=float(t[np.argmax(delta)]),final_delta_CL=float(delta[-1]),
          control_CL_range=float(np.ptp(b[:,2])),recovery_after_gust_tU_c=recovery,recovery_tolerance_CL=tol,
          pressure_residual_range=[float(np.min(a[:,4])),float(np.max(a[:,4]))],
          maximum_inner_iterations=meta['max_inner'],dtU_c=meta['dtstar'],
          inner_cap_hit_fraction=float(np.mean(a[:,1]>=meta['max_inner']-1)),
          pressure_target_met_fraction=float(np.mean(a[:,4]<=-7.)),
          physical_gust_duration_s=duration*C['chord_m']/C['speed_m_s'],
          status='URANS pilot; time-step/inner-iteration and grid dependence need assessment')
        histories[name]=dict(t=t.tolist(),CL_gust=a[:,2].tolist(),CL_control=b[:,2].tolist(),delta_CL=delta.tolist(),
                             CD_gust=a[:,3].tolist(),CD_control=b[:,3].tolist())
        if name in ('clean','front','near_trailing'):
            files=sorted((ROOT/'runs'/f'gust_{name}_dt0.1').glob('flow_*.vtk'))
            fields[name]=[str(p.relative_to(ROOT)) for p in files]
    (OUT/'gust_summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    fig,axes=plt.subplots(2,1,figsize=(10,7),sharex=True)
    for name,color in zip(CASES,COLORS):
        h=histories[name];axes[0].plot(h['t'],h['CL_gust'],color=color,label=name)
        axes[1].plot(h['t'],h['delta_CL'],color=color,label=name)
    for ax in axes:
        ax.axvspan(2,end,color='gray',alpha=.12);ax.grid(alpha=.2)
    axes[0].set(ylabel='CL (gust)');axes[0].legend(ncol=3,fontsize=9)
    axes[1].set(xlabel='t U/c',ylabel='CL(gust) - CL(zero-gust control)')
    fig.tight_layout();fig.savefig(OUT/'gust_lift_history.png',dpi=180);plt.close(fig)
    # Snapshots at identical time, not each case's different peak time.
    fig,axes=plt.subplots(3,2,figsize=(12,8))
    for name,row in zip(['clean','front','near_trailing'],axes):
        run=ROOT/'runs'/f'gust_{name}_dt0.1';p=wall_polygon(run/'mesh.su2')/C['chord_m']
        for ax,desired in zip(row,[5.,10.]):
            choices=list(run.glob('flow_*.vtk'))
            path=min(choices,key=lambda f:abs(int(f.stem.split('_')[-1])*.1-desired))
            index=int(path.stem.split('_')[-1])
            m=meshio.read(path);h=flow_panel(m,p,ax,True,'vorticity',index*.1)
            ax.set_title(f'{name}, t U/c={index*.1:g}')
    fig.colorbar(h,ax=axes.ravel().tolist(),label='omega_z c/U',shrink=.7,pad=.025,extend='both')
    fig.subplots_adjust(left=.06,right=.86,top=.95,bottom=.07,hspace=.6,wspace=.2)
    fig.savefig(OUT/'gust_vorticity.png',dpi=180);plt.close(fig)
    return summaries,histories

def main(steady_only=False):
    steady,arrays=steady_results()
    report=dict(settings=C,positions=CASES,steady=steady,steady_arrays=arrays,time_convention='Gust-evaluation time: Time_Iter*dt. Screen Cur_Time has a restart-dependent offset and is not used for the forcing clock.')
    if not steady_only:
        report['gust'],report['gust_histories']=unsteady_results()
        report['refinement']={}
        for name in ['clean','front']:
            a,meta=history(ROOT/'runs'/f'gust_{name}_dt0.05')
            b,_=history(ROOT/'runs'/f'control_{name}_dt0.05')
            for kind in ['gust','control']:check_run(ROOT/'runs'/f'{kind}_{name}_dt0.05')
            if not np.array_equal(a[:,0],b[:,0]):raise ValueError('Refined paired times differ')
            t=a[:,0]*meta['dtstar'];fine=a[:,2]-b[:,2]
            coarse=np.asarray(report['gust_histories'][name]['delta_CL'])
            tc=np.asarray(report['gust_histories'][name]['t'])
            mask=(tc>=t[0]) & (tc<=t[-1])
            sampled=np.interp(tc[mask],t,fine)
            error=sampled-coarse[mask]
            report['refinement'][name]=dict(coarse_t=tc[mask].tolist(),coarse_delta=coarse[mask].tolist(),fine_t=t.tolist(),fine_delta=fine.tolist(),
                max_abs_difference=float(np.max(np.abs(error))),rmse_difference=float(np.sqrt(np.mean(error**2))),
                coarse_peak=float(np.max(coarse[mask])),fine_peak=float(np.max(fine)),
                coarse_dtstar=.1,fine_dtstar=.05,coarse_inner=25,fine_inner=50,
                fine_inner_cap_hit_fraction=float(np.mean(a[:,1]>=49)),
                fine_pressure_target_met_fraction=float(np.mean(a[:,4]<=-7.)),
                qualification='Combined time-step and inner-iteration sensitivity; not an independent temporal convergence proof')
        (OUT/'refinement_summary.json').write_text(json.dumps(report['refinement'],indent=2)+'\n')

    if not steady_only:
        configs=OUT/'configs';configs.mkdir(exist_ok=True)
        manifest={}
        for dt,names in [(.1,list(CASES)),(.05,['clean','front'])]:
            for name in names:
                for kind in ['control','gust']:
                    tag=f'{kind}_{name}_dt{dt:g}';run=ROOT/'runs'/tag
                    receipt=check_run(run)
                    shutil.copyfile(run/'config.cfg',configs/f'{tag}.cfg')
                    manifest[tag]=dict(execution=receipt,metadata=json.loads((run/'metadata.json').read_text()),
                        published_config=f'configs/{tag}.cfg')
        (OUT/'run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (OUT/'presentation_data.json').write_text(json.dumps(report)+'\n')
    print('saved',OUT,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--steady-only',action='store_true');main(p.parse_args().steady_only)

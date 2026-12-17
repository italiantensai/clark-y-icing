"""Publication figures from checked solver output; local experiment files stay private."""
from pathlib import Path
import sys,json,subprocess,numpy as np,meshio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze_expanded import flow_panel,triangulation,check_run
from analyze import wall_polygon
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'.local/presentation_work';OUT.mkdir(exist_ok=True)
LABELS={'clean':'No ice','front':'x/c = 0.10','near_trailing':'x/c = 0.95'}

def main():
 d=json.loads((ROOT/'results/2026-12-17/presentation_data.json').read_text())
 fig,ax=plt.subplots(figsize=(4.5,3.4))
 for n,c in [('clean','#252525'),('front','#D55E00'),('aft','#CC79A7'),('near_trailing','#E69F00')]:
  a=np.asarray(d['steady_arrays'][n]['upper']);ax.plot(a[:,0],a[:,3],color=c,label={'aft':'x/c = 0.80',**LABELS}[n],lw=1.2)
 ax.set(xlim=(.65,1),xlabel='x/c',ylabel='Cfx');ax.axhline(0,color='gray',lw=.7);ax.grid(alpha=.2);ax.legend(fontsize=8)
 fig.tight_layout();fig.savefig(OUT/'friction_detail.png',dpi=200);plt.close(fig)
 fig,axes=plt.subplots(3,1,figsize=(11,5.2))
 for n,ax in zip(LABELS,axes):
  run=ROOT/'runs'/f'settled_{n}';m=meshio.read(run/'flow.vtk');p=wall_polygon(run/'mesh.su2')/.1502
  h=flow_panel(m,p,ax);ax.set(xlim=(-.04,1.3),ylim=(-.06,.15));ax.set_title(LABELS[n],loc='left',fontsize=11)
  ax.set_xlabel('x/c' if n=='near_trailing' else '')
 fig.subplots_adjust(left=.075,right=.87,top=.94,bottom=.10,hspace=.45)
 fig.colorbar(h,ax=axes.tolist(),label='|u|/U',shrink=.75,pad=.025)
 fig.savefig(OUT/'steady_flow_selected.png',dpi=190);plt.close(fig)
 if 'gust' in d:
  fig,axes=plt.subplots(3,2,figsize=(14,5.3))
  actual=[]
  for n,row in zip(LABELS,axes):
   run=ROOT/'runs'/f'gust_{n}_dt0.1';check_run(run);p=wall_polygon(run/'mesh.su2')/.1502
   for ax,target in zip(row,[5.,10.]):
    choices=list(run.glob('flow_*.vtk'));file=min(choices,key=lambda q:abs(int(q.stem.split('_')[-1])*.1-target))
    index=int(file.stem.split('_')[-1]);m=meshio.read(file);h=flow_panel(m,p,ax,True,'vorticity',index*.1)
    ax.set(xlim=(-.04,1.3),ylim=(-.07,.19));ax.set_title(f'{LABELS[n]}, t U/c = {index*.1:g}',loc='left',fontsize=12)
    ax.tick_params(labelsize=9.5)
    if n!='near_trailing':ax.set_xlabel('')
    if target==10.:ax.set_ylabel('')
    actual.append({'case':n,'snapshot':file.name,'gust_clock_tU_c':index*.1})
  fig.subplots_adjust(left=.055,right=.91,top=.94,bottom=.10,hspace=.7,wspace=.16)
  fig.colorbar(h,ax=axes.ravel().tolist(),label='omega_z c/U',shrink=.8,pad=.02,extend='both')
  fig.savefig(OUT/'gust_flow_selected.png',dpi=200);plt.close(fig)
  (OUT/'figure_snapshot_sources.json').write_text(json.dumps(actual,indent=2)+'\n')
 print('Selected presentation figures saved',flush=True)
if __name__=='__main__':
 subprocess.run([sys.executable,str(ROOT/'scripts/check_gust_velocity.py')],check=True)
 main()

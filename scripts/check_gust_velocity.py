"""Check FVM velocity reconstruction against zero velocity at a fixed wing wall."""
from pathlib import Path
import json,math,numpy as np,meshio
from scipy.spatial import cKDTree
from analyze import wall_polygon
ROOT=Path(__file__).resolve().parents[1]
report=[]
for name in ['clean','leading','front','middle','aft','near_trailing']:
 run=ROOT/'runs'/f'gust_{name}_dt0.1'
 for f in sorted(run.glob('flow_*.vtk')):
  index=int(f.stem.split('_')[-1]);tg=index*.1
  m=meshio.read(f);p=wall_polygon(run/'mesh.su2');idx=cKDTree(m.points[:,:2]).query(p)[1]
  v=np.asarray(m.point_data['Velocity'])[idx,:2].copy()
  phase=(p[:,0]/.1502+5-math.cos(math.radians(5))*(tg-2))/5
  w=np.where((phase>0)&(phase<1)&(tg>=2),1.602*.5*(1-np.cos(2*np.pi*phase)),0.)
  raw=float(np.max(np.linalg.norm(v,axis=1)));v[:,1]+=w
  error=float(np.max(np.linalg.norm(v,axis=1)))
  assert error<1e-4,(name,f.name,error)
  report.append(dict(case=name,snapshot=f.name,gust_clock_tU_c=tg,max_raw_wall_speed_m_s=raw,max_fixed_wing_wall_speed_m_s=error))
out=ROOT/'results/2026-12-17/gust_wall_velocity_check.json'
out.write_text(json.dumps(dict(interpretation='FVM fixed-wing velocity = exported velocity + imposed gust',tolerance_m_s=1e-4,checks=report),indent=2)+'\n')
print('FVM wall check: snapshots',len(report),'maximum error m/s',max(r['max_fixed_wing_wall_speed_m_s'] for r in report))

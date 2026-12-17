"""Wait for all requested paired pilots, then analyze only complete receipts."""
from pathlib import Path
import subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1]
CASES=['clean','leading','front','middle','aft','near_trailing']
required=[f'{k}_{c}_dt0.1' for c in CASES for k in ['control','gust']]
required += [f'{k}_{c}_dt0.05' for c in ['clean','front'] for k in ['control','gust']]
started=time.monotonic();last=None
while True:
 missing=[n for n in required if not (ROOT/'runs'/n/'execution.json').exists()]
 if missing!=last:
  print('Remaining unsteady pilots:',len(missing),', '.join(missing),flush=True);last=missing
 if not missing:break
 for p in (ROOT/'.local').glob('*.log'):
  if p.name.startswith(('batch_','refine_')) and 'Traceback' in p.read_text():raise RuntimeError(f'Worker failed; inspect {p}')
 if time.monotonic()-started>14400:raise TimeoutError('Unsteady pilots exceeded 4 h waiting window')
 time.sleep(10)
for args in [['scripts/analyze_expanded.py'],['scripts/presentation_assets.py'],['-m','pytest','-q','tests']]:
 subprocess.run([sys.executable]+args,cwd=ROOT,check=True)
print('CFD analysis complete; ready for slide authoring',flush=True)

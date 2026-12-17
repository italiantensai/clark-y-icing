"""Paired refinement of time step and pseudo-time convergence for two sections."""
from pathlib import Path
import concurrent.futures,subprocess,time
ROOT=Path(__file__).resolve().parents[1]
(ROOT/".local").mkdir(exist_ok=True)
def task(case,kind):
    while not (ROOT/'runs'/f'{kind}_{case}_dt0.1/execution.json').exists():time.sleep(10)
    args=[str(ROOT/'.venv/bin/python'),'scripts/recalculate.py',kind,'--case',case,'--dtstar','.05','--inner','50','--endstar','8']
    p=subprocess.run(args,cwd=ROOT,text=True,capture_output=True)
    (ROOT/'.local'/f'refine_{kind}_{case}.log').write_text(p.stdout+p.stderr)
    if p.returncode:raise RuntimeError(p.stderr[-400:])
    return f'refined {kind} {case} done'
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for f in concurrent.futures.as_completed([pool.submit(task,c,k) for c in ['clean','front'] for k in ['control','gust']]):print(f.result(),flush=True)

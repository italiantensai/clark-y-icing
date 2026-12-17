"""Run paired unsteady pilots with bounded process concurrency."""
from pathlib import Path
import concurrent.futures,json,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1]
(ROOT/".local").mkdir(exist_ok=True)
CASES=['clean','leading','front','middle','aft','near_trailing']
def task(case,kind):
    while not (ROOT/'runs'/f'settled_{case}'/'execution.json').exists():time.sleep(10)
    command=[str(ROOT/'.venv/bin/python'),str(ROOT/'scripts/recalculate.py'),kind,'--case',case,'--dtstar','.1','--inner','25','--endstar','12']
    result=subprocess.run(command,cwd=ROOT,capture_output=True,text=True)
    (ROOT/'.local'/f'batch_{kind}_{case}.log').write_text(result.stdout+result.stderr)
    if result.returncode:raise RuntimeError(f'{kind} {case}: '+result.stderr[-400:])
    return f'{kind} {case} completed'
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        jobs=[pool.submit(task,c,k) for c in CASES for k in ['control','gust']]
        for f in concurrent.futures.as_completed(jobs):print(f.result(),flush=True)

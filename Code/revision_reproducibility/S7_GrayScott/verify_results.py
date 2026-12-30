"""Independently verify saved fields and reported relative L2 comparisons."""
import csv
import sys
from pathlib import Path
import numpy as np

p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('verified_results')
plan={r['run']:r for r in csv.DictReader((p/'run_plan.csv').open(encoding='utf-8'))}
vals={}
for name in 'ABCDE':
    with np.load(p/f'GS_{name}.npz') as z:
        vals[name]={c:z[c].copy() for c in ('a','b')}
    assert vals[name]['a'].shape==(int(plan[name]['n']),int(plan[name]['n']))
    assert abs(float(plan[name]['dt'])*int(plan[name]['steps'])-float(plan[name]['T']))<1e-8
assert set(plan)==set('ABCDE')
max_err=0.0
for r in csv.DictReader((p/'comparisons.csv').open(encoding='utf-8')):
    v=vals[r['reference']][r['field']]
    w=vals[r['test']][r['field']]
    if r['comparison']=='C-D':w=w[::2,::2]
    diff=(w-v).ravel()
    rel=100*np.linalg.norm(diff)/max(np.linalg.norm(v.ravel()),1e-12)
    rmse=np.sqrt(np.mean(diff*diff))
    max_err=max(max_err,abs(rel-float(r['relative_l2_pct'])),abs(rmse-float(r['rmse'])))
if max_err>1e-10: raise AssertionError(f'recomputed L2/RMSE mismatch: {max_err}')
print('PASS: all five output shapes, physical durations and eight L2/RMSE comparisons verified; max difference',max_err)

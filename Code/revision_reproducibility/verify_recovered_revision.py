"""Check recovered numerical evidence without rerunning PDE simulations."""
import csv, gzip, hashlib, json, sys
from pathlib import Path
import numpy as np


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def descriptor(a):
    a=np.asarray(a,dtype=np.float64)
    q=np.clip((a-a.min())/(a.max()-a.min()),0.,1.)
    n=int(np.count_nonzero(np.histogram(q,bins=512,range=(0.,1.))[0]))
    raw=np.rint(q*255.).astype(np.uint8).tobytes(order='C')
    return n,len(gzip.compress(raw,compresslevel=9,mtime=0))/len(raw)


def check(folder, model):
    r=folder/'verified_results'
    m=json.loads((r/'manifest.json').read_text())
    expected=m.get('original_sha256',m.get('source_sha256'))
    src=folder/m.get('original_file',m.get('source_filename'))
    assert sha(src)==expected,(model,'source hash')
    plan={x['run']:x for x in csv.DictReader((r/'run_plan.csv').open())}
    assert set(plan)==set('ABCDE')
    arr={}
    for name,p in plan.items():
        assert abs(float(p['dt'])*int(p['steps'])-float(p['T']))<1e-8
        with np.load(r/f'{model}_{name}.npz',allow_pickle=False) as z:
            for k in ('a','b'):
                a=z[k]; assert a.shape==(int(p['n']),int(p['n'])) and np.isfinite(a).all()
                arr[name,k]=a
    maxerr=0.0
    rows=list(csv.DictReader((r/'comparisons.csv').open()))
    assert len(rows)==8
    for x in rows:
        a=arr[x['reference'],x['field']]; b=arr[x['test'],x['field']]
        if x['comparison']=='C-D':b=b[::2,::2]
        d=b-a
        na,ca=descriptor(a);nb,cb=descriptor(b)
        vals={'rmse':np.sqrt(np.mean(d*d)), 'relative_l2_pct':100*np.linalg.norm(d.ravel())/max(np.linalg.norm(a.ravel()),1e-12),'delta_dnos':nb-na,'delta_dpc':cb-ca,'dpc_reference':ca,'dpc_test':cb}
        for key,value in vals.items():
            err=abs(float(x[key])-float(value));maxerr=max(err,maxerr);assert err<1e-9,(model,x['comparison'],key,err)
    print(f'PASS {model}: original source SHA256, five saved fields (both channels), durations and all 8 L2/RMSE/DNOS/DPC rows; maximum numeric difference={maxerr:.3g}')
    return {'model':model,'parameters':m['parameters'],'seed':m['seed'],'max_absolute_difference':maxerr,'rows':8,'source_sha256':expected}

if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
    results=[check(root/'S7_FHN','FHN'),check(root/'S7_GrayScott','GS')]
    print(json.dumps(results,indent=2))

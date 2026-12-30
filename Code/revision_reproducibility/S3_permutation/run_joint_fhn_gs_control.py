#!/usr/bin/env python3
"""Joint DNOS--DPC histogram-permutation control for FHN and Gray--Scott.

Both PDE generators are the user-provided unchanged originals; this script
uses newly generated 2026-11-21 FHN/GS controlled validation fields stored in
inputs/, not any Turing cellular automaton outputs.

Primary metric definitions match the current Chaos main paper:
 DNOS = occupied bins (B=512) on each separately minmax-normalised real field;
 DPC = gzip level 9 / length of row-major uint8 image, Q=round(255*norm).
Random permutations preserve the real-valued histogram and thus both DNOS
and the quantised-byte histogram exactly. Compression can change through order.

The historical P1 notebook used RGB-colourmap gzip in its feature-extraction
branch and different aggregate bin statistics; its results are not substituted
for the manuscript protocol here.
"""
import argparse
import csv
import gzip
import importlib.util
import json
from pathlib import Path

import numpy as np


def normalized(x):
    x=np.asarray(x,dtype=np.float64)
    if x.ndim != 2 or not np.all(np.isfinite(x)):
        raise ValueError('Expected finite 2D pattern')
    lo,hi=float(x.min()),float(x.max())
    if hi-lo < 1e-12*max(1.,abs(lo),abs(hi)):
        return np.zeros_like(x)
    return (x-lo)/(hi-lo)


def dn512(x_normalized):
    return int(np.count_nonzero(np.histogram(x_normalized,bins=512,range=(0.,1.))[0]))


def quant_u8(x_normalized):
    return np.rint(np.clip(x_normalized,0.,1.)*255.).astype(np.uint8)


def dpc_u8(q):
    b=q.tobytes(order='C')
    return len(gzip.compress(b,compresslevel=9,mtime=0))/len(b)


def evaluate(name,snapshot,field,x,rng,nshuffles):
    nx=normalized(x)
    base_dn=dn512(nx)
    q=quant_u8(nx)
    original_dpc=dpc_u8(q)
    dq=[]
    nf=nx.reshape(-1)
    qcounts=np.bincount(q.reshape(-1),minlength=256)
    for _ in range(nshuffles):
        perm_idx=rng.permutation(nx.size)
        shuffled_float=nf[perm_idx].reshape(nx.shape)
        assert dn512(shuffled_float)==base_dn
        shuffled_q=quant_u8(shuffled_float)
        assert np.array_equal(np.bincount(shuffled_q.reshape(-1),minlength=256),qcounts)
        dq.append(dpc_u8(shuffled_q))
    med=float(np.median(dq))
    row=dict(model=name,snapshot=snapshot,field=field,grid=f'{q.shape[0]}x{q.shape[1]}',
             DNOS_B512=base_dn,DPC_original=original_dpc,
             DPC_shuffled_median=med,DPC_arr_signed=original_dpc-med,
             DPC_shuffled_min=float(np.min(dq)),DPC_shuffled_max=float(np.max(dq)),
             DNOS_shuffled_change=0,nshuffles=nshuffles,
             relative_compression_gain_pct=100*(med-original_dpc)/med)
    return row,dq,nx


def save_csv(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)


def baseline_parity(where,inputs):
    """Optional strict reproduction using the exact, unmodified source kernels."""
    np.random.seed(20261121)
    def load(fname):
        spec=importlib.util.spec_from_file_location('source',str(where/fname))
        src=importlib.util.module_from_spec(spec);spec.loader.exec_module(src)
        return src
    src=load('PDE_FHN_TuringPattern_param_V4.py')
    aa,bb=src.simulate_pattern(1.,30.,.05,2.,width=50,steps=20000,model='FHN')
    with np.load(inputs/'FHN_A.npz',allow_pickle=False) as z:
        err_fhn=max(float(np.max(abs(aa-z['a']))),float(np.max(abs(bb-z['b']))))
    src=load('PDE_GSE_TuringPattern_param.py')
    np.random.seed(20261121)
    aa,bb=src.gs_initialiser((50,50))
    aa,bb=src.update(aa,bb,.16,.08,.04,.06,0.,1.,1.,5000)
    with np.load(inputs/'GS_A.npz',allow_pickle=False) as z:
        err_gs=max(float(np.max(abs(aa-z['a']))),float(np.max(abs(bb-z['b']))))
    if err_fhn>1e-13 or err_gs>1e-13:
        raise RuntimeError(f'Failed source reproduction: FHN={err_fhn}, GS={err_gs}')
    return dict(FHN_max_abs_error=err_fhn,GrayScott_max_abs_error=err_gs)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,default=Path(__file__).resolve().parent/'inputs')
    p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'results')
    p.add_argument('--seed',type=int,default=20261121)
    p.add_argument('--nshuffles',type=int,default=32)
    p.add_argument('--verify-baselines',action='store_true')
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    if args.nshuffles<2: p.error('--nshuffles must be >=2')
    rng=np.random.default_rng(args.seed)
    rows=[]; shuffles=[]; plotted=[]
    for model,abbr in [('FHN','FHN'),('Gray--Scott','GS')]:
        for snap in ['A','D','E']:
            with np.load(args.inputs/f'{abbr}_{snap}.npz',allow_pickle=False) as z:
                for field in ['a','b']:
                    result,dvals,nx=evaluate(model,snap,field,z[field],rng,args.nshuffles)
                    rows.append(result)
                    shuffles += [dict(model=model,snapshot=snap,field=field,permutation=i+1,DPC=d)
                                 for i,d in enumerate(dvals)]
                    if snap in ('A','D') and field=='a': plotted.append(result)
                    # Keep parity with earlier study's RNG stream, which used
                    # one extra display permutation per baseline A field.
                    if snap=='A':rng.permutation(nx.size)
    # Exactly the prior 8-bit noise control, plus continuous noise with B512 occupancy.
    image_noise=rng.integers(0,256,size=(50,50),dtype=np.uint8).astype(float)/255
    x_stripes=np.tile(((np.arange(50)//5)%2).astype(float),(50,1))
    # Old controls were evaluated in this order; preserve their RNG streams.
    for model,x in [('IID 8-bit noise',image_noise),('Synthetic stripes',x_stripes)]:
        result,dvals,nx=evaluate(model,'synthetic','u',x,rng,args.nshuffles)
        rows.append(result)
        shuffles += [dict(model=model,snapshot='synthetic',field='u',permutation=i+1,DPC=d)
                     for i,d in enumerate(dvals)]
        if model=='IID 8-bit noise':rng.permutation(nx.size)
    continuous_noise=np.random.default_rng(args.seed+100).random((50,50))
    result,dvals,_=evaluate('IID continuous noise','synthetic','u',continuous_noise,rng,args.nshuffles)
    rows.append(result)
    shuffles += [dict(model='IID continuous noise',snapshot='synthetic',field='u',permutation=i+1,DPC=d)
                 for i,d in enumerate(dvals)]
    plotted.append(result)
    save_csv(args.out/'joint_DNOS_DPC.csv',rows)
    save_csv(args.out/'permutation_scores.csv',shuffles)
    provenance=dict(seed=args.seed,shuffles=args.nshuffles,
        manuscript_definitions={'DNOS':'512 occupied bins in normalized FLOAT concentration field',
        'DPC':'gzip9 compressed length / original length of quantized row-major uint8 bytes'},
        source='Uploaded unchanged FitzHugh--Nagumo and Gray--Scott PDE Python code',
        models={'FHN':{'Da':1.,'Db':30.,'alpha':.05,'beta':2.,'baseline_T':20.,'width':50},
                'Gray--Scott':{'Da':.16,'Db':.08,'alpha':.04,'beta':.06,'baseline_T':5000.,'width':50}},
        snapshots='A=50x50 baseline; D=100x100 refined grid; E=50x50 duration 1.5T; not independent parameter replicates',
        controls='IID 8-bit, IID continuous, synthetic stripes; all synthetic, not PDE model results',
        note='The P1 historical notebook RGB image gzip pipeline differs numerically from the current manuscript per-pattern gzip/uint8 procedure.'
    )
    if args.verify_baselines:provenance['source_baseline_parity']=baseline_parity(Path(__file__).resolve().parent,args.inputs)
    (args.out/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n',encoding='utf-8')
    print('Joint DNOS/DPC original vs matched shuffled medians:')
    for r in rows:
        if r['snapshot'] in ('A','D') or r['model']=='IID continuous noise':
            print(f"{r['model']:21s} {r['snapshot']:9s} {r['field']} {r['grid']:7s} "
                  f"DNOS={r['DNOS_B512']:3d} DPC={r['DPC_original']:.4f} "
                  f"shuffle={r['DPC_shuffled_median']:.4f} delta={r['DPC_arr_signed']:+.4f}")
    if args.verify_baselines:print('Source parity:',provenance['source_baseline_parity'])

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Independent provenance and mathematical checks for Chaos Fig S2.

Reads original sigmoid Turing CA source ZIPs; never modifies them.
Checks archive membership, numerical state shape, spatial constancy,
histogram formulas, and comparisons to the previous reconstructed summary.
This is not a recreation of the unknown historical five-pool S2 code.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile
import numpy as np

BINS=(32,64,128,256,512,1024)

def sha256_file(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--archives',nargs='+',required=True)
    ap.add_argument('--out',required=True)
    ap.add_argument('--prior-summary',default=None)
    args=ap.parse_args()
    output=Path(args.out);output.mkdir(parents=True,exist_ok=True)
    all_summary=[];arch_meta=[];pair_missing=[]; errors=[]
    for archive in map(Path,args.archives):
        with ZipFile(archive) as z:
            members=z.namelist()
            states=sorted(n for n in members if '/states/' in n and n.endswith('.txt'))
            images={n.replace('/images/','/states/').replace('.png','.txt') for n in members if '/images/' in n and n.endswith('.png')}
            pair_missing.extend(sorted(set(states)^images))
            pools=sorted(set(n.split('/')[0] for n in states))
            arch_meta.append({'archive':archive.name,'sha256':sha256_file(archive),'pools':pools,'state_files':len(states),'image_files':len(images)})
            for pool in pools:
                names=[n for n in states if n.startswith(pool+'/')]
                accum=np.zeros((len(BINS),2),dtype=np.float64)
                min_uniform=0;nonfinite=0;badshape=0;badscale=0
                for name in names:
                    # independent implementation: direct numpy histogram each B
                    x=np.fromstring(z.read(name).decode('utf-8'),sep=' ',dtype=np.float64)
                    if x.size!=6400:
                        badshape+=1;errors.append((name,'size='+str(x.size)));continue
                    if not np.all(np.isfinite(x)):
                        nonfinite+=1;errors.append((name,'nonfinite'));continue
                    if x.min()<0 or x.max()>1:
                        badscale+=1;errors.append((name,'out of [0,1]'));continue
                    if x.max()==x.min():min_uniform+=1
                    for j,B in enumerate(BINS):
                        # np.histogram directly, independent of previous 1024-bin aggregation
                        h=np.histogram(x,bins=B,range=(0,1))[0]
                        m=int(np.count_nonzero(h))
                        p=h[h>0]/len(x)
                        effective=float(np.exp(-np.sum(p*np.log(p))))
                        if effective > m+1e-7:
                            errors.append((name,f'inequality violated B={B}'))
                        accum[j,:]+=m/B,effective/B
                n=len(names)
                for j,B in enumerate(BINS):
                    all_summary.append({'pool':pool,'B':B,'n':n,'constant_states':min_uniform,'fraction_constant':min_uniform/n,'occupied_over_B':accum[j,0]/n,'entropy_effective_over_B':accum[j,1]/n,'upper_bound_for_occupied_fraction':1-min_uniform/n+(min_uniform/n)/B})
                print(pool,'n=',n,'constant=',min_uniform,'fraction=',f'{min_uniform/n:.6f}',flush=True)
                if badshape or nonfinite or badscale:
                    errors.append((pool,'badshape '+str(badshape)+' nonfinite '+str(nonfinite)+' scale '+str(badscale)))
    if pair_missing:errors.append(('image-state mismatch',pair_missing[:20]))
    with (output/'verified_pool_occupancy.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(all_summary[0]));w.writeheader();w.writerows(all_summary)
    rows=[]
    for B in BINS:
        data=[row for row in all_summary if row['B']==B]
        occ=np.array([r['occupied_over_B'] for r in data]);eff=np.array([r['entropy_effective_over_B'] for r in data]);upper=np.array([r['upper_bound_for_occupied_fraction'] for r in data]);
        rows.append({'B':B,'n_pools':len(data),'n_states':sum(r['n'] for r in data),'mean_occupied_over_B':occ.mean(),'sd_of_pool_means':occ.std(ddof=1),'max_individual_pool_occupied_over_B':occ.max(),'mean_entropy_effective_over_B':eff.mean(),'sd_entropy_effective_pool_means':eff.std(ddof=1),'max_upper_bound_any_full_pool':upper.max()})
    with (output/'verified_11pool_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    prior_check={}
    if args.prior_summary:
        import pandas as pd
        old=pd.read_csv(args.prior_summary)
        for k,curr_col,prior_col in [('occ','mean_occupied_over_B','occ_frac_mean'),('entropy','mean_entropy_effective_over_B','eff_frac_mean')]:
            diff=[]
            for row in rows:
                p=old[(old['selection']=='all') & (old['B']==row['B']) & (old['measure']==prior_col)]
                if len(p)!=1:
                    errors.append(('prior summary missing entry',row['B'],prior_col));continue
                diff.append(abs(float(p['mean_of_pool_means'].iloc[0])-row[curr_col]))
            prior_check[k+'_max_abs_mean_difference']=max(diff) if diff else None
    findings={'source_archives':arch_meta,'num_pools':len(all_summary)//len(BINS),'num_states':sum(row['n'] for row in all_summary if row['B']==32),'constant_states':sum(row['constant_states'] for row in all_summary if row['B']==32),'errors':errors[:20],'image_state_pairs_missing_count':len(pair_missing),'prior_check':prior_check,'math_proof':'For each state with B bins, 1 <= N_occ(B) <= B; for a constant state N_occ(B)=1. If f is fraction constant in a complete pool, mean(N_occ/B) <= f/B+(1-f). For any choice of five complete source pools, their mean cannot exceed max_{pools} of this bound. Also by entropy support inequality, exp(H_B)<=N_occ(B) for every state.','historical_S2_notes':'Original figure approximate blue value at B=32 is 0.69; exact calculation/normalization/five-pool IDs unavailable. The bound at B=32 is calculated here for all pools. No claim that the original figure was computed using this formula.'}
    (output/'verified_provenance.json').write_text(json.dumps(findings,indent=2))
    print('MAX ORIGINAL-RECON diff',prior_check)
    print('MAX bound at B32',[r for r in rows if r['B']==32][0]['max_upper_bound_any_full_pool'])
    print('ERRORS',errors[:3])
if __name__=='__main__':main()

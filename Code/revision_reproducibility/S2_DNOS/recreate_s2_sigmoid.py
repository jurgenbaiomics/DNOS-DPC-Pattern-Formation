#!/usr/bin/env python3
"""Reconstruct an explicitly defined S2-like bin-sensitivity diagnostic.

Sources: numeric 80 x 80 sigmoid Turing CA states from the specified ZIP files.
Does not alter input files or run CA simulations. The historical five-pool
selection and bin-free KDE estimator are unavailable; no attempt is made to
claim an exact reconstruction of those quantities.
"""
import argparse
import csv
import io
import json
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np

BINS = (32,64,128,256,512,1024)

def score(field):
    if field.size != 6400:
        raise ValueError(f"unexpected field length {field.size}")
    if not np.isfinite(field).all():
        raise ValueError("nonfinite values")
    if field.min() < -1e-10 or field.max() > 1+1e-10:
        raise ValueError("values outside [0,1]")
    # Exact equal-width histogram of the saved numerical states.
    h1024 = np.bincount(np.clip((field*1024).astype(np.int32),0,1023), minlength=1024)
    out = []
    for B in BINS:
        counts = h1024.reshape(B, 1024 // B).sum(axis=1)
        nocc = int(np.count_nonzero(counts))
        p = counts[counts>0]/float(field.size)
        h = float(-np.sum(p*np.log(p)))
        out.append((nocc, float(np.exp(h))))
    return out

def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--archives',nargs='+',required=True)
    pa.add_argument('--out',required=True)
    args=pa.parse_args()
    dest=Path(args.out); dest.mkdir(parents=True,exist_ok=True)
    numeric=defaultdict(list); errors=[]; seen=set(); files_seen=0
    catalog=[]
    for pth in args.archives:
        with ZipFile(pth) as z:
            names=sorted(n for n in z.namelist() if '/states/' in n and n.endswith('.txt'))
            for path in names:
                pool = path.split('/')[0]
                key=(pool,Path(path).name)
                if key in seen:
                    raise ValueError('duplicate key '+str(key))
                seen.add(key)
                values=np.fromstring(z.read(path).decode('utf-8'),sep=' ',dtype=np.float64)
                try:
                    results=score(values)
                except Exception as e:
                    errors.append((path,str(e)))
                    continue
                vmax=float(values.max()); vmin=float(values.min()); span=vmax-vmin
                numeric[pool].append((path, span, len(np.unique(values))==1, results))
                files_seen+=1
            catalog.append({'archive':str(pth),'states':len(names), 'pools':sorted({n.split('/')[0] for n in names})})
        print('Processed',Path(pth).name,'files',len(names),'total',files_seen,flush=True)
    print('errors',len(errors))
    if errors:
        print('First errors', errors[:5])
    all_rows=[]; pool_rows=[]
    for pool in sorted(numeric):
        samples=numeric[pool]
        print('pool',pool,'n=',len(samples),'constant=',sum(v[2] for v in samples),'>0.01=',sum(v[1]>=0.01 for v in samples),flush=True)
        for B_idx,B in enumerate(BINS):
            o=np.asarray([v[3][B_idx][0] for v in samples],dtype=float)
            d=np.asarray([v[3][B_idx][1] for v in samples],dtype=float)
            for selection,mask in [('all',np.ones(len(samples),dtype=bool)),('variable_ptp_ge_0.01',np.asarray([v[1]>=0.01 for v in samples]))]:
                if not mask.any():
                    continue
                o_s=o[mask]; d_s=d[mask]
                pool_rows.append({'pool':pool,'selection':selection,'B':B,'n':int(mask.sum()),'occ_mean':float(o_s.mean()),'occ_sd_images':float(o_s.std(ddof=1)) if len(o_s)>1 else 0.0,'occ_frac_mean':float(o_s.mean()/B),'eff_mean':float(d_s.mean()),'eff_sd_images':float(d_s.std(ddof=1)) if len(d_s)>1 else 0.0,'eff_frac_mean':float(d_s.mean()/B)})
        for row in samples:
            all_rows.append({'pool':pool,'file':row[0],'ptp':row[1],'constant':row[2]})
    with open(dest/'per_pool_bin_sensitivity.csv','w',newline='',encoding='utf-8') as fo:
        writer=csv.DictWriter(fo,fieldnames=list(pool_rows[0]));writer.writeheader();writer.writerows(pool_rows)
    with open(dest/'source_state_inventory.csv','w',newline='',encoding='utf-8') as fo:
        writer=csv.DictWriter(fo,fieldnames=list(all_rows[0]));writer.writeheader();writer.writerows(all_rows)
    agg=[]
    for selection in ['all','variable_ptp_ge_0.01']:
        for B in BINS:
            group=[v for v in pool_rows if v['selection']==selection and v['B']==B]
            if not group:continue
            for val in ['occ_frac_mean','eff_frac_mean']:
                weights=np.asarray([g['n'] for g in group],dtype=float)
                ys=np.asarray([g[val] for g in group],dtype=float)
                agg.append({'selection':selection,'B':B,'measure':val,'weighted_mean_over_images':float(np.average(ys,weights=weights)),'mean_of_pool_means':float(ys.mean()),'sd_across_pool_means':float(ys.std(ddof=1)) if len(ys)>1 else 0,'n_pools':len(group),'n_images':int(weights.sum())})
    with open(dest/'S2_two_archive_summary.csv','w',newline='',encoding='utf-8') as fo:
        writer=csv.DictWriter(fo,fieldnames=list(agg[0]));writer.writeheader();writer.writerows(agg)
    report={'inputs':catalog,'total_fields':files_seen,'n_pools':len(numeric),'grid':'80x80','B_values':BINS,'bins':'Equal-width in saved numerical state values on [0,1], endpoint 1 included in last bin','DNOS':'N_occ(B) = count of nonempty intensity bins','normalized_DNOS':'N_occ(B)/B','entropy_effective':'exp(H_B), H_B=-sum p_i ln(p_i)','normalized_entropy_effective':'exp(H_B)/B','selection':'all fields, plus optional clearly marked secondary range>=0.01 field subset','uncertainty':'sample standard deviation across unweighted per-folder means','historical_data_note':'We do not know exact five pools or original bin-free estimator used by old Fig S2. This is a newly reconstructed diagnostic, not exact reproduction.','errors':errors[:10]}
    (dest/'provenance.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(8.1,4.7),dpi=170)
    for m,name,style in [('occ_frac_mean',r'Occupied-bin fraction $N_{\mathrm{occ}}(B)/B$','o-'),('eff_frac_mean',r'Entropy-effective fraction $e^{H_B}/B$','s--')]:
        sub=sorted([r for r in agg if r['selection']=='all' and r['measure']==m],key=lambda r:r['B'])
        xs=np.array([r['B'] for r in sub]); ys=np.array([r['mean_of_pool_means'] for r in sub]); sd=np.array([r['sd_across_pool_means'] for r in sub]);
        l,=ax.plot(xs,ys,style,lw=2,ms=5,label=name)
        ax.fill_between(xs,np.clip(ys-sd,0,1),np.clip(ys+sd,0,1),color=l.get_color(),alpha=0.12,linewidth=0)
    ax.set_xscale('log',base=2);ax.set_xticks(BINS,labels=[str(x) for x in BINS]);ax.set_xlim(29,1150)
    ax.set_ylim(bottom=0,top=None)
    ax.set_ylabel('Mean fraction (0 to 1)');ax.set_xlabel('Number of equal-width bins $B$')
    ax.set_title('Sigmoid Turing CA: bin-resolution sensitivity',pad=12)
    ax.grid(alpha=0.23);ax.legend(fontsize=9,loc='upper right',frameon=False)
    fig.text(0.5,0.005,'11 archived parameter folders; 1,600 states/folder; bands: ±1 SD across folder means',ha='center',va='bottom',fontsize=9)
    fig.tight_layout(rect=[0,0.045,1,1]);fig.savefig(dest/'S2_sigmoid_CA_two_archive_reconstruction.png',dpi=200,bbox_inches='tight');fig.savefig(dest/'S2_sigmoid_CA_two_archive_reconstruction.pdf',bbox_inches='tight');plt.close(fig)
    # Additionally show sensitivity to excluding almost-uniform fields as a secondary QA figure.
    fig,axs=plt.subplots(1,2,figsize=(11,4.4),dpi=160,sharex=True)
    for a,selection,label in zip(axs,['all','variable_ptp_ge_0.01'],['All 17,600 saved states','Spatial range >= 0.01 (QA subset)']):
        for m,name,style in [('occ_frac_mean',r'$N_{\mathrm{occ}}(B)/B$','o-'),('eff_frac_mean',r'$e^{H_B}/B$','s--')]:
            sub=sorted([r for r in agg if r['selection']==selection and r['measure']==m],key=lambda r:r['B'])
            xx=np.array([r['B'] for r in sub]);yy=np.array([r['weighted_mean_over_images'] for r in sub]);
            a.plot(xx,yy,style,label=name,lw=1.8)
        a.set_xscale('log',base=2);a.set_xticks(BINS,labels=[str(b) for b in BINS]);a.set_xlabel('Bin count $B$');a.set_title(label,fontsize=11);a.grid(alpha=0.25);a.legend(loc='upper right',frameon=False)
    axs[0].set_ylabel('Mean fraction')
    fig.suptitle('Diagnostic only: effect of near-uniform endpoints',fontsize=12)
    fig.tight_layout();fig.savefig(dest/'S2_sigmoid_CA_uniformity_diagnostic.png',dpi=180,bbox_inches='tight');plt.close(fig)
    print('outputs',str(dest))

if __name__=='__main__':main()

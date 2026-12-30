#!/usr/bin/env python3
"""Recompute a narrowly scoped P2 Figure S2 and grouped-FHN cluster comparison.

Inputs are historical P1 aggregated table and the independently saved new
representative FHN and Gray--Scott convergence states. No PDE is rerun.
This does NOT validate clustering across original model figure ensembles.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.mixture import GaussianMixture
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, silhouette_score
import zipfile, io, argparse, json

BINS=(32,64,128,256,512,1024)

def source_field(zip_path, model, run):
    fname=f'verified_results/{model}_{run}.npz'
    with zipfile.ZipFile(zip_path) as archive:
        with np.load(io.BytesIO(archive.read(fname))) as arr:
            return arr['a'].copy()

def entropy_counts(field, bins):
    v=np.asarray(field,dtype=np.float64)
    if not np.isfinite(v).all() or v.max()<=v.min():
        raise ValueError('Expected a nonconstant finite image')
    v=(v-v.min())/(v.max()-v.min())
    cnt=np.histogram(v,bins=bins,range=(0,1))[0]
    probs=cnt[cnt>0]/cnt.sum()
    h=float(-np.sum(probs*np.log(probs)))
    return dict(occupied=int(np.count_nonzero(cnt)),
                effective=float(np.exp(h)),
                occupied_fraction=float(np.count_nonzero(cnt)/bins),
                effective_fraction=float(np.exp(h)/bins))

def run(args):
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for model,z in [('FHN',args.fhn),('Gray--Scott',args.gs)]:
        for runid in ('A','D'):
            field=source_field(z,'FHN' if model=='FHN' else 'GS',runid)
            tag=f'{model}, {field.shape[0]}x{field.shape[1]}'
            for b in BINS:
                rows.append(dict(model=model,run=runid,field='a',grid=field.shape[0],
                                 bins=b,**entropy_counts(field,b)))
    bin_df=pd.DataFrame(rows)
    bin_df.to_csv(out/'Figure_S2_actual_data.csv',index=False)
    plt.rcParams.update({'font.size':10})
    fig,axes=plt.subplots(1,2,figsize=(10.2,4.15),layout='constrained',sharex=True)
    for (model,runid,gr),group in bin_df.groupby(['model','run','grid'],sort=False):
        name=f'{model}, {gr}x{gr}'
        axes[0].plot(group.bins,group.occupied_fraction,marker='o',markersize=4,label=name)
        axes[1].plot(group.bins,group.effective_fraction,marker='o',markersize=4,label=name)
    for ax in axes:
        ax.set_xscale('log',base=2)
        ax.set_xticks(BINS,labels=[str(v) for v in BINS])
        ax.set_ylim(0,1.04)
        ax.set_xlabel('Number of equal-width bins B')
        ax.axvline(512,ls=':',lw=0.9,color='0.4')
        ax.grid(alpha=.18)
    axes[0].set_ylabel('Occupied-bin fraction')
    axes[0].set_title(r'(a) $N_{\rm occ}(B)/B$')
    axes[1].set_ylabel('Entropy-effective fraction')
    axes[1].set_title(r'(b) $\exp(H_B)/B$')
    axes[1].legend(loc='lower left',fontsize=7.9,framealpha=.95)
    fig.savefig(out/'FigS2_DNOS_entropy_bin_sensitivity.png',dpi=230,bbox_inches='tight')
    fig.savefig(out/'FigS2_DNOS_entropy_bin_sensitivity.pdf',bbox_inches='tight')
    plt.close(fig)
    df=pd.read_csv(args.cluster_csv)
    if not {'Complexity','# of States'}.issubset(df):
        raise ValueError('Archived grouped feature table lacks required columns')
    X=StandardScaler().fit_transform(df[['Complexity','# of States']].to_numpy())
    ks=range(2,9)
    ks_scores=[(k,silhouette_score(X,KMeans(n_clusters=k,random_state=42,n_init=20).fit_predict(X))) for k in ks]
    best_k=max(ks_scores,key=lambda x:x[1])[0]
    km=KMeans(n_clusters=best_k,random_state=42,n_init=20).fit_predict(X)
    models=[('Gaussian mixture (full covariance)',GaussianMixture(n_components=best_k,random_state=42,n_init=5,reg_covar=1e-5).fit_predict(X)),
            ('Ward hierarchical',AgglomerativeClustering(n_clusters=best_k,linkage='ward').fit_predict(X))]
    comparison=[dict(dataset='P1 archived FHN 400 grouped rows; advanced_4_3',n=len(df),k=best_k,
                     baseline='k-means (random_state=42, n_init=20)',comparison=m,
                     ARI=adjusted_rand_score(km,labels),NMI=normalized_mutual_info_score(km,labels))
                for m,labels in models]
    cdf=pd.DataFrame(comparison)
    cdf.to_csv(out/'Clustering_agreement_grouped_FHN.csv',index=False)
    (out/'clustering_model_choices.json').write_text(json.dumps({
        'input':Path(args.cluster_csv).name,'scope':'historical grouped FHN, not per-pattern full multisystem ensemble',
        'standardisation':'StandardScaler 2 features',
        'k_candidates':{str(k):float(s) for k,s in ks_scores},
        'k_selected':best_k,
        'kmeans':{'random_state':42,'n_init':20},
        'gmm':{'random_state':42,'n_init':5,'covariance_type':'full','reg_covar':1e-5},
        'hierarchical':{'linkage':'ward'}},indent=2)+'\n')
    print('S2 checks:\n',bin_df.query('bins == 512')[['model','grid','occupied','effective','effective_fraction']].to_string(index=False))
    print('Cluster k=',best_k,'results:\n',cdf.to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fhn',default='/mnt/data/Chaos_FHN_New_Sample_Convergence.zip')
    p.add_argument('--gs',default='/mnt/data/Chaos_GS_New_Sample_Convergence.zip')
    p.add_argument('--cluster-csv',default='/mnt/data/DPC_DNOS_Combined_advanced_4_3.csv')
    p.add_argument('--out',default='/mnt/data/Chaos_P2_Targeted_Revision')
    run(p.parse_args())

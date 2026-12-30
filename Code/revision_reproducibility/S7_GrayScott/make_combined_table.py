"""Build a concise joint supplementary table from existing verified results."""
import csv
from pathlib import Path

here=Path(__file__).resolve().parent
fhn_path=here/'fhn_reference_comparisons.csv'
if not fhn_path.exists():
    raise SystemExit('Missing fhn_reference_comparisons.csv: do not invent FHN data.')
fhn=list(csv.DictReader(fhn_path.open(encoding='utf8')))
gs=list(csv.DictReader((here/'verified_results/comparisons.csv').open(encoding='utf8')))

labs={'A-B':r'$A$--$B$ (temporal)', 'B-C':r'$B$--$C$ (temporal)',
      'C-D':r'$C$--$D$ (spatial)', 'A-E':r'$A$--$E$ (duration)'}
fmt=lambda v: '--' if v in ('',None) else f'{float(v):.4g}'
s=[
'% Validated new FHN and Gray--Scott numerical sensitivity samples, not historical Figure 4/5 sweeps.',
 r'\begin{table}[t]',r'\centering',r'\small',r'\setlength{\tabcolsep}{4pt}',
 (r'\caption{Numerical-sensitivity checks for two new structured reaction--diffusion examples. '
  r'FHN: $D_a=1$, $D_b=30$, $\alpha=0.05$, $\beta=2$, $N=50$, $T=20$; '
  r'Gray--Scott: $D_a=0.16$, $D_b=0.08$, $\alpha=0.04$, $\beta=0.06$, $N=50$, $T=5000$. '
  r'The relative $L^2$ differences compare matched snapshots, and $\Delta$DPC and $\Delta$DNOS '
  r'are computed at a common 50$\times$50 observation resolution. '
  r'The spatial comparisons use coarse nodes of the refined grid. '
  r'Duration sensitivity reflects continued physical evolution, not a discretisation error. '
  r'These examples are distinct from the historical parameter sweeps and do not establish '
  r'parameter-uniform convergence.}'),
 r'\begin{tabular}{llrrrrrr}',r'\hline',
 r'Model & Comparison & $L^2_a$(\%) & $L^2_b$(\%) & $\Delta$DPC$_a$ & $\Delta$DPC$_b$ & $\Delta$DNOS$_a$ & $\Delta$DNOS$_b$ \\',
 r'\hline'
]
for model,rows in [('FHN',fhn),('Gray--Scott',gs)]:
    d={(r['comparison'],r['field']):r for r in rows}
    for label in labs:
        ra=d[(label,'a')];rb=d[(label,'b')]
        fields=[model,labs[label],fmt(ra['relative_l2_pct']),fmt(rb['relative_l2_pct']),
                fmt(ra['delta_dpc']),fmt(rb['delta_dpc']),fmt(ra['delta_dnos']),fmt(rb['delta_dnos'])]
        s.append(' & '.join(fields)+r' \\')
    if model=='FHN':s.append(r'\hline')
s.extend([r'\hline',r'\end{tabular}',r'\label{tab:fhn_gs_aux_sensitivity}',r'\end{table}'])
p=here/'fhn_gs_combined_sensitivity_table.tex'
p.write_text('\n'.join(s)+'\n',encoding='utf8')
print('Wrote',p)

import pandas as pd,numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; DATA=str(ROOT/"data")+"/"; OUT=str(ROOT/"results")+"/"; Path(OUT).mkdir(exist_ok=True)
from scipy import stats
rng=np.random.default_rng(11)
def sh(c):
    p=c[c>0]/c.sum(); return -(p*np.log(p)).sum()
out=[]
for sheet,lab in [('3.Orders.all','order'),('2.Classes.all','class')]:
    x=pd.read_csv(DATA+'16S/binned_tables/'+('orders' if lab=='order' else 'classes')+'_percent_all_samples.csv',header=None)
    d=x.iloc[1:,:].copy(); d.columns=[str(c) for c in x.iloc[0,:]]
    cols=[c for c in d.columns if c[:2] in('Af','Bf','Cf')]
    D=d[cols].apply(pd.to_numeric,errors='coerce').fillna(0)
    pools={c:np.repeat(np.arange(len(D)),np.round(D[c].values/100*6177).astype(int)) for c in cols}
    R=[]
    for it in range(200):
        row={}
        for c in cols:
            s=rng.choice(pools[c],110,replace=False); row[c]=sh(np.bincount(s,minlength=len(D)).astype(float))
        R.append(row)
    R=pd.DataFrame(R)
    g={s:R[[c for c in cols if c[0]==s]] for s in 'ABC'}
    meds={s:g[s].median(axis=1) for s in g}
    kw=[stats.kruskal(*[g[s].iloc[i].values for s in 'ABC']).pvalue for i in range(len(R))]
    pw={}
    for a,b in [('A','B'),('A','C'),('B','C')]:
        pw[a+b]=[min(1,3*stats.mannwhitneyu(g[a].iloc[i],g[b].iloc[i]).pvalue) for i in range(len(R))]
    out.append(dict(level=lab,medA=meds['A'].mean(),medB=meds['B'].mean(),medC=meds['C'].mean(),KW_p_median=np.median(kw),KW_p_max=max(kw),**{f'p_{k}_median':np.median(v) for k,v in pw.items()},**{f'p_{k}_max':max(v) for k,v in pw.items()}))
o=pd.DataFrame(out); o.to_csv(OUT+'soil_alpha_tests_rarefied110.csv',index=False); print(o.T)

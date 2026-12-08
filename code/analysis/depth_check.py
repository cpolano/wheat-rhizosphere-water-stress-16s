import pandas as pd,numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; D=str(ROOT/"data")+"/"; OUT=str(ROOT/"results")+"/"; Path(OUT).mkdir(exist_ok=True)
from scipy import stats
t=pd.read_csv(D+'16S/asv_table_taxonomy_ncbi.tsv',sep='\t',index_col=0).drop(columns='taxonomy')
cols=[c for c in t.columns if c[1]=='f']
X=t[cols].astype(int)
lib=X.sum()
def sh(c):
    c=np.asarray(c,float);p=c[c>0]/c.sum();return -(p*np.log(p)).sum()
rng=np.random.default_rng(11)
raw=pd.Series({c:sh(X[c]) for c in cols})
def rare(c,n):
    v=X[c].values; pool=np.repeat(np.arange(len(v)),v); s=rng.choice(pool,n,replace=False); return sh(np.bincount(s,minlength=len(v)))
r6177=pd.Series({c:rare(c,6177) for c in cols})
rich=pd.Series({c:(X[c]>0).sum() for c in cols})
soil=pd.Series({c:c[0] for c in cols})
def rep(name,s):
    r,p=stats.spearmanr(lib,s); out=f'{name}: all 90 rho={r:.2f} p={p:.3g}; '
    for k in 'ABC':
        m=soil==k; r,p=stats.spearmanr(lib[m],s[m]); out+=f'{k} rho={r:.2f} p={p:.2g}; '
    print(out)
print('lib min/max',lib.min(),lib.max())
rep('ASV Shannon on raw counts',raw)
rep('ASV Shannon rarefied to 6177',r6177)
rep('ASV richness raw',rich)
for nm,s in (('raw',raw),('rarefied 6177',r6177)):
    g=[s[soil==k] for k in 'ABC']; print(nm,'medians',[round(x.median(),2) for x in g],'KW p=%.3g'%stats.kruskal(*g).pvalue)
# order / class level, 110-count subsamples (as in rare110.py), correlate with library size
rng=np.random.default_rng(11)
for sheet,lab in [('3.Orders.all','order'),('2.Classes.all','class')]:
    x=pd.read_csv(D+'16S/binned_tables/'+('orders' if lab=='order' else 'classes')+'_percent_all_samples.csv',header=None)
    d=x.iloc[1:,:].copy(); d.columns=[str(c) for c in x.iloc[0,:]]
    cc=[c for c in d.columns if c[:2] in('Af','Bf','Cf')]
    Dm=d[cc].apply(pd.to_numeric,errors='coerce').fillna(0)
    pools={c:np.repeat(np.arange(len(Dm)),np.round(Dm[c].values/100*6177).astype(int)) for c in cc}
    R=np.array([[sh(np.bincount(rng.choice(pools[c],110,replace=False),minlength=len(Dm))) for c in cc] for _ in range(200)]).mean(0)
    s=pd.Series(R,index=cc); l=lib[cc]
    rs=[stats.spearmanr(l,np.array([sh(np.bincount(rng.choice(pools[c],110,replace=False),minlength=len(Dm))) for c in cc]))[0] for _ in range(1)]
    r,p=stats.spearmanr(l,s); out=f'{lab} Shannon (110 subsample mean of 200) vs library: all rho={r:.2f} p={p:.3g}; '
    for k in 'ABC':
        m=[c[0]==k for c in cc]; r,p=stats.spearmanr(l[m],s[m]); out+=f'{k} rho={r:.2f} p={p:.2g}; '
    print(out)


print('--- adjusted for library size')
from scipy import stats as st
def ols(y,ll,so):
    y=np.asarray(y,float);ll=np.asarray(ll,float);so=np.array(list(so))
    Xm=np.column_stack([np.ones(len(y)),(so=='B'),(so=='C'),ll]).astype(float)
    b,res,_,_=np.linalg.lstsq(Xm,y,rcond=None); r=y-Xm@b; dfree=len(y)-Xm.shape[1]
    se=np.sqrt(np.diag(r@r/dfree*np.linalg.inv(Xm.T@Xm))); p=2*st.t.sf(abs(b/se),dfree); return b,p
def fit(name,s_,l,so):
    b,p=ols(s_,np.log10(np.asarray(l,float)),so)
    print(name,'B vs A %.3f (p=%.2g); C vs A %.3f (p=%.2g); log10 lib slope %.2f (p=%.2g)'%(b[1],p[1],b[2],p[2],b[3],p[3]))
fit('ASV raw Shannon',raw,lib,soil)
rng=np.random.default_rng(11)
for sheet,lab in [('3.Orders.all','order'),('2.Classes.all','class')]:
    x=pd.read_csv(D+'16S/binned_tables/'+('orders' if lab=='order' else 'classes')+'_percent_all_samples.csv',header=None)
    d=x.iloc[1:,:].copy(); d.columns=[str(c) for c in x.iloc[0,:]]
    cc=[c for c in d.columns if c[:2] in('Af','Bf','Cf')]
    Dm=d[cc].apply(pd.to_numeric,errors='coerce').fillna(0)
    pools={c:np.repeat(np.arange(len(Dm)),np.round(Dm[c].values/100*6177).astype(int)) for c in cc}
    R=np.array([[sh(np.bincount(rng.choice(pools[c],110,replace=False),minlength=len(Dm))) for c in cc] for _ in range(200)]).mean(0)
    fit(lab+' Shannon (110)',R,lib[cc],[c[0] for c in cc])

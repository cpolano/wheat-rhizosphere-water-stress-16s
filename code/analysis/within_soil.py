import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; D=str(ROOT/"data")+"/"; OUT=str(ROOT/"results")+"/"; Path(OUT).mkdir(exist_ok=True)
raw=pd.read_csv(D+"16S/asv_table_taxonomy_ncbi.tsv",sep="\t",low_memory=False)
wat=pd.read_csv(D+"metadata/watering_schedule.tsv",sep="\t",index_col=0)
rows=[]; rng=np.random.default_rng(5)
def bc(X):
    n=len(X); M=np.zeros((n,n))
    for i in range(n): M[i]=np.abs(X[i]-X).sum(1)/(X[i]+X).sum(1)
    return M
def pF(Dm,g):
    n=len(g); A=-0.5*Dm**2; G=A-A.mean(0)-A.mean(1)[:,None]+A.mean(); tr=np.trace(G); sse=0; k=len(set(g))
    for s in set(g):
        m=g==s; Gs=G[np.ix_(m,m)]; sse+=np.trace(Gs)-Gs.sum()/m.sum()
    return ((tr-sse)/(k-1))/(sse/(n-k)),(tr-sse)/tr
for soil in "ABC":
    cols=[f"{soil}f{i:02d}" for i in range(1,31)]; X=(raw[cols]/raw[cols].sum()).values.T; Dm=bc(X)
    grp=np.repeat(np.arange(10),3)                       # series 1-3, 4-6, ... as colours in the original Figure 8
    F,R2=pF(Dm,grp); p=(1+sum(pF(Dm,rng.permutation(grp))[0]>=F for _ in range(999)))/1000
    dd=np.array([(1-wat[c.replace("f","")].values).sum() for c in cols]); dif=np.abs(dd[:,None]-dd[None,:]); iu=np.triu_indices(30,1)
    r=stats.spearmanr(dif[iu],Dm[iu])[0]; perm=[]
    for _ in range(999):
        q=rng.permutation(30); perm.append(stats.spearmanr(dif[np.ix_(q,q)][iu],Dm[iu])[0])
    pm=(1+sum(abs(x)>=abs(r) for x in perm))/1000
    rows.append(dict(soil=soil,PERMANOVA_group_R2=R2,PERMANOVA_group_p=p,mantel_dry_days_rho=r,mantel_p=pm)); print(rows[-1])
pd.DataFrame(rows).to_csv(OUT+"within_soil_regime_tests.csv",index=False)

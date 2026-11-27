"""Pre-specified, untuned stress indices vs taxon proportions; Spearman; BH FDR across taxa x indices within each soil x level."""
import numpy as np, pandas as pd
from scipy import stats
D="/mnt/user-data/uploads/"; OUT="/mnt/user-data/outputs/"
wat=pd.read_csv(D+"watering.tsv",sep="\t",index_col=0); W=wat.T.values.astype(float)
raw=pd.read_csv(D+"FHB_16s_merged_table_ncbi.tsv",sep="\t",low_memory=False)
samp=[f"{k}f{i:02d}" for k in "ABC" for i in range(1,31)]
def idx(w):
    d=1-w; run=0; mx=0; spells=0; prev=0
    for v in d:
        run=run+1 if v==1 else 0; mx=max(mx,run); spells+= (v==1 and prev==0); prev=v
    last=0
    for v in w[::-1]:
        if v==1: break
        last+=1
    return dict(dry_days=d.sum(),max_dry_run=mx,n_dry_spells=spells,days_since_last_watering=last)
I=pd.DataFrame([idx(w) for w in W],index=wat.columns)
print(I.describe().loc[['min','max']].T)
rows=[]
for level,depth in (("order",3),("class",2)):
    raw["tax"]=raw.taxonomy.str.split(";").str[depth]
    cnt=raw.groupby("tax")[samp].sum(); cnt=cnt[cnt.sum(axis=1)>=1000]
    cnt=cnt.drop(index=[t for t in cnt.index if t in("","uncultured","Unassigned")],errors="ignore")
    prop=cnt/raw[samp].sum()
    for soil in "ABC":
        cols=[c for c in samp if c[0]==soil]; keys=[c.replace("f","") for c in cols]
        Y=prop[cols]; Y=Y[Y.std(axis=1)>0]; res=[]
        for t in Y.index:
            for k in I.columns:
                x=I.loc[keys,k].values
                if np.std(x)==0: continue
                r,p=stats.spearmanr(x,Y.loc[t].values); res.append((level,soil,t,k,r,p))
        R=pd.DataFrame(res,columns=["level","soil","taxon","index","rho","p"])
        p=R.p.values; o=np.argsort(p); q=np.empty_like(p); q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; R["fdr"]=np.minimum(q,1)
        rows.append(R)
A=pd.concat(rows); A.to_csv(OUT+"prespecified_stress_indices_spearman.csv",index=False)
print(A.groupby(["level","soil"]).agg(tests=("p","size"),p05=("p",lambda x:(x<.05).sum()),fdr05=("fdr",lambda x:(x<.05).sum())))
print(A[A.fdr<.05].sort_values("fdr").to_string())

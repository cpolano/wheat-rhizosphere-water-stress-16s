import numpy as np, pandas as pd
from scipy import stats
D="/mnt/user-data/uploads/"; OUT="/mnt/user-data/outputs/"
meta=pd.read_csv(OUT+"sample_kit_metadata.csv",index_col=0)
wat=pd.read_csv(D+"watering.tsv",sep="\t",index_col=0)
raw=pd.read_csv(D+"FHB_16s_merged_table_ncbi.tsv",sep="\t",low_memory=False)
samp=list(meta.index)
def idx(w):
    d=1-w; run=mx=sp=prev=0
    for v in d: run=run+1 if v==1 else 0; mx=max(mx,run); sp+=(v==1 and prev==0); prev=v
    last=0
    for v in w[::-1]:
        if v==1: break
        last+=1
    return dict(dry_days=d.sum(),max_dry_run=mx,n_dry_spells=sp,days_since_last_watering=last)
I=pd.DataFrame([idx(wat[s.replace("f","")].values) for s in samp],index=samp)
def run(mask,label):
    out=[]
    for level,depth in (("order",3),("class",2)):
        raw["tax"]=raw.taxonomy.str.split(";").str[depth]; cnt=raw.groupby("tax")[samp].sum(); cnt=cnt[cnt.sum(axis=1)>=1000]
        cnt=cnt.drop(index=[t for t in cnt.index if t in("","uncultured","Unassigned")],errors="ignore"); prop=cnt/raw[samp].sum()
        for soil in "ABC":
            cols=[s for s in samp if s[0]==soil and mask[s]]; Y=prop[cols]; Y=Y[Y.std(axis=1)>0]; rows=[]
            for t in Y.index:
                for k in I.columns:
                    x=I.loc[cols,k].values
                    if np.std(x)==0: continue
                    r,p=stats.spearmanr(x,Y.loc[t].values); rows.append((level,soil,t,k,r,p,len(cols)))
            R=pd.DataFrame(rows,columns=["level","soil","taxon","index","rho","p","n"]); p=R.p.values; o=np.argsort(p); q=np.empty_like(p)
            q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; R["fdr"]=np.minimum(q,1); R["subset"]=label; out.append(R)
    return pd.concat(out)
low=set(meta.index[meta.NDROP<20])
A=run({s:True for s in samp},"all"); Q=run({s:meta.kit_name[s]=="PowerSoil" for s in samp},"PowerSoil only"); L=run({s:s not in low for s in samp},"excluding yield < 20 ng/ul")
R=pd.concat([A,Q,L]); R.to_csv(OUT+"prespecified_indices_sensitivity.csv",index=False)
print(R.groupby(["subset","level","soil"]).agg(n=("n","first"),tests=("p","size"),p05=("p",lambda x:(x<.05).sum()),fdr05=("fdr",lambda x:(x<.05).sum())).to_string())
print(R[(R.fdr<.05)&(R.subset!="all")].sort_values(["subset","level","soil","fdr"])[["subset","level","soil","taxon","index","rho","p","fdr"]].to_string())

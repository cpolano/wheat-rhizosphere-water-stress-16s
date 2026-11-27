"""Exact re-implementation of findBestFun-single2.R grid + printCorrelationGraphs.R regression, with a permutation null.
Grid: y in 0..10 (p1=3y), x in 0..45 (p2=2(x-15)), z in 0..10 (p3=20z+1) = 5,566 stress functions per soil.
Per taxon: tuned params = argmax |cor(stress, abundance)|; naive p = lm p-value at tuned params (what the script reports).
Null: permute pots (rows) 1000x, redo tuning, compare |r_max| per taxon."""
import numpy as np, pandas as pd, sys
from scipy import stats
D="/mnt/user-data/uploads/"; OUT="/mnt/user-data/outputs/"
B=int(sys.argv[1]) if len(sys.argv)>1 else 1000
wat=pd.read_csv(D+"watering.tsv",sep="\t",index_col=0)           # days x pots
raw=pd.read_csv(D+"FHB_16s_merged_table_ncbi.tsv",sep="\t",low_memory=False)
samp=[f"{k}f{i:02d}" for k in "ABC" for i in range(1,31)]
W=wat.T.values.astype(float)                                       # pots x days
nd=W.shape[1]
def stress_pots(Wp,p3,p2,p1):
    base,bs,cf=p3,p2/30,p1/4
    out=np.zeros(len(Wp))
    for i,row in enumerate(Wp):
        prev=0.0;tot=0.0
        for j in range(1,nd+1):
            if row[j-1]==0:
                if prev<=0: prev=0.0
                a=base+prev*cf-(nd-j)*bs; prev=a
            else:
                prev=0.0; a=-(nd-j)*bs
            tot+=a
        out[i]=tot
    return out
def grid(Wp):
    S=[]
    for z in range(11):
        for y in range(11):
            for x in range(46):
                S.append(stress_pots(Wp,z*20+1,(x-15)*2,y*3))
    return np.array(S)                                            # 5566 x pots
def zs(M,ax):
    sd=M.std(ax,ddof=1,keepdims=True); sd[sd==0]=np.inf
    return (M-M.mean(ax,keepdims=True))/sd
rows=[]
rng=np.random.default_rng(20261127)
for level,depth in (("order",3),("class",2)):
    raw["tax"]=raw.taxonomy.str.split(";").str[depth]
    cnt=raw.groupby("tax")[samp].sum()
    cnt=cnt[cnt.sum(1)>=1000]
    cnt=cnt.drop(index=[t for t in cnt.index if t in("","uncultured","Unassigned")],errors="ignore")
    prop=(cnt/raw[samp].sum())
    for soil in "ABC":
        idx=[i for i,c in enumerate(samp) if c[0]==soil]
        S=grid(W[idx]); Z=zs(S,1)                                  # grid x 30
        Y=prop.values.T[idx]; keep=Y.std(0)>0; Y=Y[:,keep]; names=prop.index[keep]
        n=len(idx)
        def rmax(Yp):
            R=(Z@zs(Yp,0))/(n-1)                                   # grid x taxa
            return np.abs(R).max(0)
        obs=rmax(Y)
        null=np.array([rmax(Y[rng.permutation(n)]) for _ in range(B)])
        t=obs*np.sqrt((n-2)/(1-obs**2)); pnaive=2*stats.t.sf(t,n-2)
        pperm=(1+(null>=obs).sum(0))/(B+1)
        o=np.argsort(pperm); q=np.empty_like(pperm); q[o]=np.minimum.accumulate((pperm[o]*len(pperm)/np.arange(1,len(pperm)+1))[::-1])[::-1]; q=np.minimum(q,1)
        # a single FIXED stress function (the pre-specified one used in the NN script: p1=p2=p3=1) for comparison
        s1=zs(stress_pots(W[idx],1,1,1)[None,:],1)[0]; r1=(zs(Y,0).T@s1)/(n-1)
        p1=2*stats.t.sf(np.abs(r1)*np.sqrt((n-2)/(1-r1**2)),n-2)
        rows.append(dict(level=level,soil=soil,n_taxa=len(names),
            naive_p05=int((pnaive<.05).sum()),naive_p01=int((pnaive<.01).sum()),
            expected_by_chance_naive_p05=round(float(np.mean([(pnaive_ < .05).sum() for pnaive_ in [2*stats.t.sf(nn*np.sqrt((n-2)/(1-nn**2)),n-2) for nn in null[:200]]])),1),
            perm_p05=int((pperm<.05).sum()),perm_fdr05=int((q<.05).sum()),
            fixed_fn_p05=int((p1<.05).sum()),fixed_fn_fdr05=int(((np.minimum.accumulate((np.sort(p1)*len(p1)/np.arange(1,len(p1)+1))[::-1])[::-1])<.05).sum())))
        print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(OUT+"exact_stress_tuning_permutation.csv",index=False)

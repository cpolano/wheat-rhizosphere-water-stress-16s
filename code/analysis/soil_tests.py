import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; D=str(ROOT/"data")+"/"; OUT=str(ROOT/"results")+"/"; Path(OUT).mkdir(exist_ok=True)
raw=pd.read_csv(D+"16S/asv_table_taxonomy_ncbi.tsv",sep="\t",low_memory=False)
samp=[f"{k}f{i:02d}" for k in "ABC" for i in range(1,31)]
soil=np.array([s[0] for s in samp])
C=raw[samp].values.astype(float); P=C/C.sum(0)            # ASV proportions (Rhea normalisation = proportion x 6177)
def shannon(M): 
    M=M/M.sum(0); L=np.where(M>0,np.log(np.where(M>0,M,1)),0); return -(M*L).sum(0)
res=[]
def kw(vals,label):
    g=[vals[soil==s] for s in "ABC"]
    H,p=stats.kruskal(*g)
    pw={f"{a}-{b}":stats.mannwhitneyu(vals[soil==a],vals[soil==b]).pvalue for a,b in (("A","B"),("A","C"),("B","C"))}
    pb={k:min(1,v*3) for k,v in pw.items()}
    print(label,"median A/B/C=",[round(float(np.median(x)),2) for x in g],"KW p=%.2g"%p,{k:"%.2g"%v for k,v in pb.items()})
    res.append(dict(measure=label,medA=np.median(g[0]),medB=np.median(g[1]),medC=np.median(g[2]),KW_p=p,**{"p_"+k:v for k,v in pb.items()}))
kw(shannon(C),"Shannon, ASV level")
for lev,depth in (("order",3),("class",2)):
    raw["tax"]=raw.taxonomy.str.split(";").str[depth]
    T=raw.groupby("tax")[samp].sum(); T=T[T.sum(axis=1)>=1000]
    T=T.drop(index=[t for t in T.index if t in("","uncultured","Unassigned")],errors="ignore")
    kw(shannon(T.values),f"Shannon, {lev} level")
# Bray-Curtis PERMANOVA + PERMDISP (ASV proportions)
X=P.T
def bc(X):
    n=len(X); Dm=np.zeros((n,n))
    for i in range(n): Dm[i]=np.abs(X[i]-X).sum(1)/(X[i]+X).sum(1)
    return Dm
Dm=bc(X)
def pseudoF(Dm,g):
    n=len(g); A=-0.5*Dm**2; G=A-A.mean(0)-A.mean(1)[:,None]+A.mean()
    tr=np.trace(G); k=len(set(g)); sse=0
    for s in set(g):
        m=g==s; Gs=G[np.ix_(m,m)]; sse+=np.trace(Gs)-Gs.sum()/m.sum()
    ssb=tr-sse; return (ssb/(k-1))/(sse/(n-k)), ssb/tr
rng=np.random.default_rng(1); F,R2=pseudoF(Dm,soil)
perm=[pseudoF(Dm,rng.permutation(soil))[0] for _ in range(999)]
print("PERMANOVA Bray-Curtis (ASV), soil: F=%.2f R2=%.3f p=%.3f"%(F,R2,(1+sum(f>=F for f in perm))/1000))
# PERMDISP via PCoA
A=-0.5*Dm**2; G=A-A.mean(0)-A.mean(1)[:,None]+A.mean(); w,V=np.linalg.eigh(G); pos=w>1e-9; Y=V[:,pos]*np.sqrt(w[pos])
dist=np.array([np.linalg.norm(Y[i]-Y[soil==soil[i]].mean(0)) for i in range(len(Y))])
Hh,pp=stats.kruskal(*[dist[soil==s] for s in "ABC"]); print("dispersion (dist to centroid) medians",[round(float(np.median(dist[soil==s])),3) for s in "ABC"],"KW p=%.2g"%pp)
# pairwise PERMANOVA
for a,b in (("A","B"),("A","C"),("B","C")):
    m=(soil==a)|(soil==b); Dsub=Dm[np.ix_(m,m)]; g=soil[m]; F0,R0=pseudoF(Dsub,g)
    pr=[pseudoF(Dsub,rng.permutation(g))[0] for _ in range(999)]
    print(f"pairwise {a}-{b}: R2={R0:.3f} p={(1+sum(f>=F0 for f in pr))/1000:.3f} (x3 Bonferroni)")
pd.DataFrame(res).to_csv(OUT+"soil_alpha_tests.csv",index=False)

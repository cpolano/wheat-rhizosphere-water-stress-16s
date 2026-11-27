import numpy as np, pandas as pd
from scipy import stats
D="/mnt/user-data/uploads/"; OUT="/mnt/user-data/outputs/"
k=pd.read_csv(D+"a36df0ad-Fusarium_Lab_Calc.csv",skiprows=[1],sep="\t"); k=k.dropna(subset=["SAMPLE"])
k["NDROP"]=pd.to_numeric(k["NDROP"],errors="coerce"); k["CODE"]=k["CODE"].astype(int)
k=k[k.SAMPLE.isin(["A","B","C","Af","Bf","Cf"])].copy()
k["sample"]=np.where(k.CODE==0,k.SAMPLE+"0",k.SAMPLE+k.CODE.map("{:02d}".format))
n_dup=k.groupby("sample").size(); print("samples with duplicate extractions:",list(n_dup[n_dup>1].index))
sel=k.sort_values("NDROP",ascending=False).drop_duplicates("sample").set_index("sample")
sel["kit_name"]=np.where(sel.KIT=="q","PowerSoil","Zymo"); sel["date"]=pd.to_datetime(sel.DATE)
raw=pd.read_csv(D+"FHB_16s_merged_table_ncbi.tsv",sep="\t",low_memory=False)
samp=[f"{s}f{i:02d}" for s in "ABC" for i in range(1,31)]
meta=sel.loc[samp,["kit_name","date","NDROP"]].copy(); meta["soil"]=[s[0] for s in samp]; meta["series"]=[int(s[2:]) for s in samp]
wat=pd.read_csv(D+"watering.tsv",sep="\t",index_col=0)
def mr(w):
    m=r=0
    for v in 1-w: r=r+1 if v==1 else 0; m=max(m,r)
    return m
meta["dry_days"]=[(1-wat[s.replace("f","")].values).sum() for s in samp]; meta["max_dry_run"]=[mr(wat[s.replace("f","")].values) for s in samp]
meta["block"]=(meta.series-1)//3
print(pd.crosstab(meta.soil,meta.kit_name)); print("Zymo series:",sorted(meta[meta.kit_name=="Zymo"].series.unique()))
print("kit vs max_dry_run (Zymo vs PowerSoil):",meta.groupby("kit_name")[["dry_days","max_dry_run"]].mean().round(2).to_dict())
for s in "ABC":
    m=meta[meta.soil==s]; print(s,"Zymo series",list(m[m.kit_name=="Zymo"].series),"max_dry_run of Zymo pots",list(m[m.kit_name=="Zymo"].max_dry_run))
print("date range by kit:",meta.groupby("kit_name").date.agg(["min","max"]).to_string())
meta.to_csv(OUT+"sample_kit_metadata.csv")
# composition
P=(raw[samp]/raw[samp].sum()).values.T
def bc(X):
    n=len(X); M=np.zeros((n,n))
    for i in range(n): M[i]=np.abs(X[i]-X).sum(1)/(X[i]+X).sum(1)
    return M
Dm=bc(P)
def pF(Dm,g):
    n=len(g); A=-0.5*Dm**2; G=A-A.mean(0)-A.mean(1)[:,None]+A.mean(); tr=np.trace(G); sse=0; kk=len(set(g))
    for s in set(g):
        m=g==s; Gs=G[np.ix_(m,m)]; sse+=np.trace(Gs)-Gs.sum()/m.sum()
    return ((tr-sse)/(kk-1))/(sse/(n-kk)),(tr-sse)/tr
rng=np.random.default_rng(11); soil=meta.soil.values; kit=meta.kit_name.values
print("\n== kit effect on composition ==")
for s in "ABC":
    i=np.where(soil==s)[0]; F,R2=pF(Dm[np.ix_(i,i)],kit[i]); pr=[pF(Dm[np.ix_(i,i)],rng.permutation(kit[i]))[0] for _ in range(999)]
    print(f"soil {s}: kit R2={R2:.3f} p={(1+sum(x>=F for x in pr))/1000:.3f}  (n Zymo={sum(kit[i]=='Zymo')})")
# pooled, residual to soil: kit within soil by stratified permutation, using soil-centred distances -> use pseudo-F of kit on soil-wise permutation
def stratF(kv): 
    # sum over soils of between-kit SS / total SS  (soil-stratified)
    num=0;tot=0
    for s in "ABC":
        i=np.where(soil==s)[0]; A=-0.5*Dm[np.ix_(i,i)]**2; G=A-A.mean(0)-A.mean(1)[:,None]+A.mean(); tr=np.trace(G); sse=0
        for u in set(kv[i]):
            m=kv[i]==u; Gs=G[np.ix_(m,m)]; sse+=np.trace(Gs)-Gs.sum()/m.sum()
        num+=tr-sse; tot+=tr
    return num/tot
o=stratF(kit); pr=[stratF(np.array([x for s in "ABC" for x in rng.permutation(kit[soil==s])])) for _ in range(999)]
print(f"soil-stratified kit R2={o:.3f}, p={(1+sum(x>=o for x in pr))/1000:.3f}")
# soil effect among PowerSoil only / all with kit strata
qi=np.where(kit=="PowerSoil")[0]; F,R2=pF(Dm[np.ix_(qi,qi)],soil[qi]); pr=[pF(Dm[np.ix_(qi,qi)],rng.permutation(soil[qi]))[0] for _ in range(999)]
print(f"soil effect, PowerSoil pots only (n={len(qi)}): R2={R2:.3f} p={(1+sum(x>=F for x in pr))/1000:.3f}")
print("\n== series-block structure without Zymo pots ==")
for s in "ABC":
    i=np.where((soil==s)&(kit=="PowerSoil"))[0]; g=meta.block.values[i]
    keep=[b for b in set(g) if sum(g==b)>=2]; i=i[np.isin(g,keep)]; g=meta.block.values[i]
    F,R2=pF(Dm[np.ix_(i,i)],g); pr=[pF(Dm[np.ix_(i,i)],rng.permutation(g))[0] for _ in range(999)]
    print(f"soil {s}: n={len(i)} blocks={len(set(g))} R2={R2:.3f} p={(1+sum(x>=F for x in pr))/1000:.3f}")
print("\n== extraction date vs composition within PowerSoil pots (Mantel-type) ==")
for s in "ABC":
    i=np.where((soil==s)&(kit=="PowerSoil"))[0]; dt=meta.date.values[i].astype("datetime64[D]").astype(int); dif=np.abs(dt[:,None]-dt[None,:]); iu=np.triu_indices(len(i),1)
    Dd=Dm[np.ix_(i,i)]; r=stats.spearmanr(dif[iu],Dd[iu])[0]; pr=[]
    for _ in range(999): q=rng.permutation(len(i)); pr.append(stats.spearmanr(dif[np.ix_(q,q)][iu],Dd[iu])[0])
    print(f"soil {s}: rho={r:.2f} p={(1+sum(abs(x)>=abs(r) for x in pr))/1000:.3f} (date span {dif.max()} d)")
# robustness of soil-B findings
raw["o"]=raw.taxonomy.str.split(";").str[3]; O=raw.groupby("o")[samp].sum()/raw[samp].sum()*100
print("\n== soil B orders vs longest dry run: all pots / PowerSoil only ==")
bi=np.where(soil=="B")[0]; bq=np.where((soil=="B")&(kit=="PowerSoil"))[0]
for t in ["Myxococcales","Nannocystales","Nitrosomonadales","Haliangiales","Pla4_lineage"]:
    y=O.loc[t,samp].values; ra=stats.spearmanr(meta.max_dry_run.values[bi],y[bi]); rq=stats.spearmanr(meta.max_dry_run.values[bq],y[bq])
    kz=stats.mannwhitneyu(y[bi][kit[bi]=="Zymo"],y[bi][kit[bi]=="PowerSoil"]).pvalue
    print(f"{t:18s} all rho={ra[0]:.2f} p={ra[1]:.4f} | PowerSoil only (n={len(bq)}) rho={rq[0]:.2f} p={rq[1]:.4f} | kit difference p={kz:.3f}")
# yield
print("\n== low yield ==")
lo=meta[meta.NDROP<20]; print(lo[["kit_name","NDROP"]].assign(dry=lo.dry_days).to_string())

import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D="/mnt/user-data/uploads/"; OUT="/mnt/user-data/outputs/"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False})
res=pd.read_csv(OUT+"exact_stress_tuning_permutation.csv"); pre=pd.read_csv(OUT+"prespecified_stress_indices_spearman.csv")
wat=pd.read_csv(D+"watering.tsv",sep="\t",index_col=0)
def maxrun(w):
    m=r=0
    for v in (1-w): r=r+1 if v==1 else 0; m=max(m,r)
    return m
mr=pd.Series({c:maxrun(wat[c].values) for c in wat.columns})
raw=pd.read_csv(D+"FHB_16s_merged_table_ncbi.tsv",sep="\t",low_memory=False)
samp=[f"Bf{i:02d}" for i in range(1,31)]; raw["o"]=raw.taxonomy.str.split(";").str[3]
O=raw.groupby("o")[samp].sum()/raw[samp].sum()*100
fig=plt.figure(figsize=(11,6.4),dpi=200); gs=fig.add_gridspec(2,4,hspace=0.55,wspace=0.45)
a=fig.add_subplot(gs[0,0:2]); lab=[f"{r.soil}\n{r.level}" for r in res.itertuples()]; x=np.arange(len(res)); w=0.27
b1=a.bar(x-w,res.naive_p05,w,color="#B8860B",label="As analysed (tuned stress, uncorrected p < 0.05)")
b2=a.bar(x,res.expected_by_chance_naive_p05,w,color="#9AA5B1",label="Expected with the same tuning on shuffled pots")
b3=a.bar(x+w,res.perm_fdr05,w,color="#1F3A5F",label="After permutation test and FDR (q < 0.05)")
for bars in (b1,b3): a.bar_label(bars,fmt="%d",fontsize=7,padding=1)
a.set_xticks(x); a.set_xticklabels(lab,fontsize=8); a.set_ylabel("Taxa with a 'significant' response"); a.legend(frameon=False,fontsize=7,loc="upper left")
a.set_title("A  Per-taxon tuned stress function",loc="left",fontsize=9.5,fontweight="bold"); a.set_ylim(0,62)
hits=pre[(pre.soil=="B")&(pre.level=="order")&(pre.fdr<.05)].sort_values("fdr")
kit=pd.read_csv(OUT+"sample_kit_metadata.csv",index_col=0).kit_name
rng=np.random.default_rng(3); pos=[(0,2),(0,3),(1,0),(1,1),(1,2)]
for k,(row,(r,c)) in enumerate(zip(hits.itertuples(),pos)):
    ax=fig.add_subplot(gs[r,c]); xv=np.array([mr[s.replace("f","")] for s in samp]); yv=O.loc[row.taxon,samp].values
    zk=np.array([kit[x]=="Zymo" for x in samp]); jit=xv+rng.uniform(-.12,.12,len(xv))
    ax.scatter(jit[~zk],yv[~zk],s=14,color="#1F3A5F",alpha=.75,lw=0,label="PowerSoil extraction"); ax.scatter(jit[zk],yv[zk],s=22,color="#C0392B",marker="D",lw=0,label="ZymoBIOMICS extraction")
    for u in sorted(set(xv)): ax.hlines(np.median(yv[xv==u]),u-.25,u+.25,color="#B8860B",lw=2)
    ax.set_xticks(sorted(set(xv))); ax.set_title(f"{row.taxon.replace('_',' ')}",fontsize=8.5,style="italic")
    ax.text(.97,.95,f"ρ = {row.rho:.2f}\nq = {row.fdr:.3f}",transform=ax.transAxes,ha="right",va="top",fontsize=7.5)
    ax.set_xlabel("Longest dry run (days)",fontsize=8)
    if k==0: ax.legend(frameon=False,fontsize=6.5,loc="upper center",bbox_to_anchor=(0.5,-0.32),ncol=2); ax.set_ylabel("Relative abundance (%)" if c in (0,2) else "",fontsize=8)
    
fig.text(0.515,0.955,"B  Pre-specified index (longest dry run), soil B: orders with q < 0.05",fontsize=9.5,fontweight="bold")
fig.savefig(OUT+"Figure9_new.png",bbox_inches="tight"); print(hits[["taxon","rho","fdr"]])

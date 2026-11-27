"""
Corrected cross-validated evaluation of the watering/stress -> OTU abundance models.
Fixes vs. NNFus-recursiveforNeuronsV3.R:
  * training data are never replaced by test data (strict out-of-fold prediction)
  * one model per soil (30 samples = 30 distinct watering series each), 5-fold CV x 10 repeats
  * skill is reported as out-of-fold R2 against a training-mean baseline (R2<0 = worse than the mean)
  * permutation null (shuffled predictors) -> per-OTU p-values, Benjamini-Hochberg FDR
  * MSE is a plain mean (no extra division by n_otus); fixed random seed
Targets: top-50 OTUs by mean proportion (proportion of the 300 retained OTUs per sample), keeping per soil only OTUs present in >=25/30 samples.
"""
import numpy as np, pandas as pd, warnings, sys
from sklearn.neural_network import MLPRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
warnings.filterwarnings("ignore")
D = "/mnt/user-data/uploads/"; OUT = "/mnt/user-data/outputs/"
rng0 = 20261113
otu = pd.read_csv(D+"otu.tsv", sep="\t", index_col=0)
wat = pd.read_csv(D+"watering.tsv", sep="\t", index_col=0)
clim = pd.read_csv(D+"climate.tsv", sep="\t")
prop = otu / otu.sum()
top = prop.mean(axis=1).sort_values(ascending=False).index[:50]
prop = prop.loc[top]

def stress_series(w):
    s, out = 0.0, []
    for i, v in enumerate(w):
        s = 0.0 if v == 1 else s + 1 + clim.TEMP[i]*0.1 - clim.RH[i]*0.05
        out.append(s)
    return np.array(out)
STR = np.array([stress_series(wat[c].values) for c in wat.columns])
STR = STR / STR.max()          # global scaling (the per-row scaling in the R script divides 0/0 for unstressed series)
WAT = wat.T.values.astype(float)
cols = list(wat.columns)
PRED = {"watering": WAT, "stress": STR}

def make(model):
    if model == "ridge": return Ridge(alpha=10.0)
    return MLPRegressor(hidden_layer_sizes=(5,), activation="tanh", solver="lbfgs",
                        alpha=1e-2, max_iter=2000, random_state=1)

def cv_r2(X, Y, model, rng, reps):
    """out-of-fold R2 per target vs. training-mean baseline, averaged over repeats"""
    n = len(Y); sse = np.zeros(Y.shape[1]); sst = np.zeros(Y.shape[1])
    for r in range(reps):
        kf = KFold(5, shuffle=True, random_state=int(rng.integers(1e9)))
        for tr, te in kf.split(X):
            sx, sy = StandardScaler().fit(X[tr]), StandardScaler().fit(Y[tr])
            sd = sx.scale_.copy(); sd[sd == 0] = 1
            Xt, Xe = (X[tr]-sx.mean_)/sd, (X[te]-sx.mean_)/sd
            m = make(model).fit(Xt, sy.transform(Y[tr]))
            P = sy.inverse_transform(m.predict(Xe))
            sse += ((Y[te]-P)**2).sum(0); sst += ((Y[te]-Y[tr].mean(0))**2).sum(0)
    return 1 - sse/sst

def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o]*len(p)/np.arange(1, len(p)+1))[::-1])[::-1]
    return np.minimum(q, 1)

rows, per_otu = [], []
NPERM = 99
SOILS = sys.argv[1] if len(sys.argv) > 1 else "ABC"
for soil in SOILS:
    idx = [i for i, c in enumerate(cols) if c[0] == soil]
    Yfull = prop.values.T[idx]
    keep = (Yfull > 0).sum(0) >= 25          # drop OTUs absent from >5 of 30 samples in this soil (R2 undefined/unstable)
    Y = Yfull[:, keep]; otus = top[keep]
    for pname, Xall in PRED.items():
        X = Xall[idx]
        for model in ("mlp", "ridge"):
            rng = np.random.default_rng(rng0)
            obs = cv_r2(X, Y, model, rng, reps=10)
            null = np.array([cv_r2(X[rng.permutation(len(X))], Y, model, rng, reps=1) for _ in range(NPERM)])
            p = (1 + (null >= obs).sum(0)) / (NPERM + 1)
            q = bh(p)
            pm = (1 + (null.mean(1) >= obs.mean()).sum()) / (NPERM + 1)
            rows.append(dict(soil=soil, predictors=pname, model=model, n_samples=len(idx),
                             median_R2=np.median(obs), n_otus=int(keep.sum()), mean_R2=obs.mean(), frac_R2_gt0=(obs > 0).mean(),
                             best_R2=obs.max(), n_p05_uncorrected=(p < .05).sum(), n_FDR05=(q < .05).sum(),
                             null_mean_R2=null.mean(), perm_p_meanR2=pm))
            for o, a, pp, qq in zip(otus, obs, p, q):
                per_otu.append(dict(soil=soil, predictors=pname, model=model, OTU=o, R2=a, p=pp, q_BH=qq))
            print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(OUT+f"nn_cv_summary_{SOILS}.csv", index=False)
pd.DataFrame(per_otu).to_csv(OUT+f"nn_cv_per_otu_{SOILS}.csv", index=False)

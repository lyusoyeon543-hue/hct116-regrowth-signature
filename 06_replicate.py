"""06_replicate.py — replicate 1(E-MTAB-12949)과 replicate 2(E-MTAB-12950)의 처리군 LT·DH를 비교한다.
replicate 1에는 CTRL_LT·CTRL_DH가 없으므로 대조군은 replicate 2의 것을 공유한다.
시점(LT, DH)마다 다섯 샘플을 합쳐 공통 참조 유전자로 채점한다.
출력: rep_qc.csv, rep_bybin.csv, rep_H2.csv, scores_rep_joint.csv.gz
"""
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from genesets_paper import GENESETS
sc.settings.verbosity = 0
D = Path("./data")
GS = {k: list(v) for k, v in GENESETS.items()}
p53 = set(GS["C3_p53"]); GS["C3_no_p53"] = [g for g in GS["C3_full"] if g not in p53]
USE = ["C3_translation", "C3_p53", "C4_mitotic", "C3_full", "C3_no_p53", "C2_interferon", "wnt_myc_axis"]
SETS = {
 "LT": [("none","rep2","HCT116_CTRL_LT_2.h5ad"), ("FOLFOX","rep2","HCT116_FOLFOX_LT_2.h5ad"), ("FOLFIRI","rep2","HCT116_FOLFIRI_LT_2.h5ad"),
        ("FOLFOX","rep1","HCT116_FOLFOX_LT.h5ad"), ("FOLFIRI","rep1","HCT116_FOLFIRI_LT.h5ad")],
 "DH": [("none","rep2","HCT116_CTRL_DH_2.h5ad"), ("FOLFOX","rep2","HCT116_FOLFOX_DH_2.h5ad"), ("FOLFIRI","rep2","HCT116_FOLFIRI_DH_2.h5ad"),
        ("FOLFOX","rep1","HCT116_FOLFOX_DH.h5ad"), ("FOLFIRI","rep1","HCT116_FOLFIRI_DH.h5ad")],
}
BINS = [(200,300),(300,500),(500,1000),(1000,4000),(4000,8000),(8000,10**9)]
def lab(a,b): return f"{a}-{b if b<1e9 else 'inf'}"

qc, allobs = [], []
for tp, items in SETS.items():
    parts = []
    for stim, rep, fn in items:
        a = sc.read_h5ad(D/fn)
        if "Symbol" in a.var: a.var_names = a.var["Symbol"].astype(str)
        a.var_names_make_unique()
        xmax = float(a.X[:200].max()); isint = bool(np.allclose(a.X[:200].data if hasattr(a.X,"data") else a.X[:200], np.round(a.X[:200].data if hasattr(a.X,"data") else a.X[:200])))
        a.var["mt"] = a.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
        n0 = a.n_obs
        a = a[(a.obs.n_genes_by_counts > 200) & (a.obs.pct_counts_mt < 20)].copy()
        qc.append(dict(timepoint=tp, stimulus=stim, replicate=rep, file=fn, n_before_qc=n0, n_after_qc=a.n_obs,
                       median_genes=int(a.obs.n_genes_by_counts.median()), X_integer=isint, X_max=xmax))
        print(f"  {fn:28s} {rep}  QC {n0:6d} -> {a.n_obs:6d}  median genes {int(a.obs.n_genes_by_counts.median()):5d}  raw counts={isint}")
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        a.obs["stimulus"] = stim; a.obs["replicate"] = rep; a.obs["timepoint"] = tp
        a.obs["group"] = f"{stim}_{rep}"
        parts.append(a)
    A = ad.concat(parts, join="inner", index_unique="-")
    del parts
    for k in USE:
        found = [g for g in GS[k] if g in A.var_names]
        sc.tl.score_genes(A, found, score_name=f"js_{k}", random_state=0)
    allobs.append(A.obs[["timepoint","stimulus","replicate","group","n_genes_by_counts"] + [f"js_{k}" for k in USE]].copy())
    del A
pd.DataFrame(qc).to_csv("rep_qc.csv", index=False)
o = pd.concat(allobs); o.to_csv("scores_rep_joint.csv.gz")

# 깊이 구간별 평균 — 처리군 - 대조군(rep2), 반복별
rows = []
for tp in ["LT","DH"]:
    t = o[o.timepoint == tp]
    for a_, b_ in [(200, 10**9)] + BINS:
        s = t[(t.n_genes_by_counts >= a_) & (t.n_genes_by_counts < b_)]
        ctrl = s[s.stimulus == "none"]
        for g in ["FOLFOX_rep2","FOLFOX_rep1","FOLFIRI_rep2","FOLFIRI_rep1"]:
            x = s[s.group == g]
            r = dict(timepoint=tp, bin=lab(a_,b_), group=g, n=len(x), n_ctrl=len(ctrl))
            for k in USE:
                r[f"{k}_diff"] = x[f"js_{k}"].mean() - ctrl[f"js_{k}"].mean() if len(x) and len(ctrl) else np.nan
            rows.append(r)
pd.DataFrame(rows).to_csv("rep_bybin.csv", index=False)

# H2 — CTRL_LT(rep2) 고정 기준선을 두 반복의 처리군에 적용
T, M = "js_C3_translation", "js_C4_mitotic"
h = []
lt = o[o.timepoint == "LT"]
for scope, (a_, b_) in [("LT 전체", (200, 10**9))] + [(f"LT {lab(a,b)}", (a,b)) for a,b in BINS]:
    s = lt[(lt.n_genes_by_counts >= a_) & (lt.n_genes_by_counts < b_)]
    ref = s[s.stimulus == "none"]
    if len(ref) < 30: continue
    for q in [0.20, 0.25, 0.30]:
        th, tm = ref[T].quantile(1-q), ref[M].quantile(q)
        for g in ["none_rep2","FOLFOX_rep2","FOLFOX_rep1","FOLFIRI_rep2","FOLFIRI_rep1"]:
            x = s[s.group == g]
            if not len(x): continue
            hi = x[T] >= th; lo = x[M] <= tm
            h.append(dict(scope=scope, q=q, group=g, n=len(x), trans_high_pct=100*hi.mean(), mito_low_pct=100*lo.mean(),
                          both_pct=100*(hi&lo).mean(), n_both=int((hi&lo).sum()), trans_in_mitolow_median=x.loc[lo,T].median()))
H = pd.DataFrame(h); H.to_csv("rep_H2.csv", index=False)
pd.set_option("display.width", 200)
print(pd.DataFrame(qc)[["file","replicate","n_before_qc","n_after_qc","median_genes"]].to_string(index=False))
print("\n[H2, q=0.25]"); print(H[H.q==0.25][["scope","group","n","trans_high_pct","mito_low_pct","both_pct"]].round(2).to_string(index=False))
print("\n완료. 결과 파일: rep_qc.csv, rep_bybin.csv, rep_H2.csv, scores_rep_joint.csv.gz")

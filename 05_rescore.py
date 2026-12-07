"""05_rescore.py — LT 세 샘플을 합쳐 공통 척도로 재채점하고, CTRL_LT 고정 기준선으로 H2를 다시 계산한다.
04_score.py는 샘플마다 score_genes를 따로 돌려 참조 유전자가 샘플마다 달랐다. 그래서 샘플 간 절대 기준선을 쓸 수 없었다.
출력: qc_counts.csv, geneset_coverage_final.csv, scores_LT_joint.csv.gz, result_H2_joint.csv, result_C3_decomp.csv
"""
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from genesets_paper import GENESETS

sc.settings.verbosity = 0
D = Path("./data")
GS = {k: list(v) for k, v in GENESETS.items()}
p53 = set(GS["C3_p53"]); tr = set(GS["C3_translation"])
GS["C3_no_p53"] = [g for g in GS["C3_full"] if g not in p53]
GS["C3_rest"] = [g for g in GS["C3_full"] if g not in p53 | tr]
LT = {"none": "HCT116_CTRL_LT_2.h5ad", "FOLFOX": "HCT116_FOLFOX_LT_2.h5ad", "FOLFIRI": "HCT116_FOLFIRI_LT_2.h5ad"}

def load(p):
    a = sc.read_h5ad(p)
    a.var_names = a.var["Symbol"].astype(str); a.var_names_make_unique()
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    n0 = a.n_obs
    a = a[(a.obs.n_genes_by_counts > 200) & (a.obs.pct_counts_mt < 20)].copy()
    return a, n0

# 1) QC 전후 세포 수 (12개 파일 전부)
qc, keep = [], {}
for p in sorted(D.glob("*_2.h5ad")):
    try:
        a, n0 = load(p)
    except Exception as e:
        print("  skip", p.name, e); continue
    qc.append(dict(file=p.name, n_before_qc=n0, n_after_qc=a.n_obs,
                   median_genes_after_qc=int(a.obs.n_genes_by_counts.median())))
    print(f"  {p.name:30s} QC 전 {n0:6d}  QC 후 {a.n_obs:6d}")
    for s, f in LT.items():
        if p.name == f:
            sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a); keep[s] = a
    del a
pd.DataFrame(qc).to_csv("qc_counts.csv", index=False)

# 2) LT 세 샘플 합치기 → 공통 참조 유전자로 채점
A = ad.concat([keep[s] for s in LT], join="inner", label="stimulus", keys=list(LT), index_unique="-")
cov = []
for k, genes in GS.items():
    found = [g for g in genes if g in A.var_names]
    cov.append(dict(geneset=k, n_defined=len(genes), n_found=len(found),
                    missing=";".join(g for g in genes if g not in A.var_names)))
    sc.tl.score_genes(A, found, score_name=f"js_{k}", random_state=0)      # 공통 참조
    A.obs[f"mean_{k}"] = np.asarray(A[:, found].X.mean(axis=1)).ravel()     # 참조 없이 평균 log 발현
pd.DataFrame(cov).to_csv("geneset_coverage_final.csv", index=False)
print(pd.DataFrame(cov)[["geneset", "n_defined", "n_found"]].to_string(index=False))
o = A.obs.copy(); o.to_csv("scores_LT_joint.csv.gz")

# 3) H2 — 기준선은 CTRL_LT에서만 만든다
ORD = ["none", "FOLFOX", "FOLFIRI"]
BINS = [(200, 300), (300, 500), (500, 1000), (1000, 4000), (4000, 8000), (8000, 10**9)]
def h2(sub, ref, scope, base, kind, q):
    T, M = f"{kind}_C3_translation", f"{kind}_C4_mitotic"
    th, tm = ref[T].quantile(1 - q), ref[M].quantile(q)
    out = []
    for s in ORD:
        g = sub[sub.stimulus == s]; hi = g[T] >= th; lo = g[M] <= tm; t_lo = g.loc[lo, T]
        out.append(dict(kind=kind, q=q, scope=scope, baseline=base, n_ref=len(ref), stimulus=s, n_cells=len(g),
                        trans_high_pct=100 * hi.mean(), mito_low_pct=100 * lo.mean(),
                        both_pct=100 * (hi & lo).mean(), n_both=int((hi & lo).sum()), n_mito_low=int(lo.sum()),
                        trans_in_mitolow_median=t_lo.median(), trans_in_mitolow_q25=t_lo.quantile(.25),
                        trans_in_mitolow_q75=t_lo.quantile(.75)))
    return out
rows = []
ctrl = o[o.stimulus == "none"]
for kind in ["js", "mean"]:
    for q in [0.20, 0.25, 0.30]:
        rows += h2(o, ctrl, "LT 전체", "CTRL_LT 전체", kind, q)
        for a_, b_ in BINS:
            sub = o[(o.n_genes_by_counts >= a_) & (o.n_genes_by_counts < b_)]
            ref = sub[sub.stimulus == "none"]
            lab = f"{a_}-{b_ if b_ < 1e9 else 'inf'}"
            if len(ref) >= 30: rows += h2(sub, ref, f"LT {lab}", f"CTRL_LT {lab}", kind, q)
R = pd.DataFrame(rows); R.to_csv("result_H2_joint.csv", index=False)
pd.set_option("display.width", 220)
print("\n[H2, q=0.25]")
print(R[R.q == 0.25][["kind", "scope", "stimulus", "n_cells", "n_ref", "trans_high_pct", "mito_low_pct",
                      "both_pct", "n_both", "trans_in_mitolow_median"]].round(2).to_string(index=False))

# 4) C3 분해 — p53 표적을 빼도 C3 상승이 유지되는가
dec = []
for kind in ["js", "mean"]:
    for a_, b_ in [(200, 10**9)] + BINS:
        sub = o[(o.n_genes_by_counts >= a_) & (o.n_genes_by_counts < b_)]
        for k in ["C3_full", "C3_no_p53", "C3_rest", "C3_translation", "C3_p53", "C4_mitotic"]:
            m = sub.groupby("stimulus", observed=True)[f"{kind}_{k}"].mean(); n = sub.stimulus.value_counts()
            dec.append(dict(kind=kind, bin=f"{a_}-{b_ if b_ < 1e9 else 'inf'}", geneset=k,
                            n_none=int(n.get("none", 0)), n_FOLFOX=int(n.get("FOLFOX", 0)), n_FOLFIRI=int(n.get("FOLFIRI", 0)),
                            none=m.get("none"), FOLFOX_minus_none=m.get("FOLFOX") - m.get("none"),
                            FOLFIRI_minus_none=m.get("FOLFIRI") - m.get("none")))
pd.DataFrame(dec).to_csv("result_C3_decomp.csv", index=False)
print("\n완료. 결과 파일 5개: qc_counts.csv, geneset_coverage_final.csv, scores_LT_joint.csv.gz, result_H2_joint.csv, result_C3_decomp.csv")

"""
E-MTAB-12950 (HCT116, FOLFOX/FOLFIRI) 시그니처 점수 — v3 (최종)
================================================================
유전자 세트를 Table S2(MOESM4) 실측 DEG에서 생성했습니다. genesets_paper.py 필요.

논문(Nakano et al., Cell Death Discov 2025;11:282)의 클러스터 구조:
  non-cycling : C0 (분비/분화), C2 (인터페론+p53), C3 (번역+p53)
  cycling     : C1 (생합성), C4 (분열), C5 (분열+인터페론)
  C3가 핵심 — 재증식 2일차의 C4day2(RPL17, EEF1G)에 대응.

검증 질문
---------
Q1  휴약(DH)에서 C3_translation 점수가 약물 노출 중(LT)보다 회복되는가?
Q2  DH 안에 "번역 높음 + 증식 낮음" 세포가 CTRL보다 많은가?
Q3  번역축(C3_translation)과 Wnt/MYC축이 서로 다른 세포에 있는가?
Q4  C3_translation 과 C3_p53 이 같이 움직이는가, 분리되는가?   <-- v3 추가
    (논문의 BMH-21 논리는 번역축에 기대지만, 상태 자체는 p53 상태이기도 함)
Q5  인터페론 축(C2_interferon)이 약물 처리로 올라가는가?        <-- v3 추가
    (논문 본문이 다루지 않은 축. 올라간다면 그 자체로 새 결과)

한계 (원고에 명시)
------------------
 - 조건당 생물학적 반복 1개 → 탐색적 분석, 효과크기+CI로 보고
 - PLR123(Matrigel 오가노이드, LGR5+ CSC 유래) vs HCT116(표준 세포주): 모델 불일치.
   "재현"이 아니라 "맥락 의존성 검증"으로 서술할 것.
 - HCT116은 TP53 야생형. C2/C3가 p53 표적이 풍부하므로 p53 상태가 교란/매개 변수.
   TP53 변이주(예: HT29)와 비교하면 Q4가 기전 질문으로 바뀜 → 자매 accession 확인 권장.

실행:  python 03_score_v3.py
"""

from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from genesets_paper import GENESETS as PAPER_SETS

DATA_DIR        = Path("./data")
GENE_SYMBOL_COL = None   # var_names가 Ensembl ID면 심볼 컬럼명 지정
X_IS_RAW_COUNTS = True   # 01_inspect.py 결과에 맞춰 조정

SAMPLES = {
    "HCT116_CTRL_8H_2.h5ad":     ("none",    "8h",  8),
    "HCT116_CTRL_16H_2.h5ad":    ("none",    "16h", 16),
    "HCT116_CTRL_LT_2.h5ad":     ("none",    "LT",  336),
    "HCT116_CTRL_DH_2.h5ad":     ("none",    "DH",  672),
    "HCT116_FOLFIRI_8H_2.h5ad":  ("FOLFIRI", "8h",  8),
    "HCT116_FOLFIRI_16H_2.h5ad": ("FOLFIRI", "16h", 16),
    "HCT116_FOLFIRI_LT_2.h5ad":  ("FOLFIRI", "LT",  336),
    "HCT116_FOLFIRI_DH_2.h5ad":  ("FOLFIRI", "DH",  672),
    "HCT116_FOLFOX_8H_2.h5ad":   ("FOLFOX",  "8h",  8),
    "HCT116_FOLFOX_16H_2.h5ad":  ("FOLFOX",  "16h", 16),
    "HCT116_FOLFOX_LT_2.h5ad":   ("FOLFOX",  "LT",  336),
    "HCT116_FOLFOX_DH_2.h5ad":   ("FOLFOX",  "DH",  672),
}
ORDER  = ["8h", "16h", "LT", "DH"]
COLORS = {"none": "#8c8c8c", "FOLFOX": "#2c7fb8", "FOLFIRI": "#d95f02"}

# ---------------------------------------------------------------------- 로드
adatas = []
print("[1] 로드")
for fn, (stim, tp, hrs) in SAMPLES.items():
    p = DATA_DIR / fn
    if not p.exists():
        print(f"  [skip] {fn}"); continue
    a = ad.read_h5ad(p)
    if GENE_SYMBOL_COL:
        a.var_names = a.var[GENE_SYMBOL_COL].astype(str)
    a.var_names_make_unique()
    a.obs["stimulus"], a.obs["timepoint"], a.obs["hours"] = stim, tp, hrs
    a.obs["sample"] = fn.replace("_2.h5ad", "")
    adatas.append(a); print(f"  [load] {fn:30s} {a.n_obs:>6d}")
if not adatas:
    raise SystemExit("./data/ 에 h5ad가 없습니다.")
adata = ad.concat(adatas, join="outer", index_unique="-")
del adatas
print(f"  합계 {adata.n_obs} x {adata.n_vars}")

print("[2] QC")
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, log1p=False)
n0 = adata.n_obs
adata = adata[(adata.obs.n_genes_by_counts > 200) & (adata.obs.pct_counts_mt < 20)].copy()
print(f"  {n0} -> {adata.n_obs}")

if X_IS_RAW_COUNTS:
    print("[3] normalize_total + log1p")
    sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
else:
    print("[3] 이미 정규화된 값으로 간주")

# ------------------------------------------------------------------- 점수
print("[4] 점수 계산")
sets = dict(PAPER_SETS)
sets["ribosomal_protein_all"] = sorted(
    g for g in adata.var_names
    if (g.startswith("RPL") or g.startswith("RPS")) and "MRP" not in g)

cov = []
for name, genes in sets.items():
    genes = sorted(set(genes))
    present = [g for g in genes if g in adata.var_names]
    missing = [g for g in genes if g not in adata.var_names]
    cov.append({"geneset": name, "n_defined": len(genes), "n_found": len(present),
                "frac_found": round(len(present) / len(genes), 3),
                "missing": ";".join(missing)})
    if len(present) < 3:
        print(f"  [경고] {name}: {len(present)}개 — 생략"); continue
    sc.tl.score_genes(adata, present, score_name=name, random_state=0)
    print(f"  {name:22s} {len(present):>3d}/{len(genes):>3d}")
pd.DataFrame(cov).to_csv("geneset_coverage.csv", index=False)
print("  → geneset_coverage.csv  (누락 유전자 확인용. frac_found가 낮으면 심볼 매핑 문제)")

score_cols = [c for c in sets if c in adata.obs.columns]
out = adata.obs[["sample", "stimulus", "timepoint", "hours", "n_genes_by_counts",
                 "total_counts", "pct_counts_mt"] + score_cols].copy()
out.to_csv("scores_percell.csv.gz", compression="gzip")

summ = (out.groupby(["stimulus", "timepoint", "hours"], observed=True)[score_cols]
          .agg(["mean", "std", "count"]))
summ.to_csv("scores_summary.csv")
print("\n[5] 샘플별 평균")
print(summ.xs("mean", axis=1, level=1).round(3).to_string())

# ---------------------------------------------- 효과크기 (반복 1개이므로 필수)
def hedges_g(x, y):
    nx, ny = len(x), len(y)
    if nx < 3 or ny < 3: return np.nan, np.nan, np.nan
    sp = np.sqrt(((nx-1)*x.var(ddof=1) + (ny-1)*y.var(ddof=1)) / (nx+ny-2))
    if sp == 0: return np.nan, np.nan, np.nan
    d = (x.mean() - y.mean()) / sp
    g = d * (1 - 3/(4*(nx+ny)-9))
    se = np.sqrt((nx+ny)/(nx*ny) + g**2/(2*(nx+ny-2)))
    return g, g-1.96*se, g+1.96*se

print("\n[6] 효과크기 — 각 처리군을 같은 시점 CTRL과 비교 (Hedges' g, 95% CI)")
rows = []
for col in score_cols:
    for tp in ORDER:
        ref = out[(out.stimulus == "none") & (out.timepoint == tp)][col]
        for stim in ["FOLFOX", "FOLFIRI"]:
            tgt = out[(out.stimulus == stim) & (out.timepoint == tp)][col]
            if len(ref) < 3 or len(tgt) < 3: continue
            g, lo_, hi_ = hedges_g(tgt, ref)
            rows.append({"geneset": col, "timepoint": tp, "stimulus": stim,
                         "n_treat": len(tgt), "n_ctrl": len(ref),
                         "g": g, "ci_lo": lo_, "ci_hi": hi_})
eff = pd.DataFrame(rows)
eff.to_csv("effect_sizes.csv", index=False)
if not eff.empty:
    piv = eff.pivot_table(index="geneset", columns=["stimulus", "timepoint"], values="g")
    piv = piv.reindex(columns=pd.MultiIndex.from_product([["FOLFOX","FOLFIRI"], ORDER]))
    print(piv.round(2).to_string())
    print("  → effect_sizes.csv (CI 포함)")

# ------------------------------------------------- Q2 중간 상태 세포
TR, PR = "C3_translation", "C4_mitotic"
print(f"\n[7] Q2  {TR} 높음 + {PR} 낮음 세포 비율  (기준선=CTRL 분포)")
if {TR, PR}.issubset(out.columns):
    ref = out[out.stimulus == "none"]
    thr_hi, thr_lo = ref[TR].quantile(0.75), ref[PR].quantile(0.25)
    out["intermediate"] = (out[TR] > thr_hi) & (out[PR] < thr_lo)
    frac = (out.groupby(["stimulus", "timepoint"], observed=True)["intermediate"]
              .agg(fraction="mean", n_pos="sum", n_cells="count"))
    frac["ci95"] = 1.96*np.sqrt(frac.fraction*(1-frac.fraction)/frac.n_cells)
    print(f"  임계: {TR}>{thr_hi:.3f}, {PR}<{thr_lo:.3f}")
    print(frac.round(4).to_string())
    frac.to_csv("intermediate_fraction.csv")

# ------------------------------------------- Q3/Q4 축 분리 (세포 수준 상관)
print("\n[8] Q3/Q4  축 간 Spearman 상관 (세포 수준)")
pairs = [(TR, "wnt_myc_axis"), (TR, "C3_p53"), (TR, PR),
         ("C2_interferon", PR), ("C2_interferon", "C3_p53")]
rows = []
for (stim, tp), gdf in out.groupby(["stimulus", "timepoint"], observed=True):
    if len(gdf) < 30: continue
    r = {"stimulus": stim, "timepoint": tp, "n": len(gdf)}
    for a_, b_ in pairs:
        if {a_, b_}.issubset(gdf.columns):
            r[f"r({a_[:12]},{b_[:12]})"] = gdf[a_].corr(gdf[b_], method="spearman")
    rows.append(r)
axis = pd.DataFrame(rows)
if not axis.empty:
    axis["_o"] = axis.timepoint.map({t: i for i, t in enumerate(ORDER)})
    axis = axis.sort_values(["stimulus", "_o"]).drop(columns="_o")
    print(axis.round(3).to_string(index=False))
    axis.to_csv("axis_separation.csv", index=False)

# ------------------------------------------------------------------ 그림
print("\n[9] 그림")
key = [c for c in ["C3_translation","C3_p53","C2_interferon","C4_mitotic",
                   "wnt_myc_axis","C0_secretory","ribosomal_protein_all","C5_ifn_cycling"]
       if c in out.columns]
ncol = 4; nrow = int(np.ceil(len(key)/ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(3.9*ncol, 3.4*nrow), squeeze=False)
for i, col in enumerate(key):
    ax = axes[i//ncol][i%ncol]
    for stim, c in COLORS.items():
        s = out[out.stimulus == stim]
        if s.empty: continue
        tps = [t for t in ORDER if (s.timepoint == t).any()]
        m  = [s.loc[s.timepoint == t, col].mean() for t in tps]
        se = [s.loc[s.timepoint == t, col].std()/np.sqrt((s.timepoint == t).sum()) for t in tps]
        ax.errorbar(tps, m, yerr=np.array(se)*1.96, marker="o", capsize=3, color=c, label=stim)
    ax.set_title(col, fontsize=9); ax.axhline(0, lw=.5, color="k", alpha=.3)
for j in range(len(key), nrow*ncol): axes[j//ncol][j%ncol].axis("off")
axes[0][0].set_ylabel("score (mean, 95% CI)"); axes[0][0].legend(frameon=False, fontsize=8)
plt.tight_layout(); plt.savefig("fig1_scores.png", dpi=180); plt.close()

if {TR, PR}.issubset(out.columns):
    conds = [(s, t) for s in ["none","FOLFOX","FOLFIRI"] for t in ["LT","DH"]
             if ((out.stimulus == s) & (out.timepoint == t)).any()]
    fig, axes = plt.subplots(1, len(conds), figsize=(2.9*len(conds), 3.1),
                             sharex=True, sharey=True, squeeze=False)
    for ax, (s, t) in zip(axes[0], conds):
        g = out[(out.stimulus == s) & (out.timepoint == t)]
        ax.scatter(g[PR], g[TR], s=2, alpha=.3, color=COLORS[s])
        ax.axvline(thr_lo, lw=.6, ls="--", color="r"); ax.axhline(thr_hi, lw=.6, ls="--", color="r")
        ax.set_title(f"{s} {t}\nn={len(g)}", fontsize=8); ax.set_xlabel(PR)
    axes[0][0].set_ylabel(TR)
    plt.tight_layout(); plt.savefig("fig2_translation_vs_mitotic.png", dpi=180); plt.close()

print("  fig1_scores.png, fig2_translation_vs_mitotic.png")
print("\n완료. 아래 CSV를 보내주세요:")
print("  scores_summary.csv / effect_sizes.csv / intermediate_fraction.csv")
print("  axis_separation.csv / geneset_coverage.csv")

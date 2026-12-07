"""07_timecourse.py — 네 시점(8H, 16H, LT, DH)을 시점마다 공통 참조로 채점해 처리군-대조군 차이의 궤적을 본다 (H1).
data 폴더에 있는 파일을 자동으로 찾는다: replicate 2는 *_2.h5ad, replicate 1은 접미사 없는 파일.
대조군은 같은 반복의 것이 있으면 그것을, 없으면 replicate 2의 것을 쓴다.
출력: tc_qc.csv, tc_bybin.csv, scores_tc_joint.csv.gz
"""
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from genesets_paper import GENESETS
sc.settings.verbosity = 0
D = Path("./data")
GS = {k: list(v) for k, v in GENESETS.items()}
USE = ["C3_translation", "C3_p53", "C4_mitotic", "C2_interferon", "wnt_myc_axis", "C0_secretory"]
TPS = ["8H", "16H", "LT", "DH"]; STIMS = {"CTRL": "none", "FOLFOX": "FOLFOX", "FOLFIRI": "FOLFIRI"}
BINS = [(200, 10**9), (200, 500), (500, 1000), (1000, 4000), (4000, 8000), (8000, 10**9)]
lab = lambda a, b: f"{a}-{b if b < 1e9 else 'inf'}"

qc, obs = [], []
for tp in TPS:
    parts = []
    for fs, stim in STIMS.items():
        for rep, fn in [("rep2", f"HCT116_{fs}_{tp}_2.h5ad"), ("rep1", f"HCT116_{fs}_{tp}.h5ad")]:
            p = D / fn
            if not p.exists(): continue
            try:
                a = sc.read_h5ad(p)
            except Exception as e:
                print("  skip", fn, e); continue
            if "Symbol" in a.var: a.var_names = a.var["Symbol"].astype(str)
            a.var_names_make_unique()
            a.var["mt"] = a.var_names.str.startswith("MT-")
            sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
            n0 = a.n_obs
            a = a[(a.obs.n_genes_by_counts > 200) & (a.obs.pct_counts_mt < 20)].copy()
            qc.append(dict(timepoint=tp, stimulus=stim, replicate=rep, n_before_qc=n0, n_after_qc=a.n_obs,
                           median_genes=int(a.obs.n_genes_by_counts.median())))
            print(f"  {tp:4s} {stim:8s} {rep}  QC {n0:5d} -> {a.n_obs:5d}  median genes {int(a.obs.n_genes_by_counts.median()):5d}")
            sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
            a.obs["timepoint"] = tp; a.obs["stimulus"] = stim; a.obs["replicate"] = rep
            parts.append(a)
    if not parts: continue
    A = ad.concat(parts, join="inner", index_unique="-"); del parts
    for k in USE:
        sc.tl.score_genes(A, [g for g in GS[k] if g in A.var_names], score_name=f"js_{k}", random_state=0)
    obs.append(A.obs[["timepoint", "stimulus", "replicate", "n_genes_by_counts"] + [f"js_{k}" for k in USE]].copy()); del A
pd.DataFrame(qc).to_csv("tc_qc.csv", index=False)
o = pd.concat(obs); o.to_csv("scores_tc_joint.csv.gz")

rows = []
for tp in TPS:
    t = o[o.timepoint == tp]
    for rep in ["rep2", "rep1"]:
        ctrl_rep = rep if ((t.stimulus == "none") & (t.replicate == rep)).any() else "rep2"
        for a_, b_ in BINS:
            s = t[(t.n_genes_by_counts >= a_) & (t.n_genes_by_counts < b_)]
            c = s[(s.stimulus == "none") & (s.replicate == ctrl_rep)]
            for stim in ["FOLFOX", "FOLFIRI"]:
                x = s[(s.stimulus == stim) & (s.replicate == rep)]
                if not len(x): continue
                r = dict(timepoint=tp, replicate=rep, control_from=ctrl_rep, bin=lab(a_, b_), stimulus=stim, n=len(x), n_ctrl=len(c),
                         enough=(len(x) >= 30) and (len(c) >= 30))
                for k in USE:
                    r[f"{k}_diff"] = x[f"js_{k}"].mean() - c[f"js_{k}"].mean() if len(c) else np.nan
                rows.append(r)
R = pd.DataFrame(rows); R.to_csv("tc_bybin.csv", index=False)
pd.set_option("display.width", 220)
show = R[R.enough][["timepoint", "replicate", "bin", "stimulus", "n", "n_ctrl", "C3_translation_diff", "C3_p53_diff", "C4_mitotic_diff"]]
print(show.round(3).to_string(index=False))
print("\n완료. 결과 파일: tc_qc.csv, tc_bybin.csv, scores_tc_joint.csv.gz")

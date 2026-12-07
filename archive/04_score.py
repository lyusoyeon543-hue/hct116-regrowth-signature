from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from genesets_paper import GENESETS
sc.settings.verbosity = 0

D = Path("./data")
S = {"HCT116_CTRL_8H_2.h5ad":("none","8h",8), "HCT116_CTRL_16H_2.h5ad":("none","16h",16),
     "HCT116_CTRL_LT_2.h5ad":("none","LT",336), "HCT116_CTRL_DH_2.h5ad":("none","DH",672),
     "HCT116_FOLFIRI_8H_2.h5ad":("FOLFIRI","8h",8), "HCT116_FOLFIRI_16H_2.h5ad":("FOLFIRI","16h",16),
     "HCT116_FOLFIRI_LT_2.h5ad":("FOLFIRI","LT",336), "HCT116_FOLFIRI_DH_2.h5ad":("FOLFIRI","DH",672),
     "HCT116_FOLFOX_8H_2.h5ad":("FOLFOX","8h",8), "HCT116_FOLFOX_16H_2.h5ad":("FOLFOX","16h",16),
     "HCT116_FOLFOX_LT_2.h5ad":("FOLFOX","LT",336), "HCT116_FOLFOX_DH_2.h5ad":("FOLFOX","DH",672)}

rows, cov = [], []
for fn,(stim,tp,hrs) in S.items():
    p = D/fn
    if not p.exists():
        print("  skip (없음)  ", fn); continue
    try:
        a = ad.read_h5ad(p)
    except Exception:
        print("  skip (잘림)  ", fn); continue
    a.var_names = a.var["Symbol"].astype(str)
    a.var_names_make_unique()
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, log1p=False)
    n0 = a.n_obs
    a = a[(a.obs.n_genes_by_counts > 200) & (a.obs.pct_counts_mt < 20)].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    gs = dict(GENESETS)
    gs["ribosomal_protein_all"] = [g for g in a.var_names if (g.startswith("RPL") or g.startswith("RPS")) and "MRP" not in g]
    for k, v in gs.items():
        pres = sorted({g for g in v if g in a.var_names})
        cov.append({"sample": fn, "geneset": k, "n_def": len(set(v)), "n_found": len(pres)})
        if len(pres) >= 3:
            sc.tl.score_genes(a, pres, score_name=k, random_state=0)
    cols = [k for k in gs if k in a.obs.columns]
    o = a.obs[["n_genes_by_counts","total_counts","pct_counts_mt"]+cols].copy()
    o["sample"] = fn.replace("_2.h5ad",""); o["stimulus"] = stim
    o["timepoint"] = tp; o["hours"] = hrs
    rows.append(o)
    print(f"  {fn.replace('_2.h5ad',''):26s} cells {n0}->{a.n_obs:5d}  median_genes {np.median(a.obs.n_genes_by_counts):6.0f}  sets {len(cols)}")
    del a

out = pd.concat(rows, ignore_index=False)
out.to_csv("scores_percell.csv.gz", compression="gzip")
pd.DataFrame(cov).to_csv("geneset_coverage.csv", index=False)

print("\n=== median genes/cell ===")
d = out.groupby(["stimulus","timepoint"], observed=True)["n_genes_by_counts"].median().unstack()
print(d.reindex(columns=[c for c in ["8h","16h","LT","DH"] if c in d.columns]).round(0).to_string())
print("\n=== 유전자 세트 검출률 (첫 샘플) ===")
c0 = pd.DataFrame(cov); c0 = c0[c0["sample"]==c0["sample"].iloc[0]]
print(c0[["geneset","n_def","n_found"]].to_string(index=False))
print("\n저장: scores_percell.csv.gz, geneset_coverage.csv")

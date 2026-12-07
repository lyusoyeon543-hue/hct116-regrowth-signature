"""
E-MTAB-12950 (HCT116 + FOLFOX/FOLFIRI time course) 점검 스크립트
=================================================================
목적: 본격 분석 전에 h5ad 파일 안에 무엇이 들어 있는지 확인한다.
      여기서 확인되는 내용에 따라 다음 단계 설계가 달라진다.

사전 준비
---------
1) 아래에서 h5ad 12개를 내려받아 ./data/ 에 둔다.
   https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12950
   (Files 탭에서 *.h5ad 검색)

2) 환경:  pip install scanpy anndata pandas

실행:  python 01_inspect.py
"""

from pathlib import Path
import anndata as ad
import pandas as pd

DATA_DIR = Path("./data")

# SDRF의 Source Name 기준 12개 샘플.
# 파일명 규칙: HCT116_<stimulus>_<timepoint>_2.h5ad
SAMPLES = {
    # (stimulus, timepoint_label, hours)
    "HCT116_CTRL_8H_2.h5ad":     ("none",    "8h",   8),
    "HCT116_CTRL_16H_2.h5ad":    ("none",    "16h",  16),
    "HCT116_CTRL_LT_2.h5ad":     ("none",    "LT",   336),
    "HCT116_CTRL_DH_2.h5ad":     ("none",    "DH",   672),
    "HCT116_FOLFIRI_8H_2.h5ad":  ("FOLFIRI", "8h",   8),
    "HCT116_FOLFIRI_16H_2.h5ad": ("FOLFIRI", "16h",  16),
    "HCT116_FOLFIRI_LT_2.h5ad":  ("FOLFIRI", "LT",   336),
    "HCT116_FOLFIRI_DH_2.h5ad":  ("FOLFIRI", "DH",   672),
    "HCT116_FOLFOX_8H_2.h5ad":   ("FOLFOX",  "8h",   8),
    "HCT116_FOLFOX_16H_2.h5ad":  ("FOLFOX",  "16h",  16),
    "HCT116_FOLFOX_LT_2.h5ad":   ("FOLFOX",  "LT",   336),
    "HCT116_FOLFOX_DH_2.h5ad":   ("FOLFOX",  "DH",   672),
}

# 점검 1: 파일이 다 있는지
print("=" * 70)
print("[1] 파일 존재 확인")
print("=" * 70)
missing = [f for f in SAMPLES if not (DATA_DIR / f).exists()]
present = [f for f in SAMPLES if (DATA_DIR / f).exists()]
print(f"  있음: {len(present)}/12")
if missing:
    print(f"  없음: {missing}")
    print("\n  >> 최소한 CTRL_LT, CTRL_DH, FOLFIRI_LT, FOLFIRI_DH 네 개는 필요합니다.")
if not present:
    raise SystemExit("\nh5ad 파일을 ./data/ 에 먼저 내려받으세요.")

rows = []
for fname in present:
    stim, tp_label, hours = SAMPLES[fname]
    a = ad.read_h5ad(DATA_DIR / fname)

    print("\n" + "=" * 70)
    print(f"[{fname}]  stimulus={stim}  timepoint={tp_label} ({hours}h)")
    print("=" * 70)
    print(f"  shape            : {a.n_obs} cells x {a.n_vars} genes")
    print(f"  X dtype          : {a.X.dtype}")

    # 점검 2 : obs에 세포별 라벨이 있는가 (클러스터/상태/세포주기)
    print(f"  obs columns ({len(a.obs.columns)}) : {list(a.obs.columns)}")

    # 점검 3 : var에 유전자 심볼이 있는가 (Ensembl ID만 있으면 매핑 필요)
    print(f"  var columns      : {list(a.var.columns)}")
    print(f"  var_names 예시    : {list(a.var_names[:5])}")

    # 점검 4 : RNA velocity 가능한가 (spliced/unspliced layer)
    print(f"  layers           : {list(a.layers.keys()) or '없음'}")
    has_velo = {"spliced", "unspliced"}.issubset(set(a.layers.keys()))
    print(f"  velocity 가능     : {'예' if has_velo else '아니오'}")

    # 점검 5 : 전처리가 이미 되어 있는가 (raw count인지 normalize된 값인지)
    import numpy as np
    sub = a.X[:50]
    sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
    is_int = bool(np.allclose(sub, np.round(sub)))
    print(f"  X가 정수(raw count): {'예' if is_int else '아니오 (이미 변환된 값)'}")
    print(f"  X 최대값          : {float(sub.max()):.2f}")
    print(f"  obsm (임베딩)     : {list(a.obsm.keys()) or '없음'}")

    # 관심 유전자가 실제로 들어 있는지 — 시그니처 정의 전에 확인 필요
    probe = ["MKI67", "HMGCS2", "LGR5", "CD44", "RPL5", "RPS6", "POLR1A", "NPM1", "MYC", "CDKN1A"]
    found = [g for g in probe if g in a.var_names]
    print(f"  주요 유전자 존재   : {found}")
    print(f"           누락     : {[g for g in probe if g not in found]}")

    rows.append({
        "file": fname, "stimulus": stim, "timepoint": tp_label, "hours": hours,
        "n_cells": a.n_obs, "n_genes": a.n_vars,
        "obs_cols": len(a.obs.columns), "has_velocity": has_velo,
        "raw_counts": is_int,
    })
    del a

print("\n" + "=" * 70)
print("[요약]")
print("=" * 70)
summary = pd.DataFrame(rows).sort_values(["stimulus", "hours"])
print(summary.to_string(index=False))
summary.to_csv("inspect_summary.csv", index=False)
print("\n→ inspect_summary.csv 저장")
print("\n이 출력을 그대로 복사해서 보내주시면 다음 단계를 설계합니다.")

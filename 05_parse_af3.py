"""AlphaFold Server 결과(zip 해제 폴더)에서 신뢰도 지표를 추출해 data/iptm.csv 생성.

추출 지표
  iptm_global     : 전체 복합체 ipTM (수용체 이량체 계면이 포함되어 높게 나옴)
  iptm_interface  : 펩타이드(C) ↔ 수용체(A 또는 B) 쌍 ipTM 의 최댓값  ← 본 분석의 핵심 지표
  ptm, ranking_score, has_clash, fraction_disordered
  plddt_peptide   : 펩타이드 체인 원자 pLDDT 평균
"""
import json, glob, os, re
import numpy as np, pandas as pd

META = {
    "c1_ex27_rad51": ("C1", "Ex27", "RAD51", "cognate"),
    "c2_ex27_dmc1":  ("C2", "Ex27", "DMC1",  "non-cognate"),
    "c3_ex14_dmc1":  ("C3", "Ex14", "DMC1",  "cognate"),
    "c4_ex14_rad51": ("C4", "Ex14", "RAD51", "non-cognate"),
}

rows = []
for d in sorted(glob.glob("af3_raw/*")):
    key = next((k for k in META if k in os.path.basename(d)), None)
    if key is None:
        continue
    combo_id, pep, rec, cog = META[key]
    for sfile in sorted(glob.glob(os.path.join(d, "*summary_confidences_*.json"))):
        idx = int(re.search(r"_(\d+)\.json$", sfile).group(1))
        s = json.load(open(sfile))
        cid = s["chain_ids"]
        pair = np.array(s["chain_pair_iptm"], dtype=float)
        ci = cid.index("C")                      # 펩타이드 체인
        others = [i for i, c in enumerate(cid) if c != "C"]
        iptm_if = float(max(pair[ci, j] for j in others))

        ffile = sfile.replace("summary_confidences", "full_data")
        plddt_pep = np.nan
        if os.path.exists(ffile):
            f = json.load(open(ffile))
            ac = np.array(f["atom_chain_ids"])
            ap = np.array(f["atom_plddts"], dtype=float)
            plddt_pep = round(float(ap[ac == "C"].mean()), 2)

        rows.append({
            "combo_id": combo_id, "peptide": pep, "receptor": rec, "cognate": cog,
            "seed": idx + 1,
            "iptm_global": s["iptm"], "iptm_interface": round(iptm_if, 3),
            "ptm": s["ptm"], "ranking_score": s["ranking_score"],
            "chain_iptm_peptide": s["chain_iptm"][ci],
            "plddt_peptide": plddt_pep,
            "has_clash": s["has_clash"], "fraction_disordered": s["fraction_disordered"],
        })

df = pd.DataFrame(rows).sort_values(["combo_id", "seed"])
df["ipTM"] = df["iptm_interface"]          # 그림 스크립트 호환용
df.to_csv("data/iptm.csv", index=False, encoding="utf-8-sig")

print(df.to_string(index=False))
print()
summ = df.groupby(["combo_id", "peptide", "receptor", "cognate"]).agg(
    iptm_if_mean=("iptm_interface", "mean"), iptm_if_sd=("iptm_interface", "std"),
    iptm_global_mean=("iptm_global", "mean"),
    plddt_pep_mean=("plddt_peptide", "mean")).round(3)
print(summ.to_string())

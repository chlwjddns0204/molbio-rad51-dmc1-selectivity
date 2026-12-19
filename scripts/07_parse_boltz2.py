"""Tamarind Boltz-2 배치 결과(zip 해제 폴더) → data/affinity.csv

- 친화도와 결합확률은 작업(리간드-표적 쌍)당 1개 값이며 5개 모델에 동일하게 기록된다.
- ligand_iptm 은 모델 5개의 평균과 최댓값을 함께 남긴다.
"""
import os, glob, pandas as pd, numpy as np

jmap = pd.read_csv("inputs/boltz2_job_map.csv")
rows = []
for d in sorted(glob.glob("boltz_raw/*-RAD51_DMC1_boltz2"), key=lambda x: int(os.path.basename(x).split("-")[0])):
    n = int(os.path.basename(d).split("-")[0])
    m = pd.read_csv(os.path.join(d, "metrics.csv"))
    meta = jmap[jmap.row == n].iloc[0]
    aff_col = [c for c in m.columns if "Binding Affinity" in c][0]
    aff = m[aff_col].dropna().unique()
    prob = m["Binding Probability"].dropna().unique()
    assert len(aff) == 1 and len(prob) == 1, (n, aff, prob)
    rows.append({
        "row": n, "target": meta.target, "ligand_id": meta.ligand_id,
        "ligand_name": meta.ligand_name, "group": meta.group,
        "CID": meta.CID, "MW": meta.MW, "XLogP": meta.XLogP,
        "affinity_kcal_mol": round(float(aff[0]), 3),
        "binder_probability": round(float(prob[0]), 4),
        "ligand_iptm_mean": round(float(m["ligand_iptm"].mean()), 3),
        "ligand_iptm_best": round(float(m["ligand_iptm"].max()), 3),
        "complex_plddt_mean": round(float(m["complex_plddt"].mean()), 3),
        "confidence_best": round(float(m["confidence_score"].max()), 3),
    })

df = pd.DataFrame(rows)
# 그림 스크립트 호환 컬럼
df["affinity_pred_value"] = df["affinity_kcal_mol"]
df.to_csv("data/affinity.csv", index=False, encoding="utf-8-sig")
print(df[["row","target","ligand_name","group","affinity_kcal_mol","binder_probability",
          "ligand_iptm_mean","complex_plddt_mean"]].to_string(index=False))
print()
w = df.pivot_table(index=["ligand_name","group"], columns="target",
                   values="affinity_kcal_mol").reset_index()
w["delta_DMC1_minus_RAD51"] = (w["DMC1"] - w["RAD51"]).round(3)
print(w.to_string(index=False))
print()
print("표적별 중앙값:", df.groupby("target")["affinity_kcal_mol"].median().round(3).to_dict())

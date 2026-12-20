"""실제 데이터가 나오기 전에 그림 코드를 검증하기 위한 더미 데이터 생성.
실제 결과가 나오면 data/ 의 *_DUMMY.csv 를 지우고 실제 CSV로 교체할 것."""
import numpy as np, pandas as pd
rng = np.random.default_rng(20261220)

lig = pd.read_csv("data/ligands.csv")

rows = []
for _, r in lig.iterrows():
    base = {"A_PPI_FxxA": -0.5, "B_filament": 0.3, "C_control": 1.1}[r["group"]]
    for tgt in ("RAD51", "DMC1"):
        rows.append({"ligand_id": r["ligand_id"], "ligand_name": r["ligand_name"],
                     "group": r["group"], "target": tgt, "MW": r["MW"],
                     "affinity_pred_value": round(base + rng.normal(0, 0.45), 3),
                     "binder_probability": round(float(np.clip(rng.normal(0.6, 0.2), 0, 1)), 3)})
pd.DataFrame(rows).to_csv("data/affinity_DUMMY.csv", index=False)

combos = [("C1", "Ex27", "RAD51", "cognate", 0.82), ("C2", "Ex27", "DMC1", "non-cognate", 0.44),
          ("C3", "Ex14", "DMC1", "cognate", 0.78), ("C4", "Ex14", "RAD51", "non-cognate", 0.39)]
rows = []
for cid, pep, rec, cog, mu in combos:
    for seed in range(1, 6):
        rows.append({"combo_id": cid, "peptide": pep, "receptor": rec, "cognate": cog,
                     "seed": seed, "ipTM": round(float(np.clip(rng.normal(mu, .05), 0, 1)), 3)})
pd.DataFrame(rows).to_csv("data/iptm_DUMMY.csv", index=False)
print("더미 데이터 생성 완료: data/affinity_DUMMY.csv, data/iptm_DUMMY.csv")

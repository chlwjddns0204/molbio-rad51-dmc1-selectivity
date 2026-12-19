# RAD51 / DMC1 선택성 분석 — 분자생물학 과제

BRCA2 PhePP 결합 포켓의 발산을 이용해 **RAD51 선택적 상동재조합 억제 전략**을
in silico로 검증하는 분석 코드입니다.

> 인천대학교 분자생물학 (2026) · 제1과제: 관심 분자를 활용한 연구 및 바이오 기술 개발 제안서

---

## 핵심 가설

RAD51과 DMC1은 서열이 54% 동일하고 BRC(FxxA) 포켓을 공유하므로, 기존 FxxA 표적
저해제로는 두 재조합효소를 구분할 수 없다. 반면 **PhePP(FxPP) 결합 루프는 발산**
(RAD51 `178-YGLS-181` / DMC1 `177-FNVD-180`)해 있으므로, 이 포켓을 표적하면
감수분열 특이적 DMC1을 회피하면서 RAD51만 선택적으로 조절할 수 있다.

---

## 분석 파이프라인

```
① 데이터 수집          UniProt · NCBI BLAST · RCSB PDB · PubChem
        │
② 엑셀 정리            데이터_수집_양식_RAD51_DMC1.xlsx  (시트별 입력)
        │
③ CSV 변환             다른 이름으로 저장 → CSV UTF-8 → data/
        │
④ 파이썬 분석·시각화    scripts/*.py  →  figures/*.png
```

엑셀을 중간 단계로 둔 이유는 서로 다른 웹 도구(AlphaFold Server, Boltz-2)의
출력을 사람이 검수하며 모으기 위해서이고, CSV로 내보낸 뒤부터는 코드가 전 과정을
재현하도록 하여 **분석의 재현성(reproducibility)** 을 확보했습니다.

---

## 폴더 구조

```
.
├── data/                       입력 데이터
│   ├── RAD51_Q06609.fasta      UniProt Swiss-Prot
│   ├── DMC1_Q14565.fasta
│   ├── BRCA2_P51587.fasta
│   ├── ligands.csv             PubChem 리간드 9종 (CID·SMILES·MW·XLogP)
│   ├── iptm.csv                AlphaFold3 2×2 교차 예측 결과
│   └── affinity.csv            Boltz-2 친화도 예측 결과
├── scripts/
│   ├── _style.py               공통 플롯 스타일
│   ├── 01_align_rad51_dmc1.py  서열 정렬 (BLAST 사전 검증)
│   ├── 02_fig_iptm_2x2.py      그림 2
│   ├── 03_fig_affinity_box.py  그림 3
│   ├── 04_fig_selectivity_scatter.py  그림 4
│   └── make_dummy_data.py      코드 검증용 더미 데이터 생성
├── figures/                    출력 그림 (300 dpi PNG)
├── results/                    정렬 리포트 등
├── requirements.txt
└── run_all.sh
```

---

## 실행 방법

```bash
pip install -r requirements.txt
bash run_all.sh
```

`data/affinity.csv` · `data/iptm.csv` 가 없으면 `*_DUMMY.csv` 로 자동 대체되며,
이 경우 실행 시 콘솔에 경고가 출력됩니다.

---

## 그림 목록

| 파일 | 내용 | 역할 |
|---|---|---|
| `fig2_iptm_2x2.png` | BRCA2 Ex14/Ex27 × RAD51/DMC1 교차 예측 ipTM (평균±SD, n=5) | 방법 검증 (양성 대조군) |
| `fig3_affinity_box.png` | 기존 저해제 9종의 표적별 예측 친화도 분포 (중앙값·사분위) | 선택성 부재 입증 |
| `fig4_selectivity_scatter.png` | RAD51 vs DMC1 친화도 산점도 (y=x 기준선) | 선택성 창 제시 |

---

## 단위 표기

- `affinity_pred_value` : Boltz-2 연속 출력. **log₁₀(IC₅₀), IC₅₀ 단위는 μM.**
  값이 낮을수록 강한 결합. kcal/mol이 아님.
- `binder_probability` : binder 대 decoy 분류 확률 (0–1). 친화도 크기와는 다른 지표.
- `ipTM` : 서로 다른 분자 간 계면 예측 신뢰도. 0.8 이상이면 고신뢰.

모든 수치는 **in silico 예측값**이며 실험 측정값이 아닙니다.

---

## 사용 도구

PubMed · UniProt · NCBI BLAST(blastp) · RCSB PDB · PubChem ·
AlphaFold3 (AlphaFold Server) · Boltz-2 · RFdiffusion / ProteinMPNN ·
Tamarind Bio / Neurosnap · HanjariFold Refine

## 주요 참고문헌

1. Scott DE et al. *Cell Chem Biol* 28:835 (2021) — CAM833, FxxA 포켓 PPI 저해제
2. Dunce JM & Davies OR et al. *Nat Commun* (2024) — BRCA2 PhePP–DMC1 구조 (PDB 8R2G)
3. *Nucleic Acids Res* 52:7337 (2024) — FxxA·FxPP 이중 계면
4. Thorslund T et al. *EMBO J* (2007) — BRCA2–DMC1 상호작용
5. *EMBO Rep* 24:e56834 (2023) — AlphaFold 기반 PPI 계면 탐색 방법론

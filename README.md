# RAD51 / DMC1 선택성 분석 — 분자생물학 과제

BRCA2 PhePP 결합 포켓의 발산을 이용해 **RAD51 선택적 상동재조합 억제 전략**을
in silico로 검증하는 분석 코드입니다.

> 인천대학교 분자생물학 (2026) · 제1과제: 관심 분자를 활용한 연구 및 바이오 기술 개발 제안서

---

## 핵심 가설

RAD51과 DMC1은 서열이 **54% 동일**(NCBI blastp: 53.99%, query cover 96%, E = 3e-122)하고
BRC(FxxA) 포켓을 공유하므로, 기존 FxxA 표적 저해제로는 두 재조합효소를 구분하기 어렵다.
반면 **PhePP(FxPP) 결합 루프는 발산**(RAD51 `178-YGLS-181` / DMC1 `177-FNVD-180`)해 있으므로,
이 포켓을 표적하면 감수분열 특이적 DMC1을 회피하면서 RAD51만 선택적으로 조절할 수 있다.

---

## 분석 파이프라인

```
① 데이터 수집      UniProt · NCBI BLAST · RCSB PDB · PubChem
        │
② 엑셀 정리        data_collection_RAD51_DMC1.xlsx  (시트별 입력)
        │
③ CSV 변환         다른 이름으로 저장 → CSV UTF-8 → data/
        │
④ 파이썬 분석·시각화  scripts/*.py  →  figures/*.png
```

엑셀을 중간 단계로 둔 이유는 서로 다른 웹 도구(AlphaFold Server, Boltz-2)의 출력을
사람이 검수하며 모으기 위해서이고, CSV로 내보낸 뒤부터는 코드가 전 과정을 재현하도록 하여
**분석의 재현성(reproducibility)** 을 확보했습니다.

---

## 폴더 구조

```
.
├── data/                              입력 데이터
│   ├── RAD51_Q06609.fasta             UniProt Swiss-Prot
│   ├── DMC1_Q14565.fasta
│   ├── BRCA2_P51587.fasta
│   ├── ligands.csv                    PubChem 리간드 9종 (CID·SMILES·MW·XLogP)
│   ├── iptm.csv                       AlphaFold3 2×2 교차 예측 결과
│   └── affinity.csv                   Boltz-2 친화도 예측 결과
├── inputs/                            각 웹 도구에 넣은 입력 파일
│   ├── af3_jobs.json                  AlphaFold Server 작업 4개
│   ├── boltz2_proteins_10.txt         Boltz-2 배치 단백질 10줄
│   ├── boltz2_ligands_10.txt          Boltz-2 배치 리간드 10줄
│   └── boltz2_job_map.csv             작업 번호 ↔ 표적·리간드 대응표
├── scripts/
│   ├── _style.py                      공통 플롯 스타일
│   ├── 01_align_rad51_dmc1.py         서열 정렬 (BLAST 사전 검증)
│   ├── 02_fig_iptm_2x2.py             그림 2
│   ├── 03_fig_affinity_box.py         그림 3
│   ├── 04_fig_selectivity_scatter.py  그림 4
│   ├── 05_parse_af3.py                AlphaFold3 결과 파싱 → data/iptm.csv
│   ├── 06_fig_identity_profile.py     그림 1
│   ├── 07_parse_boltz2.py             Boltz-2 결과 파싱 → data/affinity.csv
│   └── make_dummy_data.py             코드 검증용 더미 데이터 생성
├── figures/                           출력 그림 (300 dpi PNG)
├── results/                           정렬 리포트 등
├── requirements.txt
└── run_all.sh
```

---

## 실행 방법

```bash
pip install -r requirements.txt
bash run_all.sh
```

---

## 그림 목록

| 파일 | 내용 | 역할 |
|---|---|---|
| `fig1_identity_profile.png` | RAD51/DMC1 국소 서열 동일성 프로파일 (11잔기 슬라이딩 윈도우) | 전제 — PhePP 루프는 보존 최소점 |
| `fig2_iptm_2x2.png` | BRCA2 Ex14/Ex27 × RAD51/DMC1 교차 예측 계면 ipTM (평균±SD, n=5) | 방법 검증 (양성 대조군) |
| `fig3_affinity_box.png` | 리간드 5종의 표적별 예측 친화도 분포 (중앙값·사분위) | 전반적 선택성 부재 입증 |
| `fig4_selectivity_scatter.png` | RAD51 vs DMC1 친화도 산점도 (y=x 기준선) | 선택성 창 제시 |

### 주요 수치

| 항목 | 값 |
|---|---|
| 전체 서열 동일성 | 53.99% (176/326) |
| PhePP 루프 구간(174–185) 동일성 | 25.0% |
| 상·하류 플랭크 동일성 | 68.8% / 66.7% |
| 계면 ipTM — Ex27+RAD51 / Ex27+DMC1 | 0.29 ± 0.03 / 0.10 ± 0.03 (3.0배) |
| 계면 ipTM — Ex14+DMC1 / Ex14+RAD51 | 0.55 ± 0.01 / 0.17 ± 0.004 (3.3배) |
| 예측 친화도 중앙값 — RAD51 / DMC1 | −6.83 / −7.07 kcal/mol |
| CAM833 — RAD51 / DMC1 | −10.59 / −8.10 kcal/mol (Δ 2.49) |

---

## 지표와 단위

- **예측 친화도** : Boltz-2 친화도 헤드 출력. Tamarind Bio는 이를 **kcal/mol** 로 환산해
  `pIC50 Binding Affinity (kcal/mol)` 컬럼으로 제공한다. **값이 더 음수일수록 강한 결합.**
  (Boltz-2 원본 출력은 log₁₀(IC₅₀), IC₅₀ 단위 μM이며 Tamarind가 변환한 값이다.)
- **binder probability** : binder 대 decoy 분류 확률 (0–1). 친화도 크기와는 다른 지표.
- **계면 ipTM** : 수용체를 이량체로 모델링했으므로 전체 ipTM에는 수용체–수용체 계면이 섞인다.
  따라서 펩타이드 체인(C)과 수용체 체인(A/B) 사이의 `chain_pair_iptm` 최댓값을 계면 ipTM으로
  정의해 비교했다.
- 모든 수치는 **in silico 예측값**이며 실험 측정값이 아니다.

---

## 사용 도구

**실제 실행** — PubMed · UniProt · NCBI BLAST(blastp) · RCSB PDB · PubChem ·
AlphaFold3 (AlphaFold Server) · Boltz-2 v2.2.1 (Tamarind Bio)

**제안서의 향후 계획** — RFD3 / RFdiffusion → ProteinMPNN → AlphaFold3·Boltz-2 재검증
(3단계 de novo 설계 순환 파이프라인)

---

## 주요 참고문헌

1. Scott DE et al. *Cell Chem Biol* 28:835 (2021) — CAM833, FxxA 포켓 PPI 저해제
2. Dunce JM & Davies OR et al. *Nat Commun* (2024) — BRCA2 PhePP–DMC1 구조 (PDB 8R2G)
3. *Nucleic Acids Res* 52:7337 (2024) — FxxA·FxPP 이중 계면
4. Thorslund T et al. *EMBO J* (2007) — BRCA2–DMC1 상호작용
5. *EMBO Rep* 24:e56834 (2023) — AlphaFold 기반 PPI 계면 탐색 방법론

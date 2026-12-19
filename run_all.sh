#!/usr/bin/env bash
# 전체 분석 재현 스크립트
set -e
python3 scripts/01_align_rad51_dmc1.py > results/alignment_report.txt
python3 scripts/02_fig_iptm_2x2.py
python3 scripts/03_fig_affinity_box.py
python3 scripts/04_fig_selectivity_scatter.py
echo "완료 — figures/ 폴더를 확인하세요."

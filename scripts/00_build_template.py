import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

F = "Arial"
H  = Font(name=F, bold=True, size=11, color="FFFFFF")
B  = Font(name=F, bold=True, size=11)
N  = Font(name=F, size=10)
NI = Font(name=F, size=10, italic=True, color="808080")
HDR  = PatternFill("solid", fgColor="2F5597")
FILL = PatternFill("solid", fgColor="FFFF00")   # 사용자가 채울 칸
DONE = PatternFill("solid", fgColor="E2EFDA")   # 수집 완료
thin = Side(style="thin", color="BFBFBF")
BD = Border(left=thin, right=thin, top=thin, bottom=thin)

wb = openpyxl.Workbook()

def sheet(name, headers, widths, rows=None, fill=None, freeze="A2"):
    ws = wb.create_sheet(name)
    for i, h in enumerate(headers, 1):
        c = ws.cell(1, i, h); c.font = H; c.fill = HDR; c.border = BD
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.column_dimensions[get_column_letter(i)].width = widths[i-1]
    if rows:
        for r, row in enumerate(rows, 2):
            for i, v in enumerate(row, 1):
                c = ws.cell(r, i, v); c.font = N; c.border = BD
                if fill: c.fill = fill
                c.alignment = Alignment(vertical="center", wrap_text=True)
    ws.freeze_panes = freeze
    ws.row_dimensions[1].height = 30
    return ws

# ---------- README ----------
ws = wb.active; ws.title = "README"
ws.column_dimensions["A"].width = 26; ws.column_dimensions["B"].width = 95
lines = [
 ("분자생물학 과제 — 데이터 수집 양식", ""),
 ("", ""),
 ("주제", "감수분열 재조합효소 DMC1을 회피하는 RAD51 선택적 PPI 조절자 설계"),
 ("작성일", "2026-12-20"),
 ("", ""),
 ("■ 색 범례", ""),
 ("노란색 칸", "직접 채워야 하는 칸 (도구를 돌린 뒤 결과 입력)"),
 ("연두색 칸", "이미 수집 완료 — 그대로 사용"),
 ("회색 이탤릭 행", "입력 형식을 보여주는 예시 행 → 실제 입력 전에 삭제"),
 ("", ""),
 ("■ 작업 순서", ""),
 ("1", "01_ligands 확인 (완료) → Boltz-2에 SMILES 입력"),
 ("2", "02_affinity 에 Boltz-2 결과 입력 (리간드 9종 × 표적 2종 = 18행)"),
 ("3", "03_iptm_2x2 에 AlphaFold3 교차 예측 ipTM 입력 (4조합 × 5시드)"),
 ("4", "04_designs 에 RFD3/ProteinMPNN 설계 바인더 결과 입력"),
 ("5", "05_plddt 에 AlphaFold3 JSON의 잔기별 pLDDT 붙여넣기"),
 ("6", "각 시트를 CSV(UTF-8)로 저장 → data/ 폴더 → 파이썬 스크립트 실행"),
 ("", ""),
 ("■ 단위 주의 (감점 방지)", ""),
 ("affinity_pred_value", "Boltz-2 연속 출력 = log10(IC50), IC50 단위는 μM. 값이 낮을수록 강한 결합. kcal/mol 아님"),
 ("binder_probability", "0~1, binder 대 decoy 분류 확률. 친화도 크기와 다른 지표"),
 ("ipTM", "서로 다른 분자 간 계면 예측 신뢰도. 0.8 이상 고신뢰"),
 ("pLDDT", "0~100, 잔기별 국소 구조 정확도. 90 이상 매우 높음, 50 미만 비정형"),
 ("", ""),
 ("■ 모든 그림 캡션에 (in silico prediction) 명시할 것", ""),
]
for r,(a,b) in enumerate(lines, 1):
    ca = ws.cell(r,1,a); cb = ws.cell(r,2,b)
    ca.font = B if (a.startswith("■") or r==1 or a in ("주제","작성일")) else N
    cb.font = N; cb.alignment = Alignment(wrap_text=True, vertical="center")
ws["A1"].font = Font(name=F, bold=True, size=14)

# ---------- 00_targets ----------
ws = sheet("00_targets",
    ["항목","RAD51","DMC1","출처 / 메모"],
    [30,46,46,40],
    [
     ["UniProt accession","Q06609","Q14565","Swiss-Prot (검증된 큐레이션)"],
     ["Entry name","RAD51_HUMAN","DMC1_HUMAN",""],
     ["단백질명","DNA repair protein RAD51 homolog 1","Meiotic recombination protein DMC1 homolog",""],
     ["유전자명","RAD51","DMC1",""],
     ["생물종","Homo sapiens (OX=9606)","Homo sapiens (OX=9606)",""],
     ["서열 길이 (aa)",339,340,"FASTA 직접 계산"],
     ["Sequence version","SV=1","SV=2",""],
     ["발현","체세포 전반 (유사분열)","감수분열 특이적","교과서 Ch13"],
     ["", "", "", ""],
     ["[사전 정렬 결과] 방법","local pairwise, BLOSUM62, gap -11/-1","(Biopython PairwiseAligner)","NCBI blastp 전 예비 계산"],
     ["Alignment length",326,"","" ],
     ["Identities","176 / 326 (54.0%)","","문헌의 '약 50% identity'와 일치"],
     ["Positives","227 / 326 (69.6%)","",""],
     ["Query cover (RAD51 기준)","95.6%","",""],
     ["", "", "", ""],
     ["[PhePP 결합 루프]","RAD51 178-181","DMC1 177-180","← 선택성의 핵심 근거"],
     ["서열","YGLS","FNVD","FASTA에서 직접 확인함"],
     ["주변 구간 170-190","RLLAVAERYGLSGSDVLDNVA","LRDIADRFNVDHDAVLDNVLY",""],
     ["", "", "", ""],
     ["[NCBI blastp 실제 실행 결과]","","","↓ 직접 돌린 뒤 입력"],
     ["E-value","","","blastp: Query=RAD51, Subject=DMC1"],
     ["Query Cover (%)","","",""],
     ["Percent Identity (%)","","",""],
     ["Bit score","","",""],
     ["실행일자","","",""],
    ])
for r in range(2, 19):
    for c in range(2, 4): ws.cell(r, c).fill = DONE
for r in range(21, 26):
    for c in range(2, 4): ws.cell(r, c).fill = FILL
for r in [10, 16, 20]:
    for c in range(1, 5): ws.cell(r, c).font = B

# ---------- 01_ligands ----------
lig = [
 ["L01","CAM833",155387716,529.0,2.8,"A_PPI_FxxA","C[C@@H](C1=C(C=C(C=C1)OC)Cl)NC(=O)[C@@H]2C[C@H](CN2C(=O)CNC(=O)C3=NC4=C(C=C3)C=C(C=C4)F)O","BRC FxxA 포켓 오르토스테릭 PPI 저해제 (Scott 2021, Kd 366 nM)"],
 ["L02","IBR2",4664423,400.5,4.5,"A_PPI_FxxA","C1=CC=C(C=C1)CS(=O)(=O)N2C=CC3=CC=CC=C3C2C4=CNC5=CC=CC=C54","RAD51 다량체화 방해 보고"],
 ["L03","B02",5738263,339.4,3.4,"B_filament","C1=CC=C(C=C1)CN2C(=NC3=CC=CC=C3C2=O)/C=C/C4=CN=CC=C4","RAD51-ssDNA 결합 및 가닥교환 저해"],
 ["L04","RI-1",1074953,361.6,3.1,"B_filament","C1COCCN1C2=C(C(=O)N(C2=O)C3=CC(=C(C=C3)Cl)Cl)Cl","RAD51 Cys319 공유결합형 저해제"],
 ["L05","Chicago Sky Blue 6B",17461,904.9,3.6,"B_filament","COC1=C(C=CC(=C1)C2=CC(=C(C=C2)N=NC3=C(C4=C(C=C3)C(=CC(=C4N)S(=O)(=O)O)S(=O)(=O)O)O)OC)N=NC5=C(C6=C(C=C5)C(=CC(=C6N)S(=O)(=O)O)S(=O)(=O)O)O","HTS 유래 RAD51 저해제 (free acid form)"],
 ["L06","DIDS",40600,454.5,4.5,"B_filament","C1=CC(=C(C=C1N=C=S)S(=O)(=O)O)C=CC2=C(C=C(C=C2)N=C=S)S(=O)(=O)O","스틸벤 이설폰산계 RAD51 저해제"],
 ["L07","Halenaquinone",370346,332.3,2.5,"B_filament","C[C@@]12CCC(=O)C3=COC(=C31)C(=O)C4=C2C=C5C(=O)C=CC(=O)C5=C4","해면 유래 천연물 RAD51 저해제"],
 ["L08","RS-1",1039737,524.2,4.6,"C_control","C1=CC=C(C=C1)CNS(=O)(=O)C2=C(C=CC(=C2)C(=O)NC3=CC=C(C=C3)Br)Br","RAD51 활성화제(stimulator) — 역방향 대조군"],
 ["L09","6-Hydroxydopa",107794,213.19,-2.5,"C_control","C1=C(C(=CC(=C1O)O)O)CC(C(=O)O)N","RAD52 알로스테릭 저해제 — off-target 대조군"],
]
ws = sheet("01_ligands",
    ["ligand_id","ligand_name","CID","MW","XLogP","group","SMILES","기전 메모 (PubMed 재확인 권장)"],
    [10,22,13,10,10,15,62,46], lig, DONE)
ws.cell(11,1,"※ group: A=PPI 계면 표적 / B=필라멘트·ssDNA 표적 / C=대조군").font = NI

# ---------- 02_affinity ----------
ws = sheet("02_affinity",
    ["ligand_id","ligand_name","group","target","affinity_pred_value (log10 IC50[μM])","binder_probability","pIC50 (=6-affinity)","run_date","platform","비고"],
    [10,22,13,10,20,16,16,12,16,24])
ws.cell(2,1,"L01"); ws.cell(2,2,"CAM833"); ws.cell(2,3,"A_PPI_FxxA"); ws.cell(2,4,"RAD51")
ws.cell(2,5,-0.42); ws.cell(2,6,0.91); ws.cell(2,8,"2026-12-24"); ws.cell(2,9,"Tamarind Bio")
ws.cell(2,10,"◀ 예시 행 — 입력 전 삭제")
for c in range(1,11):
    ws.cell(2,c).font = NI; ws.cell(2,c).border = BD
r = 3
for L in lig:
    for tgt in ("RAD51","DMC1"):
        ws.cell(r,1,L[0]).font=N; ws.cell(r,2,L[1]).font=N; ws.cell(r,3,L[5]).font=N; ws.cell(r,4,tgt).font=N
        for c in (1,2,3,4): ws.cell(r,c).fill = DONE; ws.cell(r,c).border = BD
        for c in (5,6,8,9,10): ws.cell(r,c).fill = FILL; ws.cell(r,c).font=N; ws.cell(r,c).border = BD
        ws.cell(r,7,f'=IF(ISBLANK(E{r}),"",6-E{r})').font=N; ws.cell(r,7).border=BD
        ws.cell(r,7).number_format = "0.00"
        r += 1

# ---------- 03_iptm_2x2 ----------
ws = sheet("03_iptm_2x2",
    ["combo_id","peptide (BRCA2)","receptor","예상 cognate 여부","seed","ipTM","pTM","평균 pLDDT (펩타이드)","run_date","비고"],
    [11,22,12,16,8,10,10,18,12,24])
ws.cell(2,1,"C1"); ws.cell(2,2,"Ex27 PhePP"); ws.cell(2,3,"RAD51"); ws.cell(2,4,"cognate")
ws.cell(2,5,1); ws.cell(2,6,0.84); ws.cell(2,7,0.79); ws.cell(2,8,88.2); ws.cell(2,9,"2026-12-23")
ws.cell(2,10,"◀ 예시 행 — 입력 전 삭제")
for c in range(1,11): ws.cell(2,c).font = NI; ws.cell(2,c).border = BD
combos = [("C1","Ex27 PhePP","RAD51","cognate"),("C2","Ex27 PhePP","DMC1","non-cognate"),
          ("C3","Ex14 PhePP","DMC1","cognate"),("C4","Ex14 PhePP","RAD51","non-cognate")]
r = 3
for cid, pep, rec, cog in combos:
    for seed in range(1,6):
        vals = [cid,pep,rec,cog,seed]
        for i,v in enumerate(vals,1):
            ws.cell(r,i,v).font=N; ws.cell(r,i).fill=DONE; ws.cell(r,i).border=BD
        for c in (6,7,8,9,10):
            ws.cell(r,c).fill=FILL; ws.cell(r,c).font=N; ws.cell(r,c).border=BD
        r += 1

# ---------- 04_designs ----------
ws = sheet("04_designs",
    ["design_id","설계 도구","표적 포켓","길이(aa)","서열(ProteinMPNN)","ipTM_RAD51","ipTM_DMC1","ΔipTM (RAD51-DMC1)","평균 pLDDT","clash 교정 전/후","채택 여부"],
    [12,18,16,10,52,13,13,18,12,16,11])
ws.cell(2,1,"D001"); ws.cell(2,2,"RFdiffusion/RFD3"); ws.cell(2,3,"PhePP (YGLS loop)")
ws.cell(2,4,62); ws.cell(2,5,"MKQLE...(예시)"); ws.cell(2,6,0.78); ws.cell(2,7,0.41)
ws.cell(2,9,86.4); ws.cell(2,10,"HanjariFold 적용"); ws.cell(2,11,"Y")
ws.cell(2,8,'=IF(OR(ISBLANK(F2),ISBLANK(G2)),"",F2-G2)')
for c in range(1,12): ws.cell(2,c).font = NI; ws.cell(2,c).border = BD
ws.cell(2,8).number_format = "0.000"
for r in range(3, 33):
    ws.cell(r,1,f"D{r-2:03d}").font=N; ws.cell(r,1).fill=DONE; ws.cell(r,1).border=BD
    for c in list(range(2,8))+[9,10,11]:
        ws.cell(r,c).fill=FILL; ws.cell(r,c).font=N; ws.cell(r,c).border=BD
    ws.cell(r,8,f'=IF(OR(ISBLANK(F{r}),ISBLANK(G{r})),"",F{r}-G{r})').font=N
    ws.cell(r,8).border=BD; ws.cell(r,8).number_format="0.000"

# ---------- 05_plddt ----------
ws = sheet("05_plddt",
    ["model_id","chain","residue_index","residue","pLDDT","interface_flag (Y/N)","비고"],
    [16,10,15,10,10,20,30])
ws.cell(2,1,"Ex27_RAD51_seed1"); ws.cell(2,2,"A"); ws.cell(2,3,178); ws.cell(2,4,"Y")
ws.cell(2,5,92.1); ws.cell(2,6,"Y"); ws.cell(2,7,"◀ 예시 행 — AF3 JSON에서 붙여넣기")
for c in range(1,8): ws.cell(2,c).font = NI; ws.cell(2,c).border = BD

# ---------- 06_pdb ----------
pdb = [
 ["1N0W","RAD51 + BRCA2 BRC repeat 복합체","X-ray","1.70","Homo sapiens","FxxA 계면의 기준 구조","RCSB 확인 완료"],
 ["6TW9","HumRadA22F + CAM833 (ligand O08)","X-ray","1.52","인간화 RadA 대리 단백질","⚠ 인간 RAD51 아님 — 보고서에 명시 필요","RCSB 확인 완료"],
 ["6TV3","Scott 2021 관련 구조 (fragment)","X-ray","","","해상도 직접 확인 필요","논문 기재"],
 ["6TWR","Scott 2021 관련 구조","X-ray","","","해상도 직접 확인 필요","논문 기재"],
 ["6TW4","Scott 2021 관련 구조","X-ray","","","해상도 직접 확인 필요","논문 기재"],
 ["6XTW","Scott 2021 관련 구조","X-ray","","","해상도 직접 확인 필요","논문 기재"],
 ["8R2G","BRCA2 Ex14-Tr 펩타이드 + DMC1 8량체 고리","X-ray","3.45","Homo sapiens","PhePP 선택성의 핵심 구조","Nat Commun 2024"],
 ["6R3P","DMC1 ΔN (aa 83-340) 단독 구조","X-ray","2.05","Homo sapiens","DMC1 기준 구조","Nat Commun 2024"],
]
sheet("06_pdb", ["PDB ID","내용","방법","해상도 (Å)","생물종","메모","출처"],
      [12,46,10,13,26,40,18], pdb, DONE)

# ---------- 07_references ----------
refs = [
 [1,"Scott DE et al.","A small-molecule inhibitor of the BRCA2-RAD51 interaction modulates RAD51 assembly and potentiates DNA damage-induced cell death","Cell Chemical Biology",2021,"28:835-847","10.1016/j.chembiol.2021.02.006","33662256","CAM833, FxxA 포켓"],
 [2,"Dunce JM, Davies OR et al.","BRCA2 stabilises RAD51 and DMC1 nucleoprotein filaments through a conserved interaction mode","Nature Communications",2024,"15","10.1038/s41467-024-52699-3","","PhePP 선택성 구조 (8R2G)"],
 [3,"(NAR 2024)","DMC1 and RAD51 bind FxxA and FxPP motifs of BRCA2 via two separate interfaces","Nucleic Acids Research",2024,"52:7337","","","두 계면 분리 증명"],
 [4,"Thorslund T et al.","Interactions between human BRCA2 protein and the meiosis-specific recombinase DMC1","EMBO Journal",2007,"","10.1038/sj.emboj.7601739","","F2406/P2408/P2409"],
 [5,"(EMBO Rep 2023)","An AlphaFold2 map of the 53BP1 pathway identifies a direct SHLD3-RIF1 interaction critical for shieldin activity","EMBO Reports",2023,"24:e56834","10.15252/embr.202356834","","AI 구조예측으로 PPI 계면 탐색 — 방법론 근거"],
]
sheet("07_references", ["No","저자","제목","저널","연도","권:쪽","DOI","PMID","인용 용도"],
      [6,26,70,24,8,14,34,12,34], refs, DONE)

for s in wb.worksheets:
    s.sheet_view.showGridLines = False

wb.save("데이터_수집_양식_RAD51_DMC1.xlsx")
print("saved")

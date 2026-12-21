# Mdm2--p53-ai-
# MDM2-p53 De Novo Mini-Binder Design Pipeline

본 저장소는 종양억제 단백질 **p53**과 **MDM2** 간의 단백질-단백질 상호작용(PPI)을 차단하기 위해 **RFdiffusion3**, **ProteinMPNN**, **AlphaFold3**, **PyMOL**을 연계하여 수행한 *in silico* 미니바인더(76 aa) 설계 및 검증 기록입니다.

---

## 1. Pipeline Overview

1. **Baseline Structure & Validation:** AlphaFold3 Server (`MDM2-p53`) → PyMOL (`1YCR` 중첩 및 계면 분석)
2. **Backbone Generation:** Tamarind Bio **RFdiffusion3** (Hotspot: `54, 62, 72, 93, 99` on `1YCR` Chain A)
3. **Sequence Design:** Tamarind Bio **ProteinMPNN** (`Chain B` 고정, `Chain A` 76 aa 설계)
4. **Complex Re-validation:** AlphaFold3 Server (1·2·3차 반복 검증)
5. **Candidate Selection:** `metrics.csv` 지표(`nll_loss`, `overall_confidence`) 기반 선별

---

## 2. Target & Designed Sequences (FASTA)

```fasta
>MDM2_Target_UniProt_Q00987_26-109 (84 aa, Baseline Reference)
TLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVV

>MDM2_Target_ChainB_seqB (85 aa, from ProteinMPNN jitup metrics.csv)
ETLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVV

>Round1_lzte3_1_ChainA (76 aa, single sequence)
AIAALDALLSTLMQHEDNCSLAAIDAISNQLAKIKIFSNFLNLIAASVPMTAQAATNVANDLAQFTGLTPTQVANL

>Round2_jitup_1_idx1_ChainA (76 aa, nll_loss: 0.9137, overall_confidence: 0.4010)
KTAEDVLKKGQEAYAEKKYEEAIEYVKKAIELDPNNYLAYFQLAKAYLKLGKKEEAEKYLEKAAELFKEIMESLLP

>Round3_jitup_idx0_ChainA (76 aa, nll_loss: 0.8979597751894316, overall_confidence: 0.4074)
MTAEDYLDKGNEAYAAKKYEEAIEYYKKAIALDPNNYLAYFNLARAYRKLGKDEEADKYLEKAAELFKEIAEALFP
```

---

## 3. PyMOL Validation & Interface Analysis Script (`analyze_interface.pml`)

PyMOL에서 실제 X-선 결정구조(`1YCR`)와 AlphaFold3 예측 구조를 중첩하고, 결합 계면 잔기(4.5 Å 이내) 및 수소결합 후보(2.0–3.4 Å)를 시각화하는 스크립트입니다.

```pml
# 1. 구조 불러오기 (실제 파일명에 맞게 수정)
fetch 1YCR, async=0
load af3_mdm2_p53.cif, af3_model

# 2. 구조 중첩 (RMSD 측정)
align af3_model, 1YCR

# 3. 기본 시각화 설정
hide everything
show cartoon, 1YCR or af3_model
color orange, 1YCR and chain A
color green, 1YCR and chain B
color slate, af3_model

# 4. 4.5 Å 이내 결합 계면 잔기 추출 (Interface)
select iface_A, (1YCR and chain A) within 4.5 of (1YCR and chain B)
select iface_B, (1YCR and chain B) within 4.5 of (1YCR and chain A)
show sticks, iface_A or iface_B

# 5. 극성 접촉 / 수소결합 후보 거리 표시 (2.0-3.4 Å)
distance h_bonds, iface_A, iface_B, 3.4, mode=2
set dash_color, yellow, h_bonds
set dash_width, 2.5, h_bonds

# 6. 화면 정리 및 줌
zoom iface_A or iface_B, 5
```

---

## 4. Design & Validation Summary

| Round | Backbone / Sequence | Design Condition | nll_loss | overall_confidence | AF3 Displayed Score (ipTM / pTM) | Status |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **Baseline** | `1YCR` / WT p53 | AlphaFold3 Baseline | — | — | `0.85` / `0.89` | Verified (`RMSD = 0.438 Å`) |
| **Round 1** | `oi7kk_1` / `lzte3_1` | Single backbone, 1 seq (76 aa) | — | — | `0.12` / `0.50` | Candidate mapping unverified* |
| **Round 2** | `oi7kk_0` / `jitup_1` (`idx: 1`) | Chain B fixed, Chain A (76 aa) designed, 6 seqs | `0.9137` | `0.4010` | `0.38` / `0.62` | Candidate mapping unverified* |
| **Round 3** | `oi7kk_0` / `jitup` (`idx: 0`) | Same as R2, selected top rank from `metrics.csv` | `0.8979` | `0.4074` | `0.55` / `0.70` | Candidate mapping unverified* |

> *Note: 확보한 AF3 화면 제목(`PDB 8AW3`) 및 PAE 축 길이(`168` vs. 기준 `160`/`161` aa) 차이에 대한 원본 입력/출력 파일 대조 전까지 위 AF3 표시값은 참고 자료(Candidate correspondence unverified)로 분류함.

---
# MDM2-p53 De Novo Mini-Binder Design Pipeline

본 저장소는 종양억제 단백질 **p53**과 **MDM2** 간의 단백질-단백질 상호작용(PPI)을 차단하기 위해 **RFdiffusion3**, **ProteinMPNN**, **AlphaFold3**, **PyMOL**을 연계하여 수행한 *in silico* 미니바인더(76 aa) 설계 및 검증 기록입니다.

---

## 1. Pipeline Overview

1. **Baseline Structure & Validation:** AlphaFold3 Server (`MDM2-p53`) → PyMOL (`1YCR` 중첩 및 계면 분석)
2. **Backbone Generation:** Tamarind Bio **RFdiffusion3** (Hotspot: `54, 62, 72, 93, 99` on `1YCR` Chain A)
3. **Sequence Design:** Tamarind Bio **ProteinMPNN** (`Chain B` 고정, `Chain A` 76 aa 설계)
4. **Complex Re-validation:** AlphaFold3 Server (1·2·3차 반복 검증)
5. **Candidate Selection:** `metrics.csv` 지표(`nll_loss`, `overall_confidence`) 기반 선별

---

## 2. Target & Designed Sequences (FASTA)

```fasta
>MDM2_Target_UniProt_Q00987_26-109 (84 aa, Baseline Reference)
TLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVV

>MDM2_Target_ChainB_seqB (85 aa, from ProteinMPNN jitup metrics.csv)
ETLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVV

>Round1_lzte3_1_ChainA (76 aa, single sequence)
AIAALDALLSTLMQHEDNCSLAAIDAISNQLAKIKIFSNFLNLIAASVPMTAQAATNVANDLAQFTGLTPTQVANL

>Round2_jitup_1_idx1_ChainA (76 aa, nll_loss: 0.9137, overall_confidence: 0.4010)
KTAEDVLKKGQEAYAEKKYEEAIEYVKKAIELDPNNYLAYFQLAKAYLKLGKKEEAEKYLEKAAELFKEIMESLLP

>Round3_jitup_idx0_ChainA (76 aa, nll_loss: 0.8979597751894316, overall_confidence: 0.4074)
MTAEDYLDKGNEAYAAKKYEEAIEYYKKAIALDPNNYLAYFNLARAYRKLGKDEEADKYLEKAAELFKEIAEALFP
```

---

## 3. PyMOL Validation & Interface Analysis Script (`analyze_interface.pml`)

PyMOL에서 실제 X-선 결정구조(`1YCR`)와 AlphaFold3 예측 구조를 중첩하고, 결합 계면 잔기(4.5 Å 이내) 및 수소결합 후보(2.0–3.4 Å)를 시각화하는 스크립트입니다.

```pml
# 1. 구조 불러오기 (실제 파일명에 맞게 수정)
fetch 1YCR, async=0
load af3_mdm2_p53.cif, af3_model

# 2. 구조 중첩 (RMSD 측정)
align af3_model, 1YCR

# 3. 기본 시각화 설정
hide everything
show cartoon, 1YCR or af3_model
color orange, 1YCR and chain A
color green, 1YCR and chain B
color slate, af3_model

# 4. 4.5 Å 이내 결합 계면 잔기 추출 (Interface)
select iface_A, (1YCR and chain A) within 4.5 of (1YCR and chain B)
select iface_B, (1YCR and chain B) within 4.5 of (1YCR and chain A)
show sticks, iface_A or iface_B

# 5. 극성 접촉 / 수소결합 후보 거리 표시 (2.0-3.4 Å)
distance h_bonds, iface_A, iface_B, 3.4, mode=2
set dash_color, yellow, h_bonds
set dash_width, 2.5, h_bonds

# 6. 화면 정리 및 줌
zoom iface_A or iface_B, 5
```

---

## 4. Design & Validation Summary

| Round | Backbone / Sequence | Design Condition | nll_loss | overall_confidence | AF3 Displayed Score (ipTM / pTM) | Status |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **Baseline** | `1YCR` / WT p53 | AlphaFold3 Baseline | — | — | `0.85` / `0.89` | Verified (`RMSD = 0.438 Å`) |
| **Round 1** | `oi7kk_1` / `lzte3_1` | Single backbone, 1 seq (76 aa) | — | — | `0.12` / `0.50` | Candidate mapping unverified* |
| **Round 2** | `oi7kk_0` / `jitup_1` (`idx: 1`) | Chain B fixed, Chain A (76 aa) designed, 6 seqs | `0.9137` | `0.4010` | `0.38` / `0.62` | Candidate mapping unverified* |
| **Round 3** | `oi7kk_0` / `jitup` (`idx: 0`) | Same as R2, selected top rank from `metrics.csv` | `0.8979` | `0.4074` | `0.55` / `0.70` | Candidate mapping unverified* |

> *Note: 확보한 AF3 화면 제목(`PDB 8AW3`) 및 PAE 축 길이(`168` vs. 기준 `160`/`161` aa) 차이에 대한 원본 입력/출력 파일 대조 전까지 위 AF3 표시값은 참고 자료(Candidate correspondence unverified)로 분류함.

---

## 5. References

1. Koo N *et al.* *Int. J. Mol. Sci.* 2022;23(9):5005. PMID: 35563397.
2. Wang W *et al.* *Pharmacol. Rev.* 2024;76(3):414–453. PMID: 38697854.
3. Adams CM *et al.* *Cancer Discov.* 2023;13:1210–1229. PMID: 36734633.

## 5. References

1. Koo N *et al.* *Int. J. Mol. Sci.* 2022;23(9):5005. PMID: 35563397.
2. Wang W *et al.* *Pharmacol. Rev.* 2024;76(3):414–453. PMID: 38697854.
3. Adams CM *et al.* *Cancer Discov.* 2023;13:1210–1229. PMID: 36734633.

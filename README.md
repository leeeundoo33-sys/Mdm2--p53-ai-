# MDM2-p53 De Novo Mini-Binder Design Pipeline

본 저장소는 종양억제 단백질 **p53**과 **MDM2** 간의 단백질-단백질 상호작용(PPI)을 차단하기 위해 **RFdiffusion3**, **ProteinMPNN**, **AlphaFold3**, **PyMOL**을 연계하여 수행한 *in silico* 미니바인더(76 aa) 설계 및 검증 기록입니다.

## Repository Structure
- `README.md`: 파이프라인 요약, 서열(FASTA), 결과 비교표 및 참고문헌
- `analyze_interface.pml`: PyMOL 구조 중첩(`1YCR`) 및 4.5 Å 계면·수소결합 시각화 스크립트
- `process_mdm2_candidates.py`: `metrics.csv` + AF3 결과 정합성 점검, Stage 1 Go/No-Go 필터링 및 플롯 생성

## 1. Pipeline Overview
1. **Baseline Validation:** AlphaFold3 Server (`MDM2-p53`) → PyMOL (`1YCR` 중첩 및 계면 분석)
2. **Backbone Generation:** Tamarind Bio **RFdiffusion3** (Hotspot: `54, 62, 72, 93, 99` on `1YCR` Chain A)
3. **Sequence Design:** Tamarind Bio **ProteinMPNN** (`Chain B` 고정, `Chain A` 76 aa 설계)
4. **Complex Re-validation:** AlphaFold3 Server (1·2·3차 반복 검증)
5. **Data Processing & Screening:** Python (`process_mdm2_candidates.py`)로 길이 정합성 체크 및 Stage 1 기준 선별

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

# PyMOL 계면 분석 실행
pymol analyze_interface.pml

# Python Stage 1 데이터 처리 및 필터링 실행
pip install pandas numpy matplotlib
python process_mdm2_candidates.py

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# =============================================================================
# 1. 설정 (연구제안서 Stage 1 잠정 Go/No-Go 선별 기준)
# =============================================================================
TARGET_LEN_UNIPROT = 84   # UniProt Q00987 (26-109 aa)
TARGET_LEN_DESIGN = 85    # ProteinMPNN jitup metrics.csv 기준
BINDER_LEN = 76           # 설계 미니바인더 길이

CRITERIA = {
    "ipTM_min": 0.75,              # 잠정 ipTM 기준
    "binder_pLDDT_min": 85.0,      # 바인더 전체 평균 pLDDT
    "interface_PAE_max": 8.0,      # 교차 체인 계면 쌍 평균 PAE (Å)
    "max_candidates": 20,          # Stage 2(SPR/BLI) 이월 최대 후보 수
}

METRICS_CSV = "metrics.csv"
AF3_SUMMARY_CSV = "af3_results.csv"  # 컬럼: sequence_index, ipTM, pTM, binder_pLDDT, interface_PAE, af3_total_len
OUT_DIR = Path("outputs_mdm2")
OUT_DIR.mkdir(exist_ok=True)


# =============================================================================
# 2. 데이터 로드 (실제 파일이 없으면 현재 제안서 예시 데이터로 자동 실행)
# =============================================================================
def load_data():
    if Path(METRICS_CSV).exists():
        df_mpnn = pd.read_csv(METRICS_CSV)
        print(f"[INFO] Loaded {METRICS_CSV} ({len(df_mpnn)} rows)")
    else:
        print(f"[INFO] {METRICS_CSV} 없음 -> 제안서 2·3차 실제 데이터로 예시 실행합니다.")
        df_mpnn = pd.DataFrame([
            {
                "sequence_index": 0,
                "nll_loss": 0.8979597751894316,
                "overall_confidence": 0.4074,
                "sequence_recovery": 0.50,
                "sequence_A": "MTAEDYLDKGNEAYAAKKYEEAIEYYKKAIALDPNNYLAYFNLARAYRKLGKDEEADKYLEKAAELFKEIAEALFP",
                "sequence_B": "ETLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVV",
            },
            {
                "sequence_index": 1,
                "nll_loss": 0.9137938516700000,
                "overall_confidence": 0.4010,
                "sequence_recovery": 0.48,
                "sequence_A": "KTAEDVLKKGQEAYAEKKYEEAIEYVKKAIELDPNNYLAYFQLAKAYLKLGKKEEAEKYLEKAAELFKEIMESLLP",
                "sequence_B": "ETLVRPKPLLLKLLKSVGAQKDTYTMKEVLFYLGQYIMTKRLYDEKQQHIVYCSNDLLGDLFGVPSFSVKEHRKIYTMIYRNLVV",
            },
        ])

    if Path(AF3_SUMMARY_CSV).exists():
        df_af3 = pd.read_csv(AF3_SUMMARY_CSV)
        print(f"[INFO] Loaded {AF3_SUMMARY_CSV} ({len(df_af3)} rows)")
    else:
        # 주의: 제안서 기준 '후보 대응 미확인' 참고용 표시값
        df_af3 = pd.DataFrame([
            {"sequence_index": 0, "ipTM": 0.55, "pTM": 0.70, "binder_pLDDT": 88.2, "interface_PAE": 9.8, "af3_total_len": 161},
            {"sequence_index": 1, "ipTM": 0.38, "pTM": 0.62, "binder_pLDDT": 81.5, "interface_PAE": 13.4, "af3_total_len": 161},
        ])
    return df_mpnn, df_af3


# =============================================================================
# 3. 데이터 위생(Data Hygiene) 점검: 잔기 길이 & 서열 정합성 체크
# =============================================================================
def check_data_hygiene(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["len_A_binder"] = df["sequence_A"].astype(str).str.strip().str.len()
    df["len_B_target"] = df["sequence_B"].astype(str).str.strip().str.len()
    df["expected_total_len"] = df["len_A_binder"] + df["len_B_target"]

    df["len_check"] = np.where(
        (df["len_A_binder"] == BINDER_LEN) &
        (df["len_B_target"].isin([TARGET_LEN_UNIPROT, TARGET_LEN_DESIGN])),
        "PASS",
        "CHECK_LEN"
    )

    if "af3_total_len" in df.columns:
        df["af3_match"] = np.where(
            df["expected_total_len"] == df["af3_total_len"],
            "MATCH",
            "MISMATCH_UNVERIFIED"
        )
    else:
        df["af3_match"] = "NO_AF3_LEN_DATA"

    return df


# =============================================================================
# 4. Stage 1 Go/No-Go 필터링 및 후보 랭킹
# =============================================================================
def evaluate_candidates(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    pass_iptm = df["ipTM"] >= CRITERIA["ipTM_min"]
    pass_plddt = df["binder_pLDDT"] >= CRITERIA["binder_pLDDT_min"]
    pass_pae = df["interface_PAE"] < CRITERIA["interface_PAE_max"]

    df["stage1_status"] = np.where(
        pass_iptm & pass_plddt & pass_pae & (df["af3_match"] == "MATCH"),
        "GO (Pass)",
        "NO-GO (Hold/Redesign)"
    )

    df = df.sort_values(
        by=["stage1_status", "ipTM", "nll_loss"],
        ascending=[True, False, True]
    ).reset_index(drop=True)
    df["rank"] = df.index + 1
    return df


# =============================================================================
# 5. 실행 및 결과 저장 (CSV + 요약 그래프)
# =============================================================================
def main():
    df_mpnn, df_af3 = load_data()
    merged = pd.merge(df_mpnn, df_af3, on="sequence_index", how="left")
    checked = check_data_hygiene(merged)
    final_df = evaluate_candidates(checked)

    all_out = OUT_DIR / "mdm2_all_candidates_evaluated.csv"
    final_df.to_csv(all_out, index=False, encoding="utf-8-sig")

    passed = final_df[final_df["stage1_status"] == "GO (Pass)"].head(CRITERIA["max_candidates"])
    pass_out = OUT_DIR / "mdm2_stage2_selected_top20.csv"
    passed.to_csv(pass_out, index=False, encoding="utf-8-sig")

    print("\n=== MDM2 Mini-Binder Stage 1 Evaluation Summary ===")
    cols = ["rank", "sequence_index", "len_A_binder", "len_B_target", "af3_match",
            "nll_loss", "overall_confidence", "ipTM", "pTM", "binder_pLDDT", "interface_PAE", "stage1_status"]
    print(final_df[[c for c in cols if c in final_df.columns]].to_string(index=False))

    print(f"\n[RESULT] 총 후보: {len(final_df)}개 | 기준 충족(GO): {len(passed)}개")
    if len(passed) == 0:
        print("[ACTION] 기준 충족 후보가 0개입니다. 제안서 원칙에 따라 Stage 2 실험을 보류하고 재설계를 권장합니다.")
    elif len(passed) < 10:
        print(f"[ACTION] 기준 충족 후보가 10개 미만({len(passed)}개)이므로 충족 후보만 Stage 2로 이월합니다.")
    else:
        print(f"[ACTION] 상위 {len(passed)}개 후보를 Stage 2(SPR/BLI, FP/TR-FRET) 검증으로 이월합니다.")

    plt.figure(figsize=(6.5, 4.5))
    colors = ["#2b8a3e" if s == "GO (Pass)" else "#c92a2a" for s in final_df["stage1_status"]]
    plt.scatter(final_df["nll_loss"], final_df["ipTM"], c=colors, s=80, alpha=0.85, edgecolors="k")
    plt.axhline(CRITERIA["ipTM_min"], color="#1c7ed6", linestyle="--", linewidth=1.2, label=f"ipTM ≥ {CRITERIA['ipTM_min']}")
    for _, row in final_df.iterrows():
        plt.annotate(f"idx {int(row['sequence_index'])}", (row["nll_loss"], row["ipTM"]),
                     textcoords="offset points", xytext=(6, 4), fontsize=8)
    plt.xlabel("ProteinMPNN nll_loss (lower is better)")
    plt.ylabel("AlphaFold3 ipTM (higher is better)")
    plt.title("MDM2 Mini-Binder: nll_loss vs ipTM (Stage 1 Screening)")
    plt.legend()
    plt.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "stage1_screening_plot.png", dpi=150)
    print(f"\n[SAVED] {all_out}\n[SAVED] {pass_out}\n[SAVED] {OUT_DIR / 'stage1_screening_plot.png'}")


if __name__ == "__main__":
    main()



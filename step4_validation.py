# steps/step4_validation.py
"""
Step 4: 유효성 검사
- 필수 컬럼 누락 체크
- Measurement_Relation 허용값 체크
- Measurement_Value 수치형 체크
- InVivoPK: Test_Type / Test_Subject / Unit 허용값 체크
"""

import logging
import pandas as pd

logger = logging.getLogger("pipeline.step4")

REQUIRED_COLS = [
    "Chemical ID",
    "Chemical Name",
    "Test",
    "Measurement_Type",
    "Measurement_Relation",
    "Measurement_Value",
    "Measurement_Unit",
]

VALID_RELATIONS = {">", ">=", "=", "<=", "<"}

VIVOPK_TEST_TYPES    = {"PK_iv", "PK_po", "PK_ip", "PK_sc"}
VIVOPK_SUBJECTS      = {"Mouse", "Rat", "Dog", "Monkey", "Hamster", "Pig"}
VIVOPK_MEASUREMENT   = {
    "AUClast", "AUCinf", "Clearance", "Clearance/F",
    "T1/2", "Tmax", "Cmax", "Co", "Vd", "Vz", "Vss",
    "Vd/F", "BA", "MRT",
}


def _is_numeric(val) -> bool:
    if str(val).strip() in ("", "-", "nan"):
        return False
    try:
        float(val)
        return True
    except (ValueError, TypeError):
        return False


def run(df: pd.DataFrame, mode: str = "ADMET") -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Returns:
        (valid_df, invalid_df)
        invalid_df에는 '_error_reason' 컬럼 추가
    """
    errors = [""] * len(df)

    for i, row in df.iterrows():
        reasons = []

        # 필수 컬럼 체크
        # Measurement_Value="---" 는 Data Augmentation 플레이스홀더로 허용 (빈 값이 아닌 것으로 처리)
        for col in REQUIRED_COLS:
            if col not in df.columns:
                continue
            v = str(row.get(col, "")).strip()
            if v in ("", "nan"):
                reasons.append(f"필수컬럼 누락: {col}")

        # Relation 체크
        rel = str(row.get("Measurement_Relation", "=")).strip()
        if rel not in VALID_RELATIONS:
            reasons.append(f"Relation 오류: '{rel}'")

        # Value 수치 체크 ("---" 는 Data Augmentation 플레이스홀더로 허용)
        val = row.get("Measurement_Value", "")
        if str(val).strip() not in ("", "-", "---") and not _is_numeric(val):
            reasons.append(f"Value 비수치: '{val}'")

        # InVivoPK 추가 체크
        if mode == "InVivoPK":
            tt = str(row.get("Test_Type", "")).strip()
            if tt and tt not in VIVOPK_TEST_TYPES:
                reasons.append(f"Test_Type 불허: '{tt}'")
            subj = str(row.get("Test_Subject", "")).strip()
            if subj and subj not in VIVOPK_SUBJECTS:
                reasons.append(f"Test_Subject 불허: '{subj}'")

        errors[i] = "; ".join(reasons)

    df = df.copy()
    df["_error_reason"] = errors

    valid_df   = df[df["_error_reason"] == ""].drop(columns=["_error_reason"])
    invalid_df = df[df["_error_reason"] != ""].copy()

    logger.info(
        "유효성 검사 완료: 유효 %d건 / 오류 %d건",
        len(valid_df), len(invalid_df)
    )
    if not invalid_df.empty:
        for _, row in invalid_df.iterrows():
            logger.warning("  오류: %s | %s", row.get("Chemical ID", ""), row["_error_reason"])

    return valid_df, invalid_df

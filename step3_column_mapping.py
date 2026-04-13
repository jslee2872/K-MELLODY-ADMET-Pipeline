# steps/step3_column_mapping.py
"""
Step 3: 컬럼 매핑 + 값 포맷 변환
- 원본 컬럼명 → K-MELLODDY STD 컬럼명
- Measurement_Value 소수점 둘째자리 반올림
- Measurement_Relation 기본값 "=" 처리
"""

import logging
import pandas as pd

logger = logging.getLogger("pipeline.step3")

STD_COLUMNS = [
    "Chemical ID",
    "Chemical Name",
    "SMILES_Structure_Parent",
    "SMILES_Salt",
    "Test",
    "Test_Type",
    "Test_Subject",
    "Measurement_Type",
    "Measurement_Relation",
    "Measurement_Value",
    "Measurement_Unit",
]

OPTIONAL_COLUMNS = [
    "Test_Dose",   # InVivoPK 전용
    "Conc", "Temp", "Condition", "Class", "Comment",
    "Route", "Sex", "Formulation",  # InVivoPK 옵션
]

# 빈셀을 "---"으로 채우는 컬럼 목록
# (SMILES, Measurement_Value는 의도적 공란 허용이므로 제외)
FILLNA_DASH_COLS = [
    "Chemical ID",
    "Chemical Name",
    "Test",
    "Test_Type",
    "Test_Subject",
    "Measurement_Type",
    "Measurement_Relation",
    "Measurement_Unit",
]


def _round_value(val) -> str:
    """
    Measurement_Value → K-MELLODDY 소수점 둘째자리 반올림.
    |값| < 0.01 이면 scientific notation 유지 (IC50 M 단위 등).
    """
    if pd.isna(val) or str(val).strip() in ("", "-", "nan"):
        return ""
    try:
        f = float(val)
        if f == 0.0:
            return "0.0"
        if abs(f) < 0.01:
            return f"{f:.2e}"
        return str(round(f, 2))
    except (ValueError, TypeError):
        return str(val).strip()


def run(
    df: pd.DataFrame,
    column_map: dict,
    mode: str = "ADMET",
) -> pd.DataFrame:

    # ── 컬럼명 매핑 ──────────────────────────────────────────
    rename_map = {k: v for k, v in column_map.items() if k in df.columns}
    df = df.rename(columns=rename_map)
    logger.info("컬럼 매핑: %d개 컬럼 변환", len(rename_map))

    # ── 필수 컬럼 없으면 공란 생성 ───────────────────────────
    for col in STD_COLUMNS:
        if col not in df.columns:
            df[col] = ""
            logger.debug("컬럼 신규 생성: %s", col)

    # ── Measurement_Relation 기본값 "=" ──────────────────────
    rel_col = "Measurement_Relation"
    df[rel_col] = df[rel_col].fillna("=").astype(str).str.strip()
    df.loc[df[rel_col] == "", rel_col] = "="

    # ── Measurement_Value 포맷 ────────────────────────────────
    df["Measurement_Value"] = df["Measurement_Value"].apply(_round_value)

    # ── SMILES_Salt 공란 처리 ─────────────────────────────────
    df["SMILES_Salt"] = df["SMILES_Salt"].fillna("").astype(str)

    # ── 빈셀 → "---" 치환 (유효 Data 시트 전체) ──────────────
    for col in FILLNA_DASH_COLS:
        if col in df.columns:
            df[col] = df[col].fillna("---").astype(str)
            df.loc[df[col].str.strip().isin(("", "nan")), col] = "---"

    # ── 최종 컬럼 순서 정리 ───────────────────────────────────
    out_cols = STD_COLUMNS.copy()
    for opt in OPTIONAL_COLUMNS:
        if opt in df.columns:
            out_cols.append(opt)
    # 내부 처리용 컬럼 제외
    extra = [c for c in df.columns if c not in out_cols and not c.startswith("_")]
    df = df[out_cols + extra]

    logger.info("컬럼 매핑 완료: 최종 %d컬럼, %d행", len(df.columns), len(df))
    return df

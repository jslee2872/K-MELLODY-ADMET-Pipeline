# steps/step5_excel_output.py
"""
Step 5: Finalized STD Excel 출력
- Data 시트: 유효 데이터
- _ERROR 시트: 오류 데이터 (있을 경우)
- 헤더 스타일 적용 (K-MELLODDY 표준 색상)
"""

import logging
from pathlib import Path

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

logger = logging.getLogger("pipeline.step5")

# K-MELLODDY 헤더 색상
HEADER_FILL_REQUIRED = PatternFill("solid", start_color="4472C4")   # 파랑 (필수)
HEADER_FILL_OPTIONAL = PatternFill("solid", start_color="70AD47")   # 초록 (옵션)
HEADER_FILL_ERROR    = PatternFill("solid", start_color="FF0000")   # 빨강 (오류)
HEADER_FONT          = Font(name="Arial", bold=True, color="FFFFFF", size=10)
CELL_FONT            = Font(name="Arial", size=10)
THIN_BORDER          = Border(
    left=Side(style="thin"), right=Side(style="thin"),
    top=Side(style="thin"),  bottom=Side(style="thin"),
)

REQUIRED_COLS = {
    "Chemical ID", "Chemical Name", "SMILES_Structure_Parent",
    "SMILES_Salt", "Test", "Test_Type", "Measurement_Type",
    "Measurement_Relation", "Measurement_Value", "Measurement_Unit",
}

# Data 시트에서 빈값을 "---"으로 표시할 컬럼 (SMILES / Value 제외)
FILLNA_DASH_COLS = {
    "Chemical ID", "Chemical Name",
    "Test", "Test_Type", "Test_Subject",
    "Measurement_Type", "Measurement_Relation", "Measurement_Unit",
}


def _write_sheet(ws, df: pd.DataFrame, fill_header: PatternFill):
    """DataFrame을 워크시트에 스타일 적용하여 기록."""
    # 헤더
    for col_idx, col_name in enumerate(df.columns, start=1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        cell.font   = HEADER_FONT
        cell.fill   = fill_header if col_name in REQUIRED_COLS else HEADER_FILL_OPTIONAL
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = THIN_BORDER

    # 데이터
    col_names = list(df.columns)
    for row_idx, row in enumerate(df.itertuples(index=False), start=2):
        for col_idx, value in enumerate(row, start=1):
            col_name = col_names[col_idx - 1]
            # 빈셀 → "---" (지정 컬럼만)
            if col_name in FILLNA_DASH_COLS:
                if value is None or str(value).strip() in ("", "nan"):
                    value = "---"
            cell = ws.cell(row=row_idx, column=col_idx, value=value)
            cell.font   = CELL_FONT
            cell.border = THIN_BORDER
            cell.alignment = Alignment(vertical="center")

    # 열 너비 자동 조정
    for col_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(col_idx)
        max_len = max(
            len(str(col_name)),
            *[len(str(v)) for v in df.iloc[:, col_idx - 1].fillna("")]
        ) if len(df) > 0 else len(str(col_name))
        ws.column_dimensions[col_letter].width = min(max_len + 4, 40)

    # 행 높이
    ws.row_dimensions[1].height = 30


def run(
    valid_df:   pd.DataFrame,
    invalid_df: pd.DataFrame,
    output_path: Path,
    mode:        str = "ADMET",
    sheet_name:  str = "Data",
) -> Path:
    """
    Args:
        valid_df   : 유효 데이터
        invalid_df : 오류 데이터
        output_path: 출력 파일 경로
        mode       : ADMET | InVivoPK
        sheet_name : 유효 데이터 시트명
    Returns:
        output_path
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    wb = Workbook()

    # ── Data 시트 ─────────────────────────────────────────────
    ws_data = wb.active
    ws_data.title = sheet_name
    ws_data.freeze_panes = "A2"

    if valid_df.empty:
        logger.warning("유효 데이터 없음 — Data 시트 비어있음")
        ws_data["A1"] = "유효 데이터 없음"
    else:
        _write_sheet(ws_data, valid_df, HEADER_FILL_REQUIRED)
        logger.info("Data 시트: %d행 기록", len(valid_df))

    # ── _ERROR 시트 ───────────────────────────────────────────
    if not invalid_df.empty:
        ws_err = wb.create_sheet("_ERROR")
        ws_err.freeze_panes = "A2"
        _write_sheet(ws_err, invalid_df, HEADER_FILL_ERROR)
        logger.info("_ERROR 시트: %d행 기록", len(invalid_df))

    wb.save(output_path)
    logger.info("Excel 저장 완료: %s", output_path)
    return output_path

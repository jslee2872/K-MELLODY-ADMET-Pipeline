# steps/step0_gachon_parser.py
"""
Gachon CRO 보고서 (xls/xlsx) → K-MELLODDY STD 중간 형식 변환

지원하는 보고서 유형:
  [A] IC50 모드  : 10-dose curve fit → IC50 값 (M)
      Summary 시트: row N = "Kinase:", row N+1 이후 = kinase명 + IC50값
      예) 20180905-GU-MK-KP-SQ4 / 20180905-GU-MK-KP-KMH23
          20190328-BN8, 20190530-SQ19

  [A2] IC50 모드 (ATP 농도별)
      Summary 시트: row N = "Compound ID:", col1~ = "[ATP](µM): 1" ...
                   kinase명은 직전 행(row N-2, col1)에서 추출
                   row N+k: compound_name + ic50_at_each_atp_conc
      예) 20180907-GU-MK-MOA-RV02-SQ13_AVK119-KMH29-for-Five_IC50-GSK3b

  [B] %Activity 모드 (단일 kinase, 다화합물)
      Summary 시트: row N = "Compound ID:", col1 = "Data 1", col2 = "Data 2"
                   row N+k: compound_name + data1 + data2 (각 %Activity)
                   kinase명은 직전 header 행 (row N-1, col1)에서 추출
      예) 20180906-GU-MK-KP-RV01-SQ-26Cpd-for-GSK3b
          20190827-GU-MK-KP-BN-3Cpd-for-GSK3b

  [C] %Activity 모드 (다 kinase, 단일/소수 화합물)
      Summary 시트: row N-1 = 화합물명(col 1), row N = "Kinase:", "Data 1"/"Substrate:", "Data 2"
                   row N+k: kinase명 + Data1 + Data2
      예) 20180809-GU-MK-KP-RV01-SQ4-KMH23-53Kinases
          20180809-GU-MK-KP-RV01-SQ4-KMH23-17-Lipid-Kinases (col1=Substrate:)

출력: 파이프라인 호환 DataFrame
  Chemical ID | Chemical Name | SMILES_Structure_Parent | SMILES_Salt
  Test | Test_Type | Test_Subject | Measurement_Type
  Measurement_Relation | Measurement_Value | Measurement_Unit
  Measurement_Conc | Comment
"""

import logging
import pandas as pd

logger = logging.getLogger("pipeline.step0")


# ── 보고서 유형 자동 감지 ─────────────────────────────────────────────

def _detect_report_type(df_summary: pd.DataFrame) -> str:
    """
    Summary 시트를 보고 보고서 유형을 반환.
      "ic50"            : IC50 모드 — "Kinase:" 행 col1 = 화합물명
      "ic50_atp"        : IC50 모드 (ATP 농도별) — "Compound ID:" 행 col1 = "[ATP](µM):"
      "activity_multi"  : %Activity 모드 (단일 kinase, 다화합물)
                          "Compound ID:" 행 col1 = "Data 1"
      "activity"        : %Activity 모드 (다 kinase, 단일/소수 화합물)
                          "Kinase:" 행 col1 = "Data 1" 또는 "Substrate:"
    """
    for _, row in df_summary.iterrows():
        cell0 = str(row.iloc[0]).strip()

        # "Compound ID:" 헤더: col1 값으로 activity_multi vs ic50_atp 구분
        if cell0 == "Compound ID:":
            col1 = str(row.iloc[1]).strip() if pd.notna(row.iloc[1]) else ""
            if col1.lower().startswith("data"):
                return "activity_multi"
            elif col1.lower().startswith("[atp]"):
                return "ic50_atp"

        # "Kinase:" 헤더: col1 값으로 activity vs ic50 구분
        if cell0 == "Kinase:":
            col1 = str(row.iloc[1]).strip() if pd.notna(row.iloc[1]) else ""
            # col1 = "Data 1" (53-kinase) 또는 "Substrate:" (Lipid kinase) → activity
            if col1.lower().startswith("data") or col1.lower().startswith("substrate"):
                return "activity"
            else:
                return "ic50"

    return "ic50"   # 기본값


def _extract_test_conc_um(df_summary: pd.DataFrame, default: float = 30.0) -> float:
    """
    Summary 시트의 텍스트에서 단일농도 시험 농도(µM)를 추출.
    예) "single dose duplicate mode at a concentration of 10 μM" → 10.0
    """
    import re
    for _, row in df_summary.iterrows():
        cell0 = str(row.iloc[0])
        m = re.search(r"concentration of\s+(\d+(?:\.\d+)?)\s*[μu]M", cell0, re.IGNORECASE)
        if m:
            return float(m.group(1))
    return default


# ── IC50 모드 파서 (ATP 농도별) ───────────────────────────────────────

def _parse_summary_ic50_atp(df_summary: pd.DataFrame) -> tuple[dict, dict]:
    """
    [A2] IC50 모드 (ATP 농도별) Summary 파싱.
    반환: (main_data, control_data)
      main_data    : {kinase: {compound_name: {atp_label: ic50_value_or_None}}}
      control_data : {ctrl_name: {kinase: {atp_label: ic50_value_or_None}}}
                     Staurosporine 행이 있으면 control로 수집

    레이아웃:
      row N-2: [None, kinase_name, ...]         ← kinase 이름 행
      row N  : ['Compound ID:', '[ATP](µM): 1', '[ATP](µM): 10', ...]  ← 헤더
      row N+k: [compound_name, ic50_1, ic50_10, ...]
      row N+m: ['Staurosporine', ic50_1, ...]   ← control 행
    """
    result: dict       = {}
    control_data: dict = {}
    header_row_idx     = None
    kinase_name        = "Unknown"
    atp_cols: list[tuple[int, str]] = []   # [(col_idx, atp_label), ...]

    def _extract_atp_vals(row) -> dict:
        vals = {}
        for col_idx, atp_label in atp_cols:
            val = row.iloc[col_idx] if col_idx < len(row) else None
            if pd.notna(val) and str(val).strip() not in ("", "nan"):
                try:
                    vals[atp_label] = float(val)
                except (ValueError, TypeError):
                    vals[atp_label] = None
            else:
                vals[atp_label] = None
        return vals

    for i, row in df_summary.iterrows():
        cell0 = str(row.iloc[0]).strip()

        if cell0 == "Compound ID:":
            header_row_idx = i
            for offset in [2, 1]:
                if i - offset >= 0:
                    prev = df_summary.iloc[i - offset]
                    for c in range(1, len(prev)):
                        v = str(prev.iloc[c]).strip()
                        if v and v.lower() != "nan" and not v.startswith("[") and not v.startswith("Compound"):
                            kinase_name = v
                            break
                    if kinase_name != "Unknown":
                        break
            atp_cols = []
            for c in range(1, len(row)):
                hdr = str(row.iloc[c]).strip()
                if hdr.lower().startswith("[atp]"):
                    atp_cols.append((c, hdr))
            if kinase_name not in result:
                result[kinase_name] = {}
            continue

        if header_row_idx is not None:
            if not cell0 or cell0.lower() == "nan":
                continue
            if len(cell0) > 50:
                continue
            # Staurosporine → control_data
            if "staurosporine" in cell0.lower():
                ctrl_name = cell0
                if ctrl_name not in control_data:
                    control_data[ctrl_name] = {}
                control_data[ctrl_name][kinase_name] = _extract_atp_vals(row)
                continue
            # 일반 화합물
            cmpd = cell0
            result[kinase_name][cmpd] = _extract_atp_vals(row)

    return result, control_data


def _build_ic50_atp_rows(
    ic50_atp_data: dict,
    compound_id: str | None,
    smiles_value: str | None,
    control_data: dict | None = None,
) -> list[dict]:
    """
    ATP 농도별 IC50 데이터 딕셔너리 → STD 행 리스트.
    ic50_atp_data: {kinase: {compound: {"[ATP](µM): 1": val, ...}}}
    각 ATP 농도를 별도 행으로 출력; Measurement_Conc에 ATP 농도(µM) 기록.
    control_data: {ctrl_name: {kinase: {"[ATP](µM): 1": val, ...}}}  (Data Augmentation)
    """
    import re

    def _atp_rows_for(cid, cmpd, smiles, kinase, atp_dict, note_extra=""):
        sub = []
        for atp_label, ic50_val in atp_dict.items():
            m = re.search(r"(\d+(?:\.\d+)?)", atp_label)
            atp_um = m.group(1) if m else "?"
            if ic50_val is None:
                val_str  = ""
                relation = ">"
                note     = "No inhibition / curve fit failed"
            else:
                val_str  = f"{ic50_val:.2e}"
                relation = "="
                note     = f"ATP={atp_um}µM" + (f"; {note_extra}" if note_extra else "")
            sub.append({
                "Chemical ID":             cid,
                "Chemical Name":           cmpd,
                "SMILES_Structure_Parent": smiles or "",
                "SMILES_Salt":             "",
                "Test":                    "Kinase",
                "Test_Type":               "IC50",
                "Test_Subject":            kinase,
                "Measurement_Type":        "IC50",
                "Measurement_Relation":    relation,
                "Measurement_Value":       val_str,
                "Measurement_Unit":        "M",
                "Measurement_Conc":        atp_um,
                "Comment":                 note,
            })
        return sub

    rows = []
    # ── 본 화합물 IC50 행
    for kinase, cmpd_dict in ic50_atp_data.items():
        for cmpd_idx, (cmpd, atp_dict) in enumerate(cmpd_dict.items(), start=1):
            cid = compound_id or f"GU-{cmpd_idx:04d}"
            rows.extend(_atp_rows_for(cid, cmpd, smiles_value, kinase, atp_dict))
    # ── Control 화합물 행 (Data Augmentation)
    if control_data:
        for ctrl_idx, (ctrl_name, kinase_dict) in enumerate(control_data.items(), start=1):
            ctrl_cid = f"CTRL-{ctrl_idx:04d}"
            for kinase, atp_dict in kinase_dict.items():
                rows.extend(_atp_rows_for(
                    ctrl_cid, ctrl_name, "", kinase, atp_dict,
                    note_extra="Control compound (Data Augmentation)",
                ))
    return rows


# ── IC50 모드 파서 ────────────────────────────────────────────────────

def _parse_summary_ic50(df_summary: pd.DataFrame) -> tuple[dict, dict]:
    """
    [A] IC50 모드 Summary 파싱.
    반환: (ic50_data, control_data)
      ic50_data    : {compound_name: {kinase: ic50_value_or_None}}
      control_data : {control_name: {kinase: ic50_value_or_None}}
                     헤더 행에서 col2="IC50 (M) Control Cmpd", col3="Control Cmpd ID" 추출

    레이아웃:
      row N  : ['Kinase:', compound1, ..., ...]
      row M  : [header_label, 'Compound IC50* (M):', 'IC50 (M) Control Cmpd', 'Control Cmpd ID']
      row N+k: [kinase_name, ic50_cmpd, ic50_ctrl, ctrl_id]
    """
    ic50_data: dict    = {}
    control_data: dict = {}
    header_row_idx     = None
    compounds: list    = []   # [(col_idx, cmpd_name), ...]
    ctrl_col: int | None  = None  # Control IC50 컬럼 인덱스
    ctrl_id_col: int | None = None  # Control ID 컬럼 인덱스

    for i, row in df_summary.iterrows():
        cell0 = str(row.iloc[0]).strip()

        # 헤더 레이블 행에서 Control IC50 컬럼 인덱스 파악
        # 예) row16: [nan, 'Compound IC50* (M):', 'IC50 (M) Control Cmpd', 'Control Cmpd ID']
        for c in range(len(row)):
            hdr = str(row.iloc[c]).strip()
            if "control" in hdr.lower() and "ic50" in hdr.lower():
                ctrl_col = c
            if "control" in hdr.lower() and "id" in hdr.lower():
                ctrl_id_col = c

        if cell0 == "Kinase:":
            header_row_idx = i
            compounds = []
            for c in range(1, len(row)):
                val = str(row.iloc[c]).strip()
                if val and val.lower() != "nan":
                    compounds.append((c, val))
            for _, cname in compounds:
                ic50_data[cname] = {}
            continue

        if header_row_idx is not None and cell0 and not cell0.startswith("*") and cell0.lower() != "nan":
            # 주석 행 걸러내기: kinase명은 50자 이내 (긴 안내 문구 제외)
            if len(cell0) > 50:
                continue
            kinase = cell0

            # 본 화합물 IC50 파싱
            for col_idx, cname in compounds:
                val = row.iloc[col_idx] if col_idx < len(row) else None
                if pd.notna(val) and str(val).strip() not in ("", "nan"):
                    try:
                        ic50_data[cname][kinase] = float(val)
                    except (ValueError, TypeError):
                        ic50_data[cname][kinase] = None
                else:
                    ic50_data[cname][kinase] = None

            # Control IC50 파싱 (컬럼이 있을 때)
            if ctrl_col is not None:
                ctrl_val = row.iloc[ctrl_col] if ctrl_col < len(row) else None
                ctrl_id  = str(row.iloc[ctrl_id_col]).strip() if (ctrl_id_col is not None and ctrl_id_col < len(row)) else "Control"
                if ctrl_id.lower() == "nan" or not ctrl_id:
                    ctrl_id = "Control"
                if ctrl_id not in control_data:
                    control_data[ctrl_id] = {}
                if pd.notna(ctrl_val) and str(ctrl_val).strip() not in ("", "nan"):
                    try:
                        control_data[ctrl_id][kinase] = float(ctrl_val)
                    except (ValueError, TypeError):
                        control_data[ctrl_id][kinase] = None
                else:
                    control_data[ctrl_id][kinase] = None

    return ic50_data, control_data


# ── %Activity 모드 파서 (단일 kinase, 다화합물) ───────────────────────

def _parse_summary_activity_multi(df_summary: pd.DataFrame) -> dict:
    """
    [B] %Activity 모드 (단일 kinase, 다화합물) Summary 파싱.
    반환: (result, control_data)
      result       : {kinase_name: {compound_name: {"Data1": float, "Data2": float}}}
      control_data : {ctrl_name: {kinase_name: {"IC50": float}}}
                     "Staurosporine IC50 (M)" 행이 있으면 control로 수집

    레이아웃:
      row N-1: [None, kinase_name, ...]               ← kinase 이름 행
      row N  : ['Compound ID:', 'Data 1', 'Data 2', ...]← 컬럼 헤더 행
      row N+k: [compound_name, data1_val, data2_val, ...]
      마지막: ['Staurosporine IC50 (M)', val]          ← control IC50 행
    """
    result: dict       = {}   # {kinase: {compound: {"Data1": v, "Data2": v}}}
    control_data: dict = {}   # {ctrl_name: {kinase: {"IC50": val}}}
    header_row_idx     = None
    kinase_name        = "Unknown"
    data_cols: list[tuple[int, str]] = []  # [(col_idx, label), ...]

    for i, row in df_summary.iterrows():
        cell0 = str(row.iloc[0]).strip()

        if cell0 == "Compound ID:":
            header_row_idx = i
            # kinase명: 바로 앞 행에서 추출
            if i > 0:
                prev = df_summary.iloc[i - 1]
                for c in range(1, len(prev)):
                    v = str(prev.iloc[c]).strip()
                    if v and v.lower() != "nan":
                        kinase_name = v
                        break
            # Data 컬럼 인덱스 파악 (col1="Data 1", col2="Data 2" ...)
            data_cols = []
            for c in range(1, len(row)):
                hdr = str(row.iloc[c]).strip()
                if hdr.lower().startswith("data"):
                    data_cols.append((c, hdr.replace(" ", "")))   # ("Data1", "Data2")
            result[kinase_name] = {}
            continue

        if header_row_idx is not None:
            if not cell0 or cell0.lower() == "nan":
                continue
            # "Staurosporine IC50 (M)" 행 → control_data에 IC50 수집
            if "staurosporine" in cell0.lower() and "ic50" in cell0.lower():
                ctrl_name = "Staurosporine"
                ctrl_val = row.iloc[1] if len(row) > 1 else None
                if pd.notna(ctrl_val) and str(ctrl_val).strip() not in ("", "nan"):
                    try:
                        ctrl_ic50 = float(ctrl_val)
                    except (ValueError, TypeError):
                        ctrl_ic50 = None
                else:
                    ctrl_ic50 = None
                if ctrl_name not in control_data:
                    control_data[ctrl_name] = {}
                control_data[ctrl_name][kinase_name] = {"IC50": ctrl_ic50}
                break
            # 화합물 데이터행
            cmpd = cell0
            result[kinase_name][cmpd] = {}
            for col_idx, label in data_cols:
                val = row.iloc[col_idx] if col_idx < len(row) else None
                if pd.notna(val) and str(val).strip() not in ("", "nan"):
                    try:
                        result[kinase_name][cmpd][label] = float(val)
                    except (ValueError, TypeError):
                        result[kinase_name][cmpd][label] = None
                else:
                    result[kinase_name][cmpd][label] = None

    return result, control_data


def _build_activity_multi_rows(
    activity_data: dict,
    compound_id_map: dict | None,
    smiles_value: str | None,
    test_conc_um: float,
    control_data: dict | None = None,
    dose_response: dict | None = None,
) -> list[dict]:
    """
    단일 kinase × 다화합물 %Activity → STD 행 리스트.
    activity_data: {kinase: {compound: {"Data1": v, "Data2": v}}}
    compound_id_map: {compound_name: id} — None이면 자동 생성
    control_data: {ctrl_name: {kinase: {"IC50": val}}}  (Data Augmentation)
    dose_response: {kinase_name: {compound_name: [(conc_m, inh_pct), ...]}}
    """
    rows = []
    # ── 본 화합물 %Inhibition 행
    for kinase, cmpd_dict in activity_data.items():
        for cmpd_idx, (cmpd, rep_dict) in enumerate(cmpd_dict.items(), start=1):
            if compound_id_map and cmpd in compound_id_map:
                cid = compound_id_map[cmpd]
            else:
                cid = f"GU-{cmpd_idx:04d}"
            # dose_response 데이터가 있으면 농도별 행으로 대체
            dr_points = (dose_response or {}).get(kinase, {}).get(cmpd, [])
            if dr_points:
                for conc_m, inh_pct in dr_points:
                    rows.append(_make_inhibition_row(
                        cid, cmpd, smiles_value or "", kinase,
                        inhibition_val=inh_pct,
                        test_conc_um=test_conc_um,
                        conc_m=conc_m,
                    ))
            else:
                for rep_label, act_val in rep_dict.items():
                    if act_val is None:
                        val_str  = ""
                        relation = "="
                        note     = "No data"
                    else:
                        inhibition = round(100.0 - act_val, 2)
                        val_str    = str(inhibition)
                        relation   = "="
                        note       = f"% Activity={round(act_val, 2)}; converted to %Inhibition"
                    rows.append({
                        "Chemical ID":             cid,
                        "Chemical Name":           cmpd,
                        "SMILES_Structure_Parent": smiles_value or "",
                        "SMILES_Salt":             "",
                        "Test":                    "Kinase",
                        "Test_Type":               f"Inhibition_at_{int(test_conc_um)}uM",
                        "Test_Subject":            kinase,
                        "Measurement_Type":        f"Inhibition_{int(test_conc_um)}uM",
                        "Measurement_Relation":    relation,
                        "Measurement_Value":       val_str,
                        "Measurement_Unit":        "%",
                        "Measurement_Conc":        str(test_conc_um),
                        "Comment":                 f"{rep_label}; {note}",
                    })
    # ── Control 화합물 IC50 행 + %Inhibition 행 (Data Augmentation)
    if control_data:
        for ctrl_idx, (ctrl_name, kinase_dict) in enumerate(control_data.items(), start=1):
            ctrl_cid = f"CTRL-{ctrl_idx:04d}"
            for kinase, val_dict in kinase_dict.items():
                ic50_val = val_dict.get("IC50") if isinstance(val_dict, dict) else val_dict
                rows.append(_make_ic50_row(
                    ctrl_cid, ctrl_name, "", kinase, ic50_val,
                    note_extra="Control compound (Data Augmentation)",
                ))
                # dose_response에 컨트롤 데이터가 있으면 농도별 행
                dr_ctrl = (dose_response or {}).get(kinase, {}).get(ctrl_name, [])
                if dr_ctrl:
                    for conc_m, inh_pct in dr_ctrl:
                        rows.append(_make_inhibition_row(
                            ctrl_cid, ctrl_name, "", kinase,
                            inhibition_val=inh_pct,
                            test_conc_um=test_conc_um,
                            conc_m=conc_m,
                            note_extra="Control compound (Data Augmentation)",
                        ))
                else:
                    rows.append(_make_inhibition_row(
                        ctrl_cid, ctrl_name, "", kinase,
                        inhibition_val=None,
                        test_conc_um=test_conc_um,
                        note_extra="Control compound (Data Augmentation)",
                    ))
    return rows


# ── %Activity 모드 파서 (다 kinase, 단일/소수 화합물) ─────────────────

def _parse_summary_activity(df_summary: pd.DataFrame) -> tuple[dict, dict]:
    """
    [C] %Activity 모드 (다 kinase, 단일/소수 화합물) Summary 파싱.
    반환: (activity_data, control_data)
      activity_data : {compound_name: {kinase: {"Data1": float, "Data2": float}}}
      control_data  : {ctrl_name: {kinase: {"IC50": float}}}
                      col4(Control IC50), col5(Control ID) 가 있으면 수집
                      예) PI3K Lipid kinase 파일: 각 kinase 행에 col4=IC50, col5=ctrl_id

    레이아웃:
      row N-1: [None, compound_name, ...]             ← 화합물명 행
      row N  : ['Kinase:', 'Substrate:'/'Data 1', 'Data 1'/'Data 2', ...]← 헤더 행
      row N+k: [kinase_name, substrate?, data1, data2, ctrl_ic50, ctrl_id]
    """
    activity_data: dict = {}
    control_data: dict  = {}
    header_row_idx      = None
    compound_row_idx    = None
    compounds: list     = []   # [(col_idx, compound_name, rep_label), ...]
    ctrl_ic50_col: int | None = None   # Control IC50 컬럼 인덱스
    ctrl_id_col: int | None   = None   # Control ID 컬럼 인덱스

    for i, row in df_summary.iterrows():
        cell0 = str(row.iloc[0]).strip()

        # 헤더 레이블 행에서 Control 컬럼 인덱스 파악
        # 예) row20: [nan, nan, '%Activity...', nan, 'Control Compound IC50* (M):', 'Control Compound ID:']
        for c in range(len(row)):
            hdr = str(row.iloc[c]).strip()
            if "control" in hdr.lower() and "ic50" in hdr.lower():
                ctrl_ic50_col = c
            if "control" in hdr.lower() and "id" in hdr.lower():
                ctrl_id_col = c

        if cell0 == "Kinase:":
            header_row_idx = i
            if compound_row_idx is not None:
                prev_row = df_summary.iloc[compound_row_idx]
                data_cols = []
                for c in range(1, len(row)):
                    hdr = str(row.iloc[c]).strip()
                    if hdr.lower().startswith("data"):
                        data_cols.append(c)
                cmpd_name = None
                for c in range(1, len(prev_row)):
                    val = str(prev_row.iloc[c]).strip()
                    if val and val.lower() != "nan":
                        cmpd_name = val
                        break
                if cmpd_name and data_cols:
                    compounds = [(c, cmpd_name, f"Data{k+1}") for k, c in enumerate(data_cols)]
                    activity_data[cmpd_name] = {}
            continue

        # 직전 행 인덱스 추적
        if cell0 not in ("Kinase:",) and cell0:
            if header_row_idx is None:
                compound_row_idx = i

        # 헤더 이후: kinase 데이터행
        if header_row_idx is not None and cell0 and not cell0.startswith("*") and cell0.lower() != "nan":
            kinase = cell0

            # 본 화합물 %Activity 파싱
            for col_idx, cname, rep_label in compounds:
                val = row.iloc[col_idx] if col_idx < len(row) else None
                if pd.notna(val) and str(val).strip() not in ("", "nan"):
                    try:
                        fval = float(val)
                    except (ValueError, TypeError):
                        fval = None
                else:
                    fval = None
                if kinase not in activity_data[cname]:
                    activity_data[cname][kinase] = {}
                activity_data[cname][kinase][rep_label] = fval

            # Control IC50 파싱 (PI3K 스타일: 각 kinase 행에 ctrl IC50 + ctrl ID)
            if ctrl_ic50_col is not None:
                ctrl_val = row.iloc[ctrl_ic50_col] if ctrl_ic50_col < len(row) else None
                ctrl_id  = str(row.iloc[ctrl_id_col]).strip() if (ctrl_id_col is not None and ctrl_id_col < len(row)) else "Control"
                if ctrl_id.lower() == "nan" or not ctrl_id:
                    ctrl_id = "Control"
                if ctrl_id not in control_data:
                    control_data[ctrl_id] = {}
                if pd.notna(ctrl_val) and str(ctrl_val).strip() not in ("", "nan"):
                    try:
                        ctrl_ic50 = float(ctrl_val)
                    except (ValueError, TypeError):
                        ctrl_ic50 = None
                else:
                    ctrl_ic50 = None
                control_data[ctrl_id][kinase] = {"IC50": ctrl_ic50}

    return activity_data, control_data


# ── 개별 kinase 시트 IC50 추출 (fallback용) ──────────────────────────

def _parse_ic50_from_sheet(df_raw: pd.DataFrame) -> dict:
    """개별 kinase 시트에서 IC50 값 추출 (IC50 행: col[1] == 'IC50 (M)')."""
    result = {}
    for _, row in df_raw.iterrows():
        if str(row.iloc[1]).strip() == "IC50 (M)":
            for col_idx in range(2, len(row)):
                col_header = df_raw.iloc[3, col_idx]
                val = row.iloc[col_idx]
                if pd.notna(val) and str(val).strip() not in ("", "nan"):
                    result[str(col_header).strip()] = val
    return result


def _parse_dose_response_from_sheet(df_raw: pd.DataFrame) -> dict:
    """
    개별 kinase 시트에서 농도별 %Activity 데이터 추출.

    두 가지 레이아웃을 지원:

    [타입 A] IC50 보고서 기준 (Conc.(M) 헤더 두 번 등장):
      Row ~16   : [blank, Conc.(M), CompoundA, ...] ← %Activity 섹션 헤더
      Row ~17~27: [blank, conc_val, act_A, act_B, ..., act_stauro, stauro_conc]

    [타입 B] Activity 보고서 기준 (%Activity / %Activity 레이블 후 Compound ID 헤더):
      Row ~17   : ["%Activity" or "% Activity", blank, ...]
      Row ~18   : [blank, "Compound ID", "Data 1", "Data 2", ..., "Staurosporine", "Stauro Conc.(M)"]
      Row ~19   : [blank, BN-17, 98.23, 97.26, ..., 1.03, 0.00002]
      Row ~20   : [blank, BN-18, 94.85, 90.47, ..., 0.86, 0.000005]
      ...

    반환:
      {
        compound_name: [(conc_M, inhibition_pct), ...],   # inhibition = clip(100 - activity, 0, 100)
        ...
      }
    """
    result = {}

    # ── [타입 A] %Activity 섹션 헤더 행 찾기 ─────────────────────────────
    # "Conc.(M)" 이 두 번 등장 → 두 번째가 %Activity 섹션 헤더
    conc_header_rows = []
    for i, row in df_raw.iterrows():
        for c in range(len(row)):
            val = str(row.iloc[c]).strip()
            if val.lower() in ("conc.(m)", "conc. (m)", "conc(m)"):
                conc_header_rows.append(i)
                break
    if len(conc_header_rows) >= 2:
        # 타입 A 처리
        act_header_row = conc_header_rows[1]
        header = df_raw.iloc[act_header_row]

        conc_col = None
        cmpd_cols = {}
        stauro_conc_col = None

        for c in range(len(header)):
            val = str(header.iloc[c]).strip()
            if val.lower() in ("conc.(m)", "conc. (m)", "conc(m)"):
                conc_col = c
            elif val.lower() in ("stauro conc.(m)", "stauro conc. (m)", "staurosporine conc.(m)"):
                stauro_conc_col = c
            elif val and val.lower() not in ("nan", "", "data 1", "data 2"):
                cmpd_cols[c] = val

        if conc_col is not None and cmpd_cols:
            for cmpd_name in cmpd_cols.values():
                result[cmpd_name] = []
            for i in range(act_header_row + 1, len(df_raw)):
                row = df_raw.iloc[i]
                conc_raw = row.iloc[conc_col]
                if pd.isna(conc_raw) or str(conc_raw).strip() in ("", "nan"):
                    break
                conc_str = str(conc_raw).strip().upper()
                if conc_str in ("HILLSLOPE", "IC50 (M)", "IC50(M)"):
                    break
                if conc_str == "DMSO":
                    continue
                try:
                    conc_m = float(conc_raw)
                except (ValueError, TypeError):
                    continue
                if conc_m <= 0:
                    continue
                for c, cmpd_name in cmpd_cols.items():
                    act_raw = row.iloc[c]
                    if pd.isna(act_raw) or str(act_raw).strip() in ("", "nan"):
                        continue
                    try:
                        act_pct = float(act_raw)
                    except (ValueError, TypeError):
                        continue
                    inh_pct = max(0.0, min(100.0, round(100.0 - act_pct, 2)))
                    result[cmpd_name].append((conc_m, inh_pct))
            result = {k: v for k, v in result.items() if v}
            return result

    # ── [타입 B] "%Activity" 레이블 행 찾기 ──────────────────────────────
    # col 0 에 "%Activity" 또는 "% Activity" 등장 → 다음 행이 Compound ID 헤더
    act_label_row = None
    for i, row in df_raw.iterrows():
        val = str(row.iloc[0]).strip().lower().replace(" ", "")
        if val in ("%activity", "activity", "%inhibition"):
            act_label_row = i
            break
    if act_label_row is None:
        return result   # 두 타입 모두 해당 없음

    # act_label_row + 1 = "Compound ID" 헤더 행
    cid_header_row = act_label_row + 1
    if cid_header_row >= len(df_raw):
        return result
    header = df_raw.iloc[cid_header_row]

    # Compound ID 헤더 행 확인
    cid_col = None
    data_cols = {}       # {col_idx: "Data1" or "Data2"}
    ctrl_act_col  = None  # 컨트롤 화합물 %activity 컬럼 (Staurosporine 또는 기타)
    ctrl_conc_col = None  # 컨트롤 농도 컬럼
    ctrl_name_str = None  # 컨트롤 화합물명

    for c in range(len(header)):
        val = str(header.iloc[c]).strip()
        val_l = val.lower()
        if val_l == "compound id":
            cid_col = c
        elif val_l in ("data 1", "data1"):
            data_cols[c] = "Data1"
        elif val_l in ("data 2", "data2"):
            data_cols[c] = "Data2"
        elif val_l in ("stauro conc.(m)", "stauro conc. (m)", "staurosporine conc.(m)",
                       "control conc. (m)", "control conc.(m)"):
            ctrl_conc_col = c
        elif val and val_l not in ("nan", "", "compound id", "data 1", "data 2",
                                   "data1", "data2") and ctrl_act_col is None:
            # 첫 번째로 나오는 비-표준 컬럼 = 컨트롤 화합물 (Staurosporine 또는 PI-103 등)
            # 단, ctrl_conc_col 이후에 나와야 함 (아직 모르므로 후처리)
            pass

    # ctrl_conc_col 인접 컬럼(앞 또는 뒤) = 컨트롤 화합물 act 컬럼
    if ctrl_conc_col is not None:
        for candidate in (ctrl_conc_col - 1, ctrl_conc_col + 1):
            if 0 <= candidate < len(header):
                ctrl_name_raw = str(header.iloc[candidate]).strip()
                if ctrl_name_raw.lower() not in ("nan", "", "compound id",
                                                  "data 1", "data 2", "data1", "data2"):
                    ctrl_act_col  = candidate
                    ctrl_name_str = ctrl_name_raw
                    break

    if cid_col is None:
        return result

    # ── 데이터 행 수집 ──────────────────────────────────────────────
    # 각 화합물(compound ID)은 하나의 행 (단일 농도)
    # 컨트롤 화합물(Staurosporine / PI-103)은 농도별 데이터가 별도 컬럼에 있음
    ctrl_data = []    # [(conc_m, act_pct), ...]

    for i in range(cid_header_row + 1, len(df_raw)):
        row = df_raw.iloc[i]
        cid_val = row.iloc[cid_col] if cid_col < len(row) else None

        # 컨트롤 농도별 데이터 수집
        if ctrl_act_col is not None and ctrl_conc_col is not None:
            s_conc_raw = row.iloc[ctrl_conc_col] if ctrl_conc_col < len(row) else None
            s_act_raw  = row.iloc[ctrl_act_col]  if ctrl_act_col  < len(row) else None
            if pd.notna(s_conc_raw) and pd.notna(s_act_raw):
                try:
                    s_conc = float(s_conc_raw)
                    s_act  = float(s_act_raw)
                    if s_conc > 0:
                        ctrl_data.append((s_conc, s_act))
                except (ValueError, TypeError):
                    pass

        # 본 화합물 행은 스킵 (단일 농도 → Summary 파싱값 그대로 사용)
        if pd.isna(cid_val) or str(cid_val).strip().lower() in ("nan", "", "dmso"):
            continue
        cid_str = str(cid_val).strip()
        if cid_str.upper() in ("HILLSLOPE", "IC50 (M)", "IC50(M)"):
            break

    # 컨트롤 화합물만 dose_response로 추가
    if ctrl_data and ctrl_name_str:
        ctrl_inh = []
        for conc_m, act_pct in ctrl_data:
            inh_pct = max(0.0, min(100.0, round(100.0 - act_pct, 2)))
            ctrl_inh.append((conc_m, inh_pct))
        if ctrl_inh:
            result[ctrl_name_str] = ctrl_inh

    return result


def _parse_kinase_name(df_raw: pd.DataFrame) -> str:
    """시트 첫 행에서 kinase 이름 추출.
    'Kinase * Report for:' 헤더 다음 첫 번째 값을 우선 사용.
    없으면 우측에서 좌측으로 스캔하되 assay 기술명(ADP-GLO 등)은 제외.
    """
    row0 = df_raw.iloc[0]
    _ASSAY_NOISE = {"adp-glo assay", "adp glo assay", "kinase profiling report for:",
                    "kinase profiling report for: ", "kinase profiling report for:  "}

    # 1) "Report for:" 헤더 직후의 값 찾기
    for col_idx in range(len(row0)):
        val = str(row0.iloc[col_idx]).strip()
        if "report for" in val.lower():
            # 이 컬럼 이후 첫 번째 non-empty 값
            for c2 in range(col_idx + 1, len(row0)):
                v2 = str(row0.iloc[c2]).strip()
                if v2 and v2.lower() not in ("nan", "") and v2.lower() not in _ASSAY_NOISE:
                    return v2
            break

    # 2) fallback: 우측에서 좌측 스캔 (노이즈 제외)
    for col_idx in range(len(row0) - 1, -1, -1):
        val = str(row0.iloc[col_idx]).strip()
        if val and val.lower() not in ("nan", "") and val.lower() not in _ASSAY_NOISE:
            return val

    return "Unknown"


# ── STD DataFrame 생성 ────────────────────────────────────────────────

def _make_ic50_row(cid, cmpd, smiles_value, kinase, ic50_val, note_extra="") -> dict:
    """IC50 단일 행 딕셔너리 생성 헬퍼."""
    if ic50_val is None:
        val_str  = ""
        relation = ">"
        note     = "No inhibition / curve fit failed"
    else:
        val_str  = f"{ic50_val:.2e}"
        relation = "="
        note     = note_extra
    return {
        "Chemical ID":             cid,
        "Chemical Name":           cmpd,
        "SMILES_Structure_Parent": smiles_value or "",
        "SMILES_Salt":             "",
        "Test":                    "Kinase",
        "Test_Type":               "IC50",
        "Test_Subject":            kinase,
        "Measurement_Type":        "IC50",
        "Measurement_Relation":    relation,
        "Measurement_Value":       val_str,
        "Measurement_Unit":        "M",
        "Comment":                 note,
    }


def _make_inhibition_row(
    cid, cmpd, smiles_value, kinase,
    inhibition_val,          # float %Inhibition 값, 또는 None
    test_conc_um: float = 30.0,
    conc_m: float | None = None,   # 농도를 M 단위로 직접 지정 (dose-response용)
    rep_label: str = "",
    note_extra: str = "",
) -> dict:
    """%Inhibition 단일 행 딕셔너리 생성 헬퍼.

    conc_m 지정 시: 해당 농도(M)로 Measurement_Conc 기록,
                    Test_Type / Measurement_Type 은 Inhibition_dose_response 로 설정.
    conc_m 미지정 시: test_conc_um(µM) 기준으로 단일농도 행 생성.
    """
    if inhibition_val is None:
        val_str  = "---"
        relation = "="
        note     = "No data"
    else:
        val_str  = str(round(inhibition_val, 2))
        relation = "="
        note     = note_extra

    if conc_m is not None:
        # 농도별 dose-response 행
        conc_str  = f"{conc_m:.2e}"
        test_type = "Inhibition_dose_response"
        meas_type = "Inhibition_dose_response"
    else:
        # 단일 농도 행 (기존 방식)
        conc_str  = str(test_conc_um)
        test_type = f"Inhibition_at_{int(test_conc_um)}uM"
        meas_type = f"Inhibition_{int(test_conc_um)}uM"

    parts = [p for p in [rep_label, note] if p]
    return {
        "Chemical ID":             cid,
        "Chemical Name":           cmpd,
        "SMILES_Structure_Parent": smiles_value or "",
        "SMILES_Salt":             "",
        "Test":                    "Kinase",
        "Test_Type":               test_type,
        "Test_Subject":            kinase,
        "Measurement_Type":        meas_type,
        "Measurement_Relation":    relation,
        "Measurement_Value":       val_str,
        "Measurement_Unit":        "%",
        "Measurement_Conc":        conc_str,
        "Comment":                 "; ".join(parts),
    }


def _build_ic50_rows(
    ic50_by_compound: dict,
    compound_id: str | None,
    smiles_value: str | None,
    control_data: dict | None = None,
    test_conc_um: float = 30.0,
    dose_response: dict | None = None,
) -> list[dict]:
    """
    IC50 데이터 딕셔너리 → STD 행 리스트.

    각 화합물마다:
      - IC50 행
      - dose_response 있으면: 농도별 %Inhibition 행 (원출처 %Activity → 변환)
      - dose_response 없으면: 단일 %Inhibition 플레이스홀더 행 (---)

    control_data가 있으면 Control IC50 행 + Control %Inhibition 행도 생성.
    control_data: {ctrl_name: {kinase: ic50_value_or_None}}

    dose_response:
      {
        kinase: {
          compound_name: [(conc_m, inhibition_pct), ...],
          ctrl_name:     [(conc_m, inhibition_pct), ...],
        }
      }
    """
    rows = []
    # ── 본 화합물 IC50 행 + %Inhibition 행
    for cmpd_idx, (cmpd, kinase_dict) in enumerate(ic50_by_compound.items(), start=1):
        cid = compound_id or f"GU-{cmpd_idx:04d}"
        for kinase, ic50_val in kinase_dict.items():
            rows.append(_make_ic50_row(cid, cmpd, smiles_value, kinase, ic50_val))

            # dose-response 데이터가 있으면 농도별 행, 없으면 플레이스홀더
            dr_points = (dose_response or {}).get(kinase, {})
            # compound 이름 대소문자 무관 매칭
            cmpd_lower = cmpd.lower()
            matched_points = next(
                (pts for k, pts in dr_points.items() if k.lower() == cmpd_lower), None
            )
            if matched_points:
                for conc_m, inh_pct in matched_points:
                    rows.append(_make_inhibition_row(
                        cid, cmpd, smiles_value, kinase,
                        inhibition_val=inh_pct,
                        conc_m=conc_m,
                        note_extra="Data Augmentation from dose-response",
                    ))
            else:
                rows.append(_make_inhibition_row(
                    cid, cmpd, smiles_value, kinase,
                    inhibition_val=None,
                    test_conc_um=test_conc_um,
                    note_extra="Data Augmentation from IC50",
                ))

    # ── Control 화합물 IC50 행 + %Inhibition 행 (Data Augmentation)
    if control_data:
        for ctrl_idx, (ctrl_name, kinase_dict) in enumerate(control_data.items(), start=1):
            ctrl_cid = f"CTRL-{ctrl_idx:04d}"
            for kinase, ctrl_val in kinase_dict.items():
                rows.append(_make_ic50_row(
                    ctrl_cid, ctrl_name, "", kinase, ctrl_val,
                    note_extra="Control compound (Data Augmentation)",
                ))
                # Control dose-response 데이터
                dr_points = (dose_response or {}).get(kinase, {})
                ctrl_lower = ctrl_name.lower()
                matched_ctrl = next(
                    (pts for k, pts in dr_points.items() if k.lower() == ctrl_lower), None
                )
                if matched_ctrl:
                    for conc_m, inh_pct in matched_ctrl:
                        rows.append(_make_inhibition_row(
                            ctrl_cid, ctrl_name, "", kinase,
                            inhibition_val=inh_pct,
                            conc_m=conc_m,
                            note_extra="Control compound (Data Augmentation)",
                        ))
                else:
                    rows.append(_make_inhibition_row(
                        ctrl_cid, ctrl_name, "", kinase,
                        inhibition_val=None,
                        test_conc_um=test_conc_um,
                        note_extra="Control compound (Data Augmentation)",
                    ))
    return rows


def _build_activity_rows(
    activity_by_compound: dict,
    compound_id: str | None,
    smiles_value: str | None,
    test_conc_um: float = 30.0,
    control_data: dict | None = None,
    dose_response: dict | None = None,
) -> list[dict]:
    """
    %Activity 데이터 딕셔너리 → STD 행 리스트.
    Data1 / Data2 duplicate를 각각 별도 행으로 출력.
    control_data: {ctrl_name: {kinase: {"IC50": val}}}  (Data Augmentation)
    dose_response: {kinase_name: {compound_name: [(conc_m, inh_pct), ...]}}
    """
    rows = []
    # ── 본 화합물 %Inhibition 행
    for cmpd_idx, (cmpd, kinase_dict) in enumerate(activity_by_compound.items(), start=1):
        cid = compound_id or f"GU-{cmpd_idx:04d}"
        for kinase, rep_dict in kinase_dict.items():
            # dose_response 데이터가 있으면 농도별 행으로 대체
            dr_points = (dose_response or {}).get(kinase, {}).get(cmpd, [])
            if dr_points:
                for conc_m, inh_pct in dr_points:
                    rows.append(_make_inhibition_row(
                        cid, cmpd, smiles_value or "", kinase,
                        inhibition_val=inh_pct,
                        test_conc_um=test_conc_um,
                        conc_m=conc_m,
                    ))
            else:
                for rep_label, act_val in rep_dict.items():
                    if act_val is None:
                        val_str  = ""
                        relation = "="
                        note     = "No data"
                    else:
                        # %Activity → %Inhibition 변환 (100 - %Activity)
                        inhibition = round(100.0 - act_val, 2)
                        val_str  = str(inhibition)
                        relation = "="
                        note     = f"% Activity={round(act_val, 2)}; converted to %Inhibition"
                    rows.append({
                        "Chemical ID":             cid,
                        "Chemical Name":           cmpd,
                        "SMILES_Structure_Parent": smiles_value or "",
                        "SMILES_Salt":             "",
                        "Test":                    "Kinase",
                        "Test_Type":               f"Inhibition_at_{int(test_conc_um)}uM",
                        "Test_Subject":            kinase,
                        "Measurement_Type":        f"Inhibition_{int(test_conc_um)}uM",
                        "Measurement_Relation":    relation,
                        "Measurement_Value":       val_str,
                        "Measurement_Unit":        "%",
                        "Measurement_Conc":        str(test_conc_um),
                        "Comment":                 f"{rep_label}; {note}",
                    })
    # ── Control 화합물 IC50 행 + %Inhibition 행 (Data Augmentation)
    if control_data:
        for ctrl_idx, (ctrl_name, kinase_dict) in enumerate(control_data.items(), start=1):
            ctrl_cid = f"CTRL-{ctrl_idx:04d}"
            for kinase, val_dict in kinase_dict.items():
                ic50_val = val_dict.get("IC50") if isinstance(val_dict, dict) else val_dict
                rows.append(_make_ic50_row(
                    ctrl_cid, ctrl_name, "", kinase, ic50_val,
                    note_extra="Control compound (Data Augmentation)",
                ))
                # dose_response에 컨트롤 데이터가 있으면 농도별 행
                dr_ctrl = (dose_response or {}).get(kinase, {}).get(ctrl_name, [])
                if dr_ctrl:
                    for conc_m, inh_pct in dr_ctrl:
                        rows.append(_make_inhibition_row(
                            ctrl_cid, ctrl_name, "", kinase,
                            inhibition_val=inh_pct,
                            test_conc_um=test_conc_um,
                            conc_m=conc_m,
                            note_extra="Control compound (Data Augmentation)",
                        ))
                else:
                    rows.append(_make_inhibition_row(
                        ctrl_cid, ctrl_name, "", kinase,
                        inhibition_val=None,
                        test_conc_um=test_conc_um,
                        note_extra="Control compound (Data Augmentation)",
                    ))
    return rows


# ── 메인 실행 함수 ────────────────────────────────────────────────────

def run(
    input_path,
    compound_name: str | None = None,
    compound_id:   str | None = None,
    smiles_value:  str | None = None,
    sheet:         str | None = None,
) -> pd.DataFrame:
    """
    Gachon CRO 보고서를 파싱하여 STD 파이프라인 호환 DataFrame 반환.
    IC50 모드 / %Activity 모드를 자동 감지하여 처리.

    Args:
        input_path   : .xls / .xlsx 경로
        compound_name: 화합물명 수동 지정 (None이면 파일에서 추출)
        compound_id  : Chemical ID 수동 지정
        smiles_value : SMILES 수동 입력 (없으면 공란)
        sheet        : 특정 시트만 파싱 (None이면 전체)
    """
    logger.info("Gachon CRO 보고서 파싱: %s", input_path)

    xl     = pd.ExcelFile(input_path)
    sheets = xl.sheet_names
    logger.info("시트 목록: %s", sheets[:10])   # 최대 10개만 로그

    rows: list[dict] = []

    # ── Summary 시트 파싱 ─────────────────────────────────────────
    if "Summary" in sheets:
        df_summary  = pd.read_excel(input_path, sheet_name="Summary", header=None)
        report_type = _detect_report_type(df_summary)
        logger.info("보고서 유형 감지: [%s]", report_type.upper())

        if report_type == "ic50":
            # ── [A] IC50 모드 ──────────────────────────────────
            ic50_by_compound, control_data = _parse_summary_ic50(df_summary)
            logger.info("Summary(IC50) 파싱 완료: %d개 화합물, 컨트롤 %d종",
                        len(ic50_by_compound), len(control_data))

            # compound_name 수동 override
            if compound_name and compound_name not in ic50_by_compound and ic50_by_compound:
                first_key = list(ic50_by_compound.keys())[0]
                ic50_by_compound[compound_name] = ic50_by_compound.pop(first_key)
                logger.info("화합물명 override: %s → %s", first_key, compound_name)

            # ── 개별 kinase 시트에서 dose-response %Activity 추출 ──
            # dose_response: {kinase_name: {compound_name: [(conc_m, inh_pct), ...]}}
            dose_response: dict = {}
            kinase_sheets = [s for s in sheets if s.lower() != "summary"
                             and s.lower() != "sheet1"]
            for sname in kinase_sheets:
                df_k        = pd.read_excel(input_path, sheet_name=sname, header=None)
                kinase_name = _parse_kinase_name(df_k)
                dr_data     = _parse_dose_response_from_sheet(df_k)
                if dr_data:
                    dose_response[kinase_name] = dr_data
                    logger.info("dose-response 파싱: %s → %d화합물, %d농도점",
                                sname, len(dr_data),
                                sum(len(v) for v in dr_data.values()))

            # Summary 파싱 실패 시 개별 시트 fallback (IC50 추출)
            if not ic50_by_compound:
                logger.warning("Summary IC50 파싱 실패 → 개별 시트에서 추출")
                for sname in kinase_sheets:
                    df_k        = pd.read_excel(input_path, sheet_name=sname, header=None)
                    kinase_name = _parse_kinase_name(df_k)
                    ic50_vals   = _parse_ic50_from_sheet(df_k)
                    cname_key   = compound_name or (list(ic50_vals.keys())[0] if ic50_vals else "Unknown")
                    if cname_key not in ic50_by_compound:
                        ic50_by_compound[cname_key] = {}
                    for _, val in ic50_vals.items():
                        ic50_by_compound[cname_key][kinase_name] = val

            rows = _build_ic50_rows(
                ic50_by_compound, compound_id, smiles_value,
                control_data, dose_response=dose_response,
            )

        elif report_type == "ic50_atp":
            # ── [A2] IC50 모드 (ATP 농도별) ────────────────────
            ic50_atp_data, control_data = _parse_summary_ic50_atp(df_summary)
            n_cmpd = sum(len(v) for v in ic50_atp_data.values())
            logger.info("Summary(IC50-ATP) 파싱 완료: %d개 화합물, 컨트롤 %d종",
                        n_cmpd, len(control_data))

            # compound_name 수동 override: 첫 kinase의 첫 compound를 대체
            if compound_name and ic50_atp_data:
                for kinase in ic50_atp_data:
                    if ic50_atp_data[kinase] and compound_name not in ic50_atp_data[kinase]:
                        first_cmpd = list(ic50_atp_data[kinase].keys())[0]
                        ic50_atp_data[kinase][compound_name] = ic50_atp_data[kinase].pop(first_cmpd)
                        logger.info("화합물명 override: %s → %s", first_cmpd, compound_name)
                    break

            rows = _build_ic50_atp_rows(ic50_atp_data, compound_id, smiles_value, control_data)

        elif report_type == "activity_multi":
            # ── [B] %Activity 모드 (단일 kinase, 다화합물) ────
            conc_um = _extract_test_conc_um(df_summary, default=30.0)
            logger.info("시험 농도: %.1f µM", conc_um)
            activity_data, control_data = _parse_summary_activity_multi(df_summary)
            n_cmpd = sum(len(v) for v in activity_data.values())
            logger.info("Summary(%%Activity-multi) 파싱 완료: %d개 화합물, 컨트롤 %d종",
                        n_cmpd, len(control_data))

            # ── 개별 kinase 시트에서 dose-response %Activity 추출 ──
            dose_response: dict = {}
            kinase_sheets = [s for s in sheets if s.lower() not in ("summary", "sheet1")]
            for sname in kinase_sheets:
                df_k        = pd.read_excel(input_path, sheet_name=sname, header=None)
                kinase_name = _parse_kinase_name(df_k)
                dr_data     = _parse_dose_response_from_sheet(df_k)
                if dr_data:
                    dose_response[kinase_name] = dr_data
                    logger.info("dose-response 파싱: %s → %d화합물, %d농도점",
                                sname, len(dr_data),
                                sum(len(v) for v in dr_data.values()))

            rows = _build_activity_multi_rows(activity_data, None, smiles_value, conc_um, control_data,
                                              dose_response=dose_response)

        else:
            # ── [C] %Activity 모드 (다 kinase, 단일/소수 화합물) ──
            conc_um = _extract_test_conc_um(df_summary, default=30.0)
            logger.info("시험 농도: %.1f µM", conc_um)
            activity_by_compound, control_data = _parse_summary_activity(df_summary)
            logger.info("Summary(%%Activity) 파싱 완료: %d개 화합물, 컨트롤 %d종",
                        len(activity_by_compound), len(control_data))

            # compound_name 수동 override
            if compound_name and compound_name not in activity_by_compound and activity_by_compound:
                first_key = list(activity_by_compound.keys())[0]
                activity_by_compound[compound_name] = activity_by_compound.pop(first_key)
                logger.info("화합물명 override: %s → %s", first_key, compound_name)

            # ── 개별 kinase 시트에서 dose-response %Activity 추출 ──
            dose_response: dict = {}
            kinase_sheets = [s for s in sheets if s.lower() not in ("summary", "sheet1")]
            for sname in kinase_sheets:
                df_k        = pd.read_excel(input_path, sheet_name=sname, header=None)
                kinase_name = _parse_kinase_name(df_k)
                dr_data     = _parse_dose_response_from_sheet(df_k)
                if dr_data:
                    dose_response[kinase_name] = dr_data
                    logger.info("dose-response 파싱: %s → %d화합물, %d농도점",
                                sname, len(dr_data),
                                sum(len(v) for v in dr_data.values()))

            rows = _build_activity_rows(activity_by_compound, compound_id, smiles_value, conc_um, control_data,
                                        dose_response=dose_response)

    else:
        # Summary 없음 → 개별 kinase 시트에서 IC50 + dose-response fallback (control 없음)
        logger.warning("Summary 시트 없음 → 개별 시트에서 IC50 추출")
        ic50_by_compound: dict = {}
        dose_response: dict = {}
        kinase_sheets = [s for s in sheets if s.lower() not in ("summary", "sheet1")]
        for sname in kinase_sheets:
            df_k        = pd.read_excel(input_path, sheet_name=sname, header=None)
            kinase_name = _parse_kinase_name(df_k)
            ic50_vals   = _parse_ic50_from_sheet(df_k)
            dr_data     = _parse_dose_response_from_sheet(df_k)
            if dr_data:
                dose_response[kinase_name] = dr_data
            for cname_raw, val in ic50_vals.items():
                cname_key = compound_name or cname_raw
                if cname_key not in ic50_by_compound:
                    ic50_by_compound[cname_key] = {}
                ic50_by_compound[cname_key][kinase_name] = val
        rows = _build_ic50_rows(
            ic50_by_compound, compound_id, smiles_value,
            dose_response=dose_response,
        )

    df_out = pd.DataFrame(rows)
    logger.info(
        "Gachon 파싱 완료: %d행 생성",
        len(df_out),
    )
    return df_out

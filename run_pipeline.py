"""
K-MELLODDY STD 데이터 파이프라인 메인 실행 파일

사용법 (Gachon CRO 보고서 - SMILES 없이):
    python run_pipeline.py \
        --input data/input/Gachon_Report.xls \
        --format gachon \
        --mode ADMET \
        --skip-smiles \
        --compound-name SQ4 \
        --compound-id GU-SQ4-001 \
        --same-dir

사용법 (SMILES 시트 연결):
    python run_pipeline.py \
        --input data/input/Gachon_Report.xls \
        --smiles-sheet data/input/SQ-Click-GSK3b-SciRep2020-SMILES \
        --format gachon \
        --mode ADMET \
        --same-dir

옵션:
    --input           : 입력 파일 경로 (.xlsx / .xls / .csv)
    --format          : 입력 형식 — standard(기본) | gachon
    --mode            : 처리 모드 — ADMET(기본) | InVivoPK
    --output          : 출력 파일 경로 (기본: data/output/finalized_std_<mode>_<timestamp>.xlsx)
    --same-dir        : 출력 파일을 입력 파일과 같은 폴더에 저장
    --sheet           : 입력 Excel 시트명 (기본: 첫 번째 시트)
    --smiles          : 원본 SMILES 컬럼명 (기본: SMILES)
    --skip-smiles     : SMILES 표준화 단계 건너뜀
    --smiles-value    : SMILES 수동 입력 (--skip-smiles와 함께 사용)
    --smiles-sheet    : SMILES 매핑용 폴더 또는 CSV/Excel 경로
                        폴더 지정 시 그 안의 CSV 파일들을 자동으로 합쳐서 사용
                        SQ-Numbering-KMH.csv(SQ↔KMH 번역표)가 있으면 SQ명도 자동 매핑
    --smiles-sheet-name : smiles-sheet가 Excel일 때 시트명
    --compound-name   : 화합물명 수동 지정 (gachon 형식에서 사용)
    --compound-id     : Chemical ID 수동 지정
    --no-dedup        : Parent SMILES 기준 ID 중복 통일 비활성화
"""

import argparse
import logging
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))

from config.pipeline_config import (
    ADMET_COLUMN_MAP,
    VIVOPK_COLUMN_MAP,
    SMILES_INPUT_COL,
    ID_COL,
    NAME_COL,
    DEDUP_BY_PARENT_SMILES,
    OUTPUT_DIR,
)
from steps import step0_gachon_parser as step0
from steps import step1_smiles_standardize as step1
from steps import step2_chemical_mapping as step2
from steps import step3_column_mapping as step3
from steps import step4_validation as step4
from steps import step5_excel_output as step5

# ── 로깅 설정 ─────────────────────────────────────────────────
LOG_DIR  = Path(__file__).parent / "logs"
LOG_FILE = LOG_DIR / "run_history.log"
LOG_DIR.mkdir(parents=True, exist_ok=True)

_log_fmt     = "%(asctime)s [%(levelname)s] %(name)s — %(message)s"
_log_datefmt = "%Y-%m-%d %H:%M:%S"

logging.basicConfig(
    level=logging.INFO,
    format=_log_fmt,
    datefmt=_log_datefmt,
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(LOG_FILE, encoding="utf-8"),
    ],
)
logger = logging.getLogger("pipeline")


def load_standard_input(input_path: Path, sheet=None) -> pd.DataFrame:
    """일반 형식 입력 파일 로드."""
    suffix = input_path.suffix.lower()
    if suffix in (".xlsx", ".xls"):
        df = pd.read_excel(input_path, sheet_name=sheet or 0, dtype=str)
    elif suffix == ".csv":
        df = pd.read_csv(input_path, dtype=str)
    else:
        raise ValueError(f"지원하지 않는 파일 형식: {suffix}")
    logger.info("입력 파일 로드: %s (%d행)", input_path.name, len(df))
    return df


def load_smiles_map(smiles_sheet: str, sheet_name: str = None) -> dict:
    """
    SMILES 매핑 딕셔너리 빌드.
    smiles_sheet: 폴더 경로 또는 CSV/Excel 파일 경로

    폴더 지정 시:
      - SQ-Numbering-KMH.csv (있으면) → SQ명 → KMH명 번역표 로드
      - KMH-1to18 CSV + KMH_19-to-43 CSV → KMH명 → SMILES
      - SQ명도 자동으로 KMH명을 거쳐 SMILES 매핑

    반환: {화합물명(대소문자 무관): SMILES_string}
    """
    import glob
    smiles_map: dict = {}   # {name_lower: smiles}
    sq_to_kmh:  dict = {}   # {sq_lower: kmh_lower}

    p = Path(smiles_sheet)

    def _ingest_df(df: pd.DataFrame):
        """DataFrame에서 (화합물명, SMILES) 추출 — 다양한 컬럼명 패턴 지원."""
        # 컬럼명 정규화
        df.columns = [str(c).strip() for c in df.columns]

        # SMILES 컬럼 찾기
        smi_col = None
        for c in df.columns:
            if c.lower() in ("smiles", "smile", "smiles_structure_parent",
                             "smiles_parent", "structure"):
                smi_col = c
                break

        # ID 컬럼 찾기 (우선순위 순)
        id_col = None
        id_priorities = (
            "sample_code", "final id", "final_id",
            "compound id", "compound_id", "compound name", "compound_name",
            "compound", "chemical name", "chemical_name",
            "id", "kmh", "name",
        )
        col_lower = {c.lower(): c for c in df.columns}
        for key in id_priorities:
            if key in col_lower:
                id_col = col_lower[key]
                break
        if id_col is None:
            id_col = df.columns[0]
        if smi_col is None:
            return

        for _, row in df.iterrows():
            name = str(row[id_col]).strip()
            smi  = str(row[smi_col]).strip()
            if (name and smi
                    and name.lower() not in ("nan", "", "compound", "name", "id")
                    and smi.lower() not in ("nan", "", "smiles", "not available",
                                            "mixture", "n/a")):
                smiles_map[name.lower()] = smi

    def _ingest_excel_all_sheets(xlsx_path):
        """Excel 파일의 모든 시트를 순회하며 SMILES 로드."""
        try:
            xl = pd.ExcelFile(xlsx_path)
            for sname in xl.sheet_names:
                try:
                    df = pd.read_excel(xlsx_path, sheet_name=sname, dtype=str)
                    _ingest_df(df)
                except Exception:
                    pass
        except Exception:
            pass

    if p.is_dir():
        # ── CSV 파일 처리 ────────────────────────────────────
        for csv_path in sorted(p.glob("*.csv")):
            try:
                df = pd.read_csv(csv_path, dtype=str, encoding="utf-8-sig")
            except Exception:
                try:
                    df = pd.read_csv(csv_path, dtype=str, encoding="cp949")
                except Exception:
                    continue
            df.columns = [str(c).strip() for c in df.columns]
            fname = csv_path.name.lower()

            # SQ-Numbering-KMH.csv → sq↔kmh 번역표
            if "numbering" in fname or ("sq" in fname and "kmh" in fname):
                cols = list(df.columns)
                kmh_col = next((c for c in cols if "final" in c.lower() or "kmh" in c.lower()), cols[0])
                sq_col  = next((c for c in cols if "sample" in c.lower() or "sq" in c.lower()), cols[1] if len(cols) > 1 else cols[0])
                for _, row in df.iterrows():
                    kmh = str(row[kmh_col]).strip()
                    sq  = str(row[sq_col]).strip()
                    if kmh and sq and kmh.lower() not in ("nan","") and sq.lower() not in ("nan",""):
                        sq_to_kmh[sq.lower()] = kmh.lower()
            else:
                _ingest_df(df)

        # ── Excel 파일 처리 (.xlsx, .xls) ───────────────────
        for xlsx_path in sorted(p.glob("*.xlsx")) + sorted(p.glob("*.xls")):
            _ingest_excel_all_sheets(xlsx_path)

        # ── 하위 폴더의 Excel 파일도 처리 ───────────────────
        for sub_xlsx in sorted(p.rglob("*.xlsx")) + sorted(p.rglob("*.xls")):
            if sub_xlsx.parent != p:   # 직접 하위 폴더
                _ingest_excel_all_sheets(sub_xlsx)

        logger.info("SMILES 맵 로드: %d개 화합물, SQ↔KMH 번역 %d건",
                    len(smiles_map), len(sq_to_kmh))
    elif p.suffix.lower() == ".csv":
        try:
            df = pd.read_csv(p, dtype=str, encoding="utf-8-sig")
        except Exception:
            df = pd.read_csv(p, dtype=str, encoding="cp949")
        _ingest_df(df)
    else:
        _ingest_excel_all_sheets(p)

    # SQ명을 KMH경유 SMILES로 확장
    for sq, kmh in sq_to_kmh.items():
        if kmh in smiles_map and sq not in smiles_map:
            smiles_map[sq] = smiles_map[kmh]

    return smiles_map


def apply_smiles_map(df: pd.DataFrame, smiles_map: dict) -> pd.DataFrame:
    """
    DataFrame의 Chemical Name(또는 화합물명) 기준으로 SMILES_Structure_Parent 채우기.
    이미 값이 있는 행은 덮어쓰지 않음.
    """
    name_col  = "Chemical Name"
    smiles_col = "SMILES_Structure_Parent"
    if name_col not in df.columns:
        return df
    if smiles_col not in df.columns:
        df[smiles_col] = ""

    filled = 0
    for idx, row in df.iterrows():
        current = str(df.at[idx, smiles_col]).strip()
        if current and current.lower() != "nan":
            continue  # 이미 값 있음 → 건너뜀
        chem_name = str(row[name_col]).strip()
        # 정확 매치 먼저
        smi = smiles_map.get(chem_name.lower())
        # 없으면 괄호 제거 후 매치 (예: "SQ-4(KMH-23)" → "SQ-4")
        if smi is None:
            import re as _re
            base_name = _re.sub(r"\s*\(.*?\)", "", chem_name).strip()
            if base_name != chem_name:
                smi = smiles_map.get(base_name.lower())
        # 없으면 부분 매치 (예: "SQ-4" → "SQ4" or "SQ 4")
        if smi is None:
            normalized = chem_name.lower().replace("-", "").replace(" ", "")
            smi = next(
                (v for k, v in smiles_map.items()
                 if k.replace("-", "").replace(" ", "") == normalized),
                None,
            )
        # 없으면 괄호 제거 후 부분 매치
        if smi is None and base_name != chem_name:
            norm_base = base_name.lower().replace("-", "").replace(" ", "")
            smi = next(
                (v for k, v in smiles_map.items()
                 if k.replace("-", "").replace(" ", "") == norm_base),
                None,
            )
        if smi:
            df.at[idx, smiles_col] = smi
            filled += 1

    logger.info("SMILES 매핑: %d/%d행 채움", filled, len(df))
    return df


def run_pipeline(
    input_path:    Path,
    output_path:   Path,
    fmt:           str  = "standard",
    mode:          str  = "ADMET",
    sheet:         str  = None,
    smiles_col:    str  = None,
    skip_smiles:   bool = False,
    smiles_value:  str  = None,
    smiles_sheet:  str  = None,
    smiles_sheet_name: str = None,
    compound_name: str  = None,
    compound_id:   str  = None,
    dedup:         bool = True,
) -> dict:

    logger.info("=" * 60)
    logger.info("K-MELLODDY STD 파이프라인 시작 [mode=%s, format=%s]", mode, fmt)
    if skip_smiles:
        logger.info("  ※ SMILES 표준화 건너뜀 (--skip-smiles)")
    logger.info("=" * 60)

    # ── Step 0: 입력 파싱 ────────────────────────────────────
    if fmt == "gachon":
        logger.info("▶ Step 0: Gachon CRO 보고서 파싱")
        df = step0.run(
            input_path,
            compound_name=compound_name,
            compound_id=compound_id,
            smiles_value=smiles_value,
            sheet=sheet,
        )
        skip_smiles = True   # gachon 형식은 항상 SMILES 단계 건너뜀
    else:
        df = load_standard_input(input_path, sheet)
        # smiles_value 수동 입력 처리
        if smiles_value and (smiles_col or SMILES_INPUT_COL) not in df.columns:
            df[SMILES_INPUT_COL] = smiles_value

    # ── Step 0.5: SMILES 시트 매핑 (옵션) ───────────────────
    if smiles_sheet:
        logger.info("▶ Step 0.5: SMILES 시트 매핑 (%s)", smiles_sheet)
        smiles_map = load_smiles_map(smiles_sheet, sheet_name=smiles_sheet_name)
        df = apply_smiles_map(df, smiles_map)

    # ── Step 1: SMILES 표준화 ────────────────────────────────
    logger.info("▶ Step 1: SMILES 표준화%s", " [건너뜀]" if skip_smiles else "")
    smiles_input = smiles_col or SMILES_INPUT_COL
    df = step1.run(df, smiles_col=smiles_input, skip=skip_smiles)

    # ── Step 2: Chemical ID/Name 매핑 ────────────────────────
    logger.info("▶ Step 2: Chemical ID/Name 매핑")
    df = step2.run(
        df,
        id_col=ID_COL,
        name_col=NAME_COL,
        dedup_by_parent_smiles=(dedup and not skip_smiles),
    )

    # ── Step 3: 컬럼 매핑 + 포맷 변환 ───────────────────────
    logger.info("▶ Step 3: 컬럼 매핑 및 값 포맷 변환")
    col_map = ADMET_COLUMN_MAP if mode == "ADMET" else VIVOPK_COLUMN_MAP
    df = step3.run(df, column_map=col_map, mode=mode)

    # ── Step 4: 유효성 검사 ──────────────────────────────────
    logger.info("▶ Step 4: 유효성 검사")
    valid_df, invalid_df = step4.run(df, mode=mode)

    # ── Step 5: Excel 출력 ───────────────────────────────────
    logger.info("▶ Step 5: Finalized STD Excel 출력")
    output_file = step5.run(
        valid_df=valid_df,
        invalid_df=invalid_df,
        output_path=output_path,
        mode=mode,
        sheet_name="Data",
    )

    # ── 요약 ─────────────────────────────────────────────────
    logger.info("=" * 60)
    logger.info("파이프라인 완료")
    logger.info("  전체  : %d건", len(df))
    logger.info("  유효  : %d건 → Data 시트", len(valid_df))
    logger.info("  오류  : %d건 → _ERROR 시트", len(invalid_df))
    logger.info("  출력  : %s", output_file)

    if skip_smiles and not smiles_value and not smiles_sheet:
        logger.info("=" * 60)
        logger.info("  ⚠️  SMILES 미입력 상태입니다.")
        logger.info("  SMILES 확인 후 출력 파일에 직접 기입하거나")
        logger.info("  --smiles-value 또는 --smiles-sheet 옵션으로 재실행하세요.")

    logger.info("=" * 60)

    return {
        "output_path": output_file,
        "total":   len(df),
        "valid":   len(valid_df),
        "invalid": len(invalid_df),
    }


def main():
    parser = argparse.ArgumentParser(
        description="K-MELLODDY STD 데이터 표준화 파이프라인",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--input",            required=True,  help="입력 파일 경로")
    parser.add_argument("--format",           default="standard", choices=["standard", "gachon"],
                        help="입력 형식 (기본: standard)")
    parser.add_argument("--mode",             default="ADMET", choices=["ADMET", "InVivoPK"],
                        help="처리 모드 (기본: ADMET)")
    parser.add_argument("--output",           default=None,   help="출력 파일 경로")
    parser.add_argument("--same-dir",         action="store_true",
                        help="출력 파일을 입력 파일과 같은 폴더에 저장")
    parser.add_argument("--sheet",            default=None,   help="입력 Excel 시트명")
    parser.add_argument("--smiles",           default=None,   help="SMILES 컬럼명")
    parser.add_argument("--skip-smiles",      action="store_true",
                        help="SMILES 표준화 단계 건너뜀")
    parser.add_argument("--smiles-value",     default=None,   help="SMILES 문자열 직접 입력")
    parser.add_argument("--smiles-sheet",     default=None,
                        help="SMILES 매핑용 폴더 또는 CSV/Excel 경로 (Chemical Name 기준 자동 매핑)")
    parser.add_argument("--smiles-sheet-name", default=None,
                        help="--smiles-sheet가 Excel일 때 시트명")
    parser.add_argument("--compound-name",    default=None,   help="화합물명 수동 지정")
    parser.add_argument("--compound-id",      default=None,   help="Chemical ID 수동 지정")
    parser.add_argument("--no-dedup",         action="store_true",
                        help="Parent SMILES 기준 ID 중복 통일 비활성화")
    args = parser.parse_args()

    input_path = Path(args.input)
    if not input_path.exists():
        logger.error("입력 파일 없음: %s", input_path)
        sys.exit(1)

    # 출력 경로 결정: --output > --same-dir > 기본(data/output/)
    if args.output:
        output_path = Path(args.output)
    elif args.same_dir:
        ts   = datetime.now().strftime("%Y%m%d_%H%M%S")
        stem = input_path.stem
        output_path = input_path.parent / f"STD_{stem}_{ts}.xlsx"
    else:
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        output_path = Path(OUTPUT_DIR) / f"finalized_std_{args.mode}_{ts}.xlsx"

    # --smiles-sheet 옵션: SMILES 매핑 시 skip_smiles 자동 활성화
    if args.smiles_sheet and not args.skip_smiles:
        args.skip_smiles = True

    run_pipeline(
        input_path=input_path,
        output_path=output_path,
        fmt=args.format,
        mode=args.mode,
        sheet=args.sheet,
        smiles_col=args.smiles,
        skip_smiles=args.skip_smiles,
        smiles_value=args.smiles_value,
        smiles_sheet=args.smiles_sheet,
        smiles_sheet_name=args.smiles_sheet_name,
        compound_name=args.compound_name,
        compound_id=args.compound_id,
        dedup=not args.no_dedup,
    )


if __name__ == "__main__":
    main()

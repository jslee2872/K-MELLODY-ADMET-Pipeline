# steps/step2_chemical_mapping.py
"""
Step 2: Chemical ID / Name 매핑
- ID 없으면 자동 생성
- Parent SMILES 기준 중복 ID 통일
"""

import logging
import pandas as pd

logger = logging.getLogger("pipeline.step2")


def run(
    df: pd.DataFrame,
    id_col:   str  = "Chemical ID",
    name_col: str  = "Chemical Name",
    dedup_by_parent_smiles: bool = True,
) -> pd.DataFrame:

    # ── Chemical ID 없으면 자동 생성 ─────────────────────────
    if id_col not in df.columns or df[id_col].isna().all():
        logger.info("Chemical ID 없음 → 자동 생성")
        df[id_col] = [f"CPD-{i+1:04d}" for i in range(len(df))]
    else:
        df[id_col] = df[id_col].fillna("").astype(str)
        missing = df[id_col] == ""
        if missing.any():
            max_num = df[id_col].str.extract(r"(\d+)")[0].dropna().astype(int)
            start   = (max_num.max() + 1) if not max_num.empty else 1
            new_ids = [f"CPD-{start+i:04d}" for i in range(missing.sum())]
            df.loc[missing, id_col] = new_ids
            logger.info("ID 없는 행 %d건 → 자동 생성", missing.sum())

    # ── Chemical Name 없으면 ID로 채움 ───────────────────────
    if name_col not in df.columns:
        df[name_col] = df[id_col]
    else:
        df[name_col] = df[name_col].fillna(df[id_col]).astype(str)

    # ── Parent SMILES 기준 ID 중복 통일 ──────────────────────
    if dedup_by_parent_smiles and "SMILES_Structure_Parent" in df.columns:
        smi_col = "SMILES_Structure_Parent"
        valid   = df[smi_col].str.strip() != ""
        if valid.any():
            smi_to_id = (
                df[valid]
                .drop_duplicates(subset=[smi_col])
                .set_index(smi_col)[id_col]
            )
            df.loc[valid, id_col] = df.loc[valid, smi_col].map(smi_to_id)
            logger.info("Parent SMILES 기준 ID 중복 통일 완료")

    logger.info("Chemical 매핑 완료: %d건", len(df))
    return df

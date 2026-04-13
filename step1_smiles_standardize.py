# steps/step1_smiles_standardize.py
"""
Step 1: SMILES 표준화
- Parent SMILES 추출 (Salt stripping)
- Canonical SMILES 변환
- --skip-smiles 옵션 시 이 단계를 bypass
"""

import logging
import pandas as pd

logger = logging.getLogger("pipeline.step1")

RDKIT_AVAILABLE = False
try:
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDKIT_AVAILABLE = True
except ImportError:
    logger.warning("RDKit 미설치 → SMILES 표준화 비활성화 (--skip-smiles 권장)")


def _standardize_smiles(smi: str) -> tuple[str, str]:
    """
    SMILES 표준화 → (parent_smiles, salt_smiles) 반환.
    실패 시 (원본, "") 반환.
    """
    if not RDKIT_AVAILABLE:
        return smi, ""
    try:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return "", ""

        # Salt stripping → Parent
        remover   = rdMolStandardize.LargestFragmentChooser()
        parent    = remover.choose(mol)
        parent_smi = Chem.MolToSmiles(parent, canonical=True)

        # Original (full) as salt
        full_smi = Chem.MolToSmiles(mol, canonical=True)
        salt_smi = full_smi if full_smi != parent_smi else ""

        return parent_smi, salt_smi
    except Exception as e:
        logger.debug("SMILES 표준화 실패 (%s): %s", smi, e)
        return smi, ""


def run(
    df: pd.DataFrame,
    smiles_col: str = "SMILES",
    skip: bool = False,
) -> pd.DataFrame:
    """
    Args:
        df        : 입력 DataFrame
        smiles_col: SMILES 컬럼명
        skip      : True면 이 단계 전체 건너뜀
    """
    if skip:
        logger.info("SMILES 표준화 건너뜀 (--skip-smiles)")
        # 필요한 컬럼이 없으면 공란으로 생성
        if "SMILES_Structure_Parent" not in df.columns:
            df["SMILES_Structure_Parent"] = ""
        if "SMILES_Salt" not in df.columns:
            df["SMILES_Salt"] = ""
        return df

    # SMILES 컬럼 존재 여부 확인
    if smiles_col not in df.columns:
        raise KeyError(
            f"입력 데이터에 '{smiles_col}' 컬럼이 없습니다.\n"
            f"  현재 컬럼: {list(df.columns)}\n"
            f"  해결방법1: --smiles 옵션으로 컬럼명 지정\n"
            f"  해결방법2: --skip-smiles 옵션으로 이 단계 건너뜀"
        )

    if not RDKIT_AVAILABLE:
        logger.warning("RDKit 없음 → SMILES 원본값 그대로 사용")
        df["SMILES_Structure_Parent"] = df[smiles_col].fillna("")
        df["SMILES_Salt"] = ""
        return df

    logger.info("SMILES 표준화 시작: %d건", len(df))
    parents, salts, errors = [], [], []

    for smi in df[smiles_col].fillna(""):
        if not smi.strip():
            parents.append("")
            salts.append("")
            errors.append("empty")
            continue
        p, s = _standardize_smiles(smi)
        parents.append(p)
        salts.append(s)
        errors.append("" if p else "invalid")

    df["SMILES_Structure_Parent"] = parents
    df["SMILES_Salt"]             = salts
    df["_smiles_error"]           = errors

    n_invalid = sum(1 for e in errors if e)
    if n_invalid:
        logger.warning("SMILES 변환 실패: %d건", n_invalid)
    logger.info("SMILES 표준화 완료: %d건 성공", len(df) - n_invalid)
    return df

# K-MELLODY ADMET Data Standardization Pipeline

ADMET/InVivoPK raw data를 K-MELLODDY federated learning platform 제출 형식으로 자동 변환하는 파이프라인.
> 참고: 연구실 원본 보고서의 컬럼명을 담은 `config/pipeline_config.py`는
> 과제 데이터와 직접 연결되어 포함하지 않았습니다. 파이프라인 구조와
> K-MELLODDY 표준 컬럼 정의(`step3_column_mapping.py`의 `STD_COLUMNS`)는
> 모두 공개되어 있습니다.
---

## Pipeline Structure

| Step | File | Description |
|------|------|-------------|
| 0 | `step0_gachon_parser.py` | CRO 보고서 파싱 |
| 1 | `step1_smiles_standardize.py` | SMILES 표준화 (RDKit) |
| 2 | `step2_chemical_mapping.py` | Chemical ID/Name 매핑 |
| 3 | `step3_column_mapping.py` | K-MELLODDY STD 컬럼 변환 |
| 4 | `step4_validation.py` | 유효성 검사 |
| 5 | `step5_excel_output.py` | STD Excel 출력 |

---

## Installation

```bash
pip install pandas openpyxl xlrd
# SMILES 표준화까지 원할 경우 추가
pip install rdkit-pypi
```

---

## Usage

### 기본 구조
```bash
python run_pipeline.py [옵션들]
```

### 케이스별 실행 명령어

**① CRO 보고서 (SMILES 없을 때)**
```bash
python run_pipeline.py \
  --input data/input/Gachon_Report.xls \
  --format gachon \
  --mode ADMET \
  --skip-smiles \
  --compound-name SQ4 \
  --compound-id "GU-SQ4-001"
```

**② SMILES 확보 후 재실행**
```bash
python run_pipeline.py \
  --input data/input/Gachon_Report.xls \
  --format gachon \
  --mode ADMET \
  --smiles-value "CC1=CC=CC=C1..."
```

**③ 일반 Raw 데이터 (xlsx/csv)**
```bash
python run_pipeline.py \
  --input data/input/raw_data.xlsx \
  --mode ADMET \
  --smiles SMILES컬럼명
```

**④ In vivo PK 데이터**
```bash
python run_pipeline.py \
  --input data/input/pk_data.xlsx \
  --mode InVivoPK \
  --skip-smiles
```

---

## Options

| 옵션 | 기본값 | 설명 |
|------|--------|------|
| `--input` | 필수 | 입력 파일 경로 |
| `--format` | standard | `standard` 또는 `gachon` |
| `--mode` | ADMET | `ADMET` 또는 `InVivoPK` |
| `--output` | 자동생성 | 출력 파일 경로 |
| `--sheet` | 첫번째 시트 | 입력 Excel 시트명 |
| `--smiles` | SMILES | 원본 SMILES 컬럼명 |
| `--skip-smiles` | False | SMILES 단계 건너뜀 |
| `--smiles-value` | 없음 | SMILES 직접 입력 |
| `--compound-name` | 없음 | 화합물명 수동 지정 |
| `--compound-id` | 없음 | Chemical ID 수동 지정 |
| `--no-dedup` | False | ID 중복통일 비활성화 |

---

## Output

| 시트 | 내용 |
|------|------|
| `Data` | 유효 데이터 (K-MELLODDY 제출용) |
| `_ERROR` | 오류 데이터 (원인 컬럼 포함) |

출력 파일명: `finalized_std_ADMET_<timestamp>.xlsx`

# ------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------
from pathlib import Path

BED_FILE = "data/test_data.bed"
CHAIN_FILE = "data/hg19ToHg38.over.chain.gz"
OUTDIR = Path("outputs")
OUTDIR.mkdir(exist_ok=True)

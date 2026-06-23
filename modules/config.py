# ------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------
from pathlib import Path

BED_FILE = "data/CytoSure_Legacy_GRCh37_350.bed"
CHAIN_FILE = "data/hg19ToHg38.over.chain.gz"
OUTDIR = Path("outputs")
OUTDIR.mkdir(exist_ok=True)

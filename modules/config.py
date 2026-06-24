# ------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------
from pathlib import Path

ORIGINAL_CSV = "/data/dev/beckys/beckys/liftover/data/CytoSure_Legacy_Data_Import(in).csv"
ORIGINAL_BED = "data/CytoSure_Legacy_GRCh37_full.bed"

CHAIN_FILE = "data/hg19ToHg38.over.chain.gz"
OUTDIR = Path("outputs")
OUTDIR.mkdir(exist_ok=True)



# ------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------
from pathlib import Path

#for pre_parser
ORIGINAL_CSV = "/data/dev/beckys/beckys/liftover/data/CytoSure_Legacy_Data_Import(in).csv"
ORIGINAL_BED = "data/CytoSure_Legacy_GRCh37_full.bed"

#for ucsc_liftover 
CHAIN_FILE = "data/hg19ToHg38.over.chain.gz"
OUTDIR = Path("outputs")
OUTDIR.mkdir(exist_ok=True)

GRCh37_BED = "data/CytoSure_Legacy_GRCh37_ucsc.bed"
NCBI36_BED = "data/CytoSure_Legacy_NCBI36_ucsc.bed"

#for post_parser
MAPPED_BED     = "outputs/ucsc_lifted.bed"       # UCSC liftOver "mapped" output
UNMAPPED_BED   = "outputs/ucsc_unmapped.bed"     # UCSC liftOver "unmapped" output
OUTPUT_FILE    = "outputs/merged_lifted.bed"    # where to write the final merged output
REMOVED_VARIANTS = "outputs/unammped_rows.txt"
ORIGINAL_ID_COL = "UniqueID"

BED_COLS = ["chrom", "start", "end", "UniqueID"]  # extend if your BED has more columns
INPUT_COLS = ["chrNum", "startpos", "endpos", "sampleID", "sampleName", "arrayType", "changeType", "copyNumber", "assessment", "logRatio_raw", "copyNumber", "sample_sex", "buildId", "UniqueID"]  # extend if your BED has more columns
INVALID_REASON  = "Removed before liftover - start coordinate greater than end coordinate"


# ------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------
from pathlib import Path

#for pre_parser
ORIGINAL_CSV = "/data/dev/beckys/beckys/liftover/data/CytoSure_Legacy_Data_Import(in).csv"
ORIGINAL_BED = "data/CytoSure_Legacy_full.bed"

#for ucsc_liftover 
CHAIN_FILE_36 = "data/hg18ToHg38.over.chain.gz"
CHAIN_FILE_37 = "data/hg19ToHg38.over.chain.gz"

OUTDIR = Path("outputs")
OUTDIR.mkdir(exist_ok=True)

GRCh37_BED = "data/CytoSure_Legacy_GRCh37_ucsc.bed" 
NCBI36_BED = "data/CytoSure_Legacy_NCBI36_ucsc.bed"

#for post_parser
MAPPED_BED_36     = "outputs/ucsc_lifted_ncbi_36.bed"       # UCSC liftOver 36 "mapped" output
UNMAPPED_BED_36  = "outputs/ucsc_unmapped_ncbi_36.bed"      # UCSC liftOver 36 "unmapped" output

MAPPED_BED_37     = "outputs/ucsc_lifted_grch_37.bed"       # UCSC liftOver 37 "mapped" output
UNMAPPED_BED_37  = "outputs/ucsc_unmapped_grch_37.bed"    # UCSC liftOver 37 "unmapped" output

OUTPUT_FILE    = "outputs/merged_lifted.bed"    # where to write the final merged output
REMOVED_VARIANTS = "outputs/unammped_rows.txt"
ORIGINAL_ID_COL = "UniqueID"
BUILD_36_VALUE = "NCBI36"
BUILD_COL  = "buildId"

BED_COLS = ["chrom", "start", "end", "UniqueID"]  
INPUT_COLS = ["chrNum", "startpos", "endpos", "sampleID", "sampleName", "arrayType", "changeType", "copyNumber", "assessment", "logRatio_raw", "copyNumber", "sample_sex", "buildId", "UniqueID"]  # extend if your BED has more columns
INVALID_REASON  = "Removed before liftover - start coordinate greater than end coordinate"


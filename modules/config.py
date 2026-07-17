# ------------------------------------------------------------------
# CONFIG
# ------------------------------------------------------------------
from pathlib import Path

##################
# For pre_parser #
##################

# Set the path to the CSV file. 
ORIGINAL_CSV = "/data/dev/beckys/beckys/liftover/data/CytoSure_Legacy_Data_Import(in).csv" #EDIT BEFORE USE

#create a data directory if it doesn't already exist for the bed files to go into. 
OUTDIR_BED = Path("data")
OUTDIR_BED.mkdir(exist_ok=True)

# Output full CSV BED files 
ORIGINAL_BED = "CytoSure_Legacy_full.bed"

# Output split CSV by genome build for UCSC liftover
GRCh37_BED = "CytoSure_Legacy_GRCh37_ucsc.bed" 
NCBI36_BED = "CytoSure_Legacy_NCBI36_ucsc.bed"

#####################
# For ucsc_liftover #
#####################

# paths to chain files for liftover 
CHAIN_FILE_36 = "data/hg18ToHg38.over.chain.gz" #EDIT BEFORE USE
CHAIN_FILE_37 = "data/hg19ToHg38.over.chain.gz" #EDIT BEFORE USE

# Set path for output of files 
OUTDIR = Path("outputs")
OUTDIR.mkdir(exist_ok=True)

# Set names for the liftover bed files (output from UCSC liftover)
MAPPED_BED_36     = "ucsc_lifted_ncbi_36_80.bed"       
UNMAPPED_BED_36  = "ucsc_unmapped_ncbi_36_80.bed"      

MAPPED_BED_37     = "ucsc_lifted_grch_37_80.bed"       
UNMAPPED_BED_37  = "ucsc_unmapped_grch_37_80.bed"    

###################
# For post_parser #
###################

OUTPUT_FILE    = "merged_lifted.csv"
UNSUCCESSFUL = "unsuccessful_liftover.csv"
REMOVED_VARIANTS = "unmapped_rows.txt" #variants that are removed due to start coord > end coord

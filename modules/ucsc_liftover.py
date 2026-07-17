"""
For UCSC liftover I need a Conda env.

Run the following commands:
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh

chain file for GRCh36:
wget
https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz

chain file for GRCh37:
wget
https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
"""

# ------------------------------------------------------------------
# UCSC LIFTOVER
# ------------------------------------------------------------------

import subprocess
from modules import config
import logging
import os


# Set up logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('pipeline.log'),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)


# For lifting NCBI36 or GRCH37 to GRCh38
def run_ucsc(bed_file: str, genome_build):
    """
    This function takes a BED4 file and the genome bnuild (int of 36  or 37)
    and builds and runs the UCSC liftover tool command. 
    This function outputs a file of mapped and unmapped coordinates
    """
    if genome_build == 36:

        lifted = config.OUTDIR / config.MAPPED_BED_36
        unmapped = config.OUTDIR / config.UNMAPPED_BED_36

        cmd = [
            "liftOver",
            bed_file,
            config.CHAIN_FILE_36,
            str(lifted),
            str(unmapped),
            "-bedPlus=3",
            "-minMatch=0.80"
        ]

        logging.info(f"UCSC liftover command for build GRCh36 to GRCh38:"
                     f"{cmd}")

    if genome_build == 37:

        lifted = config.OUTDIR / config.MAPPED_BED_37
        unmapped = config.OUTDIR / config.UNMAPPED_BED_37

        cmd = [
            "liftOver",
            bed_file,
            config.CHAIN_FILE_37,
            str(lifted),
            str(unmapped),
            "-bedPlus=3",
            "-minMatch=0.80"
        ]

        logging.info(f"UCSC liftover command for build GRCh37 to GRCh38:"
                     f"{cmd}")

    subprocess.run(cmd, check=True)
    logging.info(f"Liftover complete."
                 "\nMapped file:"
                 f"{lifted}\nUnmapped file: {unmapped}")

    return lifted, unmapped


# Test the function
if __name__ == '__main__':
    run_ucsc(os.path.join(config.OUTDIR_BED / config.NCBI36_BED), 36)
    run_ucsc(os.path.join(config.OUTDIR_BED / config.GRCh37_BED), 37)

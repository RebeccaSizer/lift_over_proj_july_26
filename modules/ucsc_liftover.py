"""
For UCSC liftover I need a Conda env. 

Run the following commands:
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh

"""

# ------------------------------------------------------------------
# UCSC LIFTOVER
# ------------------------------------------------------------------

import subprocess
from modules import config

GRCh37_BED = "data/CytoSure_Legacy_GRCh37_ucsc.bed"
NCBI36_BED = "data/CytoSure_Legacy_NCBI36_ucsc.bed"


def run_ucsc(bed_file: str):

    lifted = config.OUTDIR / "ucsc_lifted.bed"
    unmapped = config.OUTDIR / "ucsc_unmapped.bed"

    cmd = [
        "liftOver",
        bed_file,
        config.CHAIN_FILE,
        str(lifted),
        str(unmapped),
        "-bedPlus=3",
        "-minMatch=0.95"
    ]

    subprocess.run(cmd, check=True)

    return lifted, unmapped

#test the function
if __name__=='__main__':
    run_ucsc(GRCh37_BED)
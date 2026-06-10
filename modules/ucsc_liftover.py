# ------------------------------------------------------------------
# UCSC LIFTOVER
# ------------------------------------------------------------------

import subprocess
from modules import config


def run_ucsc():

    lifted = config.OUTDIR / "ucsc_lifted.bed"
    unmapped = config.OUTDIR / "ucsc_unmapped.bed"

    cmd = [
        "liftOver",
        config.BED_FILE,
        config.CHAIN_FILE,
        str(lifted),
        str(unmapped)
    ]

    subprocess.run(cmd, check=True)

    return lifted, unmapped

#test the function
if __name__=='__main__':
    run_ucsc()
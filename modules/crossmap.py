# ------------------------------------------------------------------
# CROSSMAP
# ------------------------------------------------------------------
import subprocess
from modules import config

def run_crossmap():

    output = config.OUTDIR / "crossmap_lifted_bed.bed"

    cmd = [
        "CrossMap",
        "bed",
        config.CHAIN_FILE,
        config.BED_FILE,
        str(output)
    ]

    subprocess.run(cmd, check=True)

    return output

#test the function
if __name__=='__main__':
    run_crossmap()
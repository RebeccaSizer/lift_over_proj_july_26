# ------------------------------------------------------------------
# CROSSMAP BED
# ------------------------------------------------------------------
import subprocess
from modules import config

def run_crossmap_bed():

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


# ------------------------------------------------------------------
# CROSSMAP REGION
# ------------------------------------------------------------------
import subprocess
from modules import config

def run_crossmap_region():

    output = config.OUTDIR / "crossmap_lifted_bed_350.bed"

    cmd = [
        "CrossMap",
        "region",
        config.CHAIN_FILE,
        config.BED_FILE,
        str(output),
        "-r",
        "0.95"
    ]

    subprocess.run(cmd, check=True)

    return output


#test the function
if __name__=='__main__':
    run_crossmap_region()


"""
cmd = [
        "CrossMap",
        "region",
        config.CHAIN_FILE,
        config.BED_FILE,
        str(output),
        "-r", 
        "0.95"
    ]
"""
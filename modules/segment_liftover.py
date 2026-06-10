# ------------------------------------------------------------------
# SEGMENT_LIFTOVER
# ------------------------------------------------------------------
import subprocess
from modules import config
from distutils.dir_util import copy_tree

"""
NOTES:
segment_liftover requires the following:

from distutils.dir_util import copy_tree

This is not available on python 3.12

Use conda? 
"""

def run_segment_liftover():

    output_dir = config.OUTDIR / "segment_liftover"

    cmd = [
        "segment_liftover",
        "-i", config.BED_FILE,
        "-o", str(output_dir),
        "-c", config.CHAIN_FILE
    ]

    subprocess.run(cmd, check=True)

    return output_dir

#test the function
if __name__=='__main__':
    run_segment_liftover()
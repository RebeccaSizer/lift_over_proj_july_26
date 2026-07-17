# import functions
import os
from modules import config
from modules.pre_parser import main_pre
from modules.ucsc_liftover import run_ucsc
from modules.post_parser import main_post

# string together
def run_ucsc_liftover():
    main_pre()
    run_ucsc(os.path.join(config.OUTDIR_BED, config.NCBI36_BED), 36)
    run_ucsc(os.path.join(config.OUTDIR_BED, config.GRCh37_BED), 37)
    main_post()


if __name__ == "__main__":
    run_ucsc_liftover()
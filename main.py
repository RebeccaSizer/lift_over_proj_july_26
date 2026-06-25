#import functions 
from modules import config
from modules.pre_parser import main_pre
from modules.ucsc_liftover import run_ucsc
from modules.post_parser import main_post

#string together 
main_pre()
run_ucsc(config.GRCh37_BED)
main_post()

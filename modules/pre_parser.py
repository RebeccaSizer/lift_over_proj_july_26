import logging
import pandas as pd
import os
from modules import config

output_dir = "/data/dev/beckys/beckys/liftover/data/"

#set up logging 
#Logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('pipeline.log'),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)

#load the legacy data as a df

def load_csv(path_to_csv):
    """
    This function loads a CSV file into a pandas DataFrame, reorders the columns to ensure that chromosome, 
    start, and end coordinates are at the beginning, creates a unique identifier for each sample, adjusts 
    the start position for BED file compatibility, and converts chromosome numbers to the appropriate format.
    """
    try:

        df = pd.read_csv(path_to_csv)
        logging.info(f"Loading file: {path_to_csv} with {len(df)} rows and {len(df.columns)} columns")

        #reorder the columns so that the chr, start and end, coordinates are at the start. this is needed so that the liftover tools work correctly. 
        df_bed = df[["chrNum", "startpos", "endpos", "sampleID", "sampleName", "arrayType", "changeType", "copyNumber", "assessment", "logRatio_raw", "copyNumber", "sample_sex", "buildId"]].copy()

        #create a uniqueID for each sample so that all can be tracked
        # Sanitise each component before joining to prevent tab/whitespace splitting the field
        df_bed["UniqueID"] = (
            df_bed["sampleID"].astype(str).str.strip().str.replace(r'\s+', '_', regex=True)
            + "_"
            + df_bed["startpos"].astype(str).str.strip()
            + "_"
            + df_bed["endpos"].astype(str).str.strip()
        )

        #alter the start by one pos as bed files are 0-based but regions are 1-based 
        df_bed["startpos"] = df_bed["startpos"] - 1

        #convert chr numbers (1 to chr1)
        df_bed['chrNum'] = 'chr' + df['chrNum'].astype(str)

        return df_bed
    
    except Exception as e:
        logging.error(f"Error loading file: {path_to_csv}. Error: {e}")
        raise   

def check_start_end(df): 
    
    valid_indicies = []

    #check that the start and end positions are correct 
    with open('outputs/unammped_rows.txt', 'w') as f:
        f.write("Rows with start position greater than or equal to end position:\n")

        for index, row in df.iterrows():
            if row['startpos'] >= row['endpos']:
                logging.warning(f"Row {index} has start position greater than or equal to end position: start={row['startpos']}, end={row['endpos']}")
                f.write(f"{row.to_dict()}\n")

            else:
                valid_indicies.append(index)
    
      # Append valid rows to df_valid
    df_valid = df.loc[valid_indicies]

    return df_valid

def validate_row(df):
    row_count = len(df.columns)  # Get the number of columns in the first row

    for index, row in df.iterrows():
        if len(row) != row_count:
            logging.warning(f"Row {index} has a different number of columns than expected: {len(row)} vs {row_count}")



#save the necessary files for liftover
def main_pre():
    df_bed_full = load_csv(config.ORIGINAL_CSV)
    validate_row(df_bed_full)
    df_valid_for_ucsc = check_start_end(df_bed_full)

    #split df by build 
    df_NCBI36_bed_ucsc = df_valid_for_ucsc[df_valid_for_ucsc["buildId"] == "NCBI36"]
    df_GRCh37_bed_ucsc = df_valid_for_ucsc[df_valid_for_ucsc["buildId"] == "GRCh37"]

    df_NCBI36_bed_full = df_bed_full[df_bed_full["buildId"] == "NCBI36"]
    df_GRCh37_bed_full = df_bed_full[df_bed_full["buildId"] == "GRCh37"]

    #save the two dataframes  as bed files for liftover with tools (4 cols) 
    df_NCBI36_bed_ucsc[[ "chrNum", "startpos", "endpos", "UniqueID" ]].to_csv(
        os.path.join(output_dir, "CytoSure_Legacy_NCBI36_ucsc.bed"),
        sep="\t",
        header=False,
        index=False
    )

    df_GRCh37_bed_ucsc[[ "chrNum", "startpos", "endpos", "UniqueID" ]].to_csv(
        os.path.join(output_dir, "CytoSure_Legacy_GRCh37_ucsc.bed"),
        sep="\t",
        header=False,
        index=False
    )

    #save the two dataframes  as bed files for merging with outputs 
    df_NCBI36_bed_full.to_csv(
        os.path.join(output_dir, "CytoSure_Legacy_NCBI36_full.bed"),
        sep="\t",
        header=True,
        index=False
    )

    df_GRCh37_bed_full.to_csv(
        os.path.join(output_dir, "CytoSure_Legacy_GRCh37_full.bed"),
        sep="\t",
        header=True,
        index=False
    )

    logging.info(f"files loaded successfully")

if __name__=="__main__":
    main_pre()


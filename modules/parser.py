import logging
import pandas as pd
import os

#set the paths for directories (loading and saving data)
path_to_csv = "/data/dev/beckys/beckys/liftover/data/CytoSure_Legacy_Data_Import(in).csv"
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

    try:

        df = pd.read_csv(path_to_csv)
        logging.info(f"Loading file: {path_to_csv} with {len(df)} rows and {len(df.columns)} columns")

        #reorder the columns so that the chr, start and end, coordinates are at the start. this is needed so that the liftover tools work correctly. 
        df_bed = df[["chrNum", "startpos", "endpos", "sampleID", "sampleName", "arrayType", "changeType", "copyNumber", "assessment", "logRatio_raw", "copyNumber", "sample_sex", "buildId"]]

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
    for index, row in df.iterrows():
        if row['startpos'] >= row['endpos']:
            logging.warning(f"Row {index} has start position greater than or equal to end position: start={row['startpos']}, end={row['endpos']}")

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


#check what builds there are within the dataset 
#print(f"unique builds {df_bed["buildId"].unique()}") #['NCBI36', 'GRCh37']

if __name__ == "__main__":
    df_bed = load_csv(path_to_csv)
    validate_row(df_bed)
    df_valid = check_start_end(df_bed)

df_NCBI36_bed = df_valid[df_valid["buildId"] == "NCBI36"]
df_GRCh37_bed = df_valid[df_valid["buildId"] == "GRCh37"]


#save the two dataframes  as bed files for liftover with tools 
df_NCBI36_bed.to_csv(
    os.path.join(output_dir, "CytoSure_Legacy_NCBI36.bed"),
    sep="\t",
    header=False,
    index=False
)

df_GRCh37_bed[["chrNum", "startpos", "endpos", "UniqueID"]].to_csv(
    os.path.join(output_dir, "CytoSure_Legacy_GRCh37_4cols.bed"),
    sep="\t",
    header=False,
    index=False
)

df_GRCh37_bed[["chrNum", "startpos", "endpos", "UniqueID"]].head(350).to_csv(
    os.path.join(output_dir, "CytoSure_Legacy_GRCh37_350.bed"),
    sep="\t",
    header=False,
    index=False
)


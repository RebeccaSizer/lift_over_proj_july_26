"""
Merge UCSC LiftOver mapped + unmapped output back onto the original BED file.

Adds three columns to the original BED:
    new_start   - lifted start coordinate (blank if failed)
    new_end     - lifted end coordinate (blank if failed)
    success     - "Yes" if lifted successfully, otherwise the failure reason

Assumes all three files share a common unique ID column
(e.g. the BED 'UniqueID' field, column 4).
"""
import ast
import logging
import os
import pandas as pd
import re

from modules import config

INVALID_REASON  = "Removed before liftover - start coordinate greater than end coordinate"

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


def load_input(path_to_csv: str) -> pd.DataFrame:

    """
    This function loads a CSV file into a pandas DataFrame.
    """
    try:

        df = pd.read_csv(path_to_csv, sep="\t", dtype=str)
        logging.info(f"Loading file: {path_to_csv}"
                     f" with {len(df)} rows and {len(df.columns)} columns")

        return df

    except Exception as e:
        logging.error(f"Error loading file: {path_to_csv}. Error: {e}")
        raise


def load_output(path: str) -> pd.DataFrame:
    """
    Load a UCSC LiftOver output BED4 file (mapped).
    Returns a DataFrame with columns: chrom, start, end, uniqueId
    Load the mapped BED4 file (no header)."""
    
    df = pd.read_csv(
        path, sep="\t", header=None, dtype=str,
        names=["new_chrom", "new_start", "new_end", "row_number"]
    )

    df["success"] = "Yes"
    df["new_start"] = pd.to_numeric(df["new_start"], errors="coerce") + 1

    return df


def parse_unmapped(path: str) -> pd.DataFrame:
    """
    Parse the UCSC LiftOver 'unmapped' file into a DataFrame with
    columns: UniqueID, reason.
    """
    reason = None
    records = []

    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            
            if not line:
                continue
            
            if line.startswith("#"):
                reason = line.lstrip("#").strip()
            
            else:
                fields = line.split("\t")
                records.append({"row_number": fields[3], "success": reason})
    
    unmapped = pd.DataFrame(records)
    unmapped["new_start"] = "na"
    unmapped["new_end"] = "na"
    unmapped["new_chrom"] = "na"

    unmapped = unmapped[["new_chrom", "new_start", "new_end", "row_number", "success"]]
    
    return unmapped


def load_removed_invalid(path: str, id_col: str) -> set:
    """
    Load the txt file of saved dictionaries and return the set of UniqueIDs
    that were removed before LiftOver.
    """

    def sanitise(line: str) -> str:
        # Replace bare nan / NaN / inf identifiers with the string "nan"
        # (only when not already inside quotes - this simple approach
        # assumes nan appears as a value, e.g. : nan, or : nan})
        line = re.sub(r'\bnan\b', "'nan'", line)
        line = re.sub(r'\bNaN\b', "'nan'", line)
        line = re.sub(r'\binf\b', "'inf'", line)
        # Strip numpy scalar wrappers like np.int64(5) -> 5, array(5) -> 5
        line = re.sub(r'np\.\w+\(([^)]*)\)', r'\1', line)
        line = re.sub(r'array\(([^)]*)\)', r'\1', line)
        return line

    with open(path) as f:
        content = f.read().strip()

    records = []

    for line_num, line in enumerate(content.splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        
        if not line.startswith("{"):
            
            continue
        try:
            records.append(ast.literal_eval(line))
        
        except (ValueError, SyntaxError):
            
            try:
                records.append(ast.literal_eval(sanitise(line)))
            
            except (ValueError, SyntaxError):
                logging.warning(f"Could not parse line {line_num},"
                                "even after sanitising:")
                logging.warning(f"  {line}")
                raise

    df_removed = pd.DataFrame(records)

    # Keep only the columns needed
    if {id_col}.issubset(df_removed.columns):
        df_removed = df_removed[[id_col]]
    
    df_removed["success"] = INVALID_REASON
    df_removed["new_start"] = "na"
    df_removed["new_end"] = "na"
    df_removed["new_chrom"] = "na"

    df_removed = df_removed[["new_chrom", "new_start", "new_end", "row_number", "success"]]
    return df_removed



def post_unsuccessful_for_review(df):

    df_unsuccessful = df[df["success"] != "Yes"]
    df_unsuccessful.to_csv(
        os.path.join(config.OUTDIR, config.UNSUCCESSFUL),
        sep="\t",
        header=True,
        index=False
    )

    logging.info(f"Variants that did not map successfully are saved to: {os.path.join(config.OUTDIR, config.UNSUCCESSFUL)}")

    return df_unsuccessful


def main_post():
    original = load_input(os.path.join(config.OUTDIR_BED, config.ORIGINAL_BED))

    # Save original row order immediately
    original_df = original.copy()

    mapped_36 = load_output(os.path.join(config.OUTDIR, config.MAPPED_BED_36))
    unmapped_36 = parse_unmapped(os.path.join(config.OUTDIR, config.UNMAPPED_BED_36))

    mapped_37 = load_output(os.path.join(config.OUTDIR, config.MAPPED_BED_37))
    unmapped_37 = parse_unmapped(os.path.join(config.OUTDIR, config.UNMAPPED_BED_37))

    invalid_ids = load_removed_invalid(os.path.join(config.OUTDIR, config.REMOVED_VARIANTS), "row_number")


    df_all = pd.concat([mapped_36, unmapped_36, mapped_37, unmapped_37, invalid_ids], ignore_index=True)

    merged = original_df.merge(
        df_all[["row_number", "new_start", "new_end", "success"]],
        left_on=["row_number"],
        right_on=["row_number"],
        how="left",
    )

    # Sanity check

    if original["row_number"].equals(merged["row_number"]):
        logging.info("✅ row_number order preserved.")
    else:
        logging.info("❌ row_number order has changed.")


    ncbi36_df = merged[
        merged["buildId"] == "NCBI36"]

    grch37_df = merged[
            merged["buildId"] == "GRCh37"]
    
    n_orig = len(original)
    n_final = len(merged)
    n_ncbi36 = len(ncbi36_df)
    n_grch37 = len(grch37_df)
    n_success = (merged["success"] == "Yes").sum()
    n_success_ncbi36 = (ncbi36_df["success"] == "Yes").sum()
    n_success_grch37 = (grch37_df["success"] == "Yes").sum()
    n_invalid = (merged["success"] == INVALID_REASON).sum()
    n_other_fail = n_final - n_success - n_invalid

    logging.info(f"Original rows:        {n_orig}")
    logging.info(f"Final output rows:    {n_final}")
    if n_orig != n_final:
        logging.warning("WARNING: row count mismatch"
                        "— investigate before trusting results.")
    logging.info(f"Successfully lifted total:  {n_success}")
    logging.info(f"Successfully lifted NCBI36:  {n_success_ncbi36} / {n_ncbi36}")
    logging.info(f"Successfully lifted GRCh37:  {n_success_grch37} / {n_grch37}")
    logging.info(f"Removed pre-liftover (start > end):"
                 f"{n_invalid}  (expected 12)")
    logging.info(f"Failed during liftover: {n_other_fail}")
    if n_other_fail:
        logging.info("\nFailure reason breakdown (liftover failures only):")
        logging.info(merged.loc[
            (merged["success"] != "Yes") &
            (merged["success"] != INVALID_REASON),
            "success"
        ].value_counts())

    merged.to_csv(os.path.join(config.OUTDIR, config.OUTPUT_FILE), sep="\t", index=False)
    logging.info(f"\nWritten to {os.path.join(config.OUTDIR, config.OUTPUT_FILE)}")

    #create another output for unsuccessful liftover cases 
    unsuccessful_df = post_unsuccessful_for_review(merged)
    logging.info(f"Successful wrote {len(unsuccessful_df)} of {n_invalid + n_other_fail} to file.")


if __name__ == "__main__":
    main_post()

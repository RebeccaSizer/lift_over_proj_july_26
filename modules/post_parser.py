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
    
    return pd.read_csv(
        path, sep="\t", header=None, dtype=str,
        names=["new_chrom", "new_start", "new_end", "UniqueID"]
    )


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
                records.append({"UniqueID": fields[3], "reason": reason})
    return pd.DataFrame(records)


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

    ids = {str(r[id_col]) for r in records if id_col in r}
    return ids


def add_occurrence_index(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    """
    Add an '_occurrence' column: 0 for the first time an ID appears in this
    DataFrame, 1 for the second time, and so on. This is what lets us match
    rows correctly even when the ID itself is duplicated.
    """
    df = df.copy()
    df["_occurrence"] = df.groupby(id_col).cumcount()
    return df


def success_value(row):
    """
    This function maps the success value (yes, deleted in new,
    partially deleted in new, split in new), to the CNV.
    """
    if pd.notna(row["new_start"]) and pd.notna(row["new_end"]):
        return "Yes"
    if pd.notna(row["reason"]):
        return row["reason"]
    return "Unknown - not found in mapped or unmapped output"


def merge_population(df, mapped_df, unmapped_df):
    """
    This function adds an occurance index to control for 
    duplicates within the csv file. 
    """

    df = add_occurrence_index(df,         "UniqueID")
    mapped = add_occurrence_index(mapped_df,  "UniqueID")
    unmapped = add_occurrence_index(unmapped_df, "UniqueID")

    merged = df.merge(
        mapped[["UniqueID", "_occurrence", "new_start", "new_end"]],
        left_on=["UniqueID", "_occurrence"],
        right_on=["UniqueID", "_occurrence"],
        how="left",
        suffixes=("", "_from_mapped"),
    )
    merged = merged.merge(
        unmapped[["UniqueID", "_occurrence", "reason"]],
        left_on=["UniqueID", "_occurrence"],
        right_on=["UniqueID", "_occurrence"],
        how="left",
        suffixes=("", "_from_unmapped"),
    )
    if merged.empty:
        merged["success"] = pd.Series(dtype="object")
    else:
        merged["success"] = merged.apply(success_value, axis=1)

    return merged

def change_0_based_to_one_based(df):
    """
    This function adjusts the start coordinates to be 
    1-based from 0-based used in the bed function.
    """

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
    original = original.copy()

    mapped_36 = load_output(os.path.join(config.OUTDIR, config.MAPPED_BED_36))
    unmapped_36 = parse_unmapped(os.path.join(config.OUTDIR, config.UNMAPPED_BED_36))

    mapped_37 = load_output(os.path.join(config.OUTDIR, config.MAPPED_BED_37))
    unmapped_37 = parse_unmapped(os.path.join(config.OUTDIR, config.UNMAPPED_BED_37))

    invalid_ids = load_removed_invalid(os.path.join(config.OUTDIR, config.REMOVED_VARIANTS), "UniqueID")

    # Split invalid rows where rows where the start > end
    is_invalid_mask = original["UniqueID"].astype(str).isin(invalid_ids)

    removed_rows = original.loc[is_invalid_mask].copy()

    # Split valid rows into build
    valid = original.loc[~is_invalid_mask].copy()

    is_36_mask = valid["buildId"] == "NCBI36"

    sent_36 = valid.loc[is_36_mask].copy()
    sent_37 = valid.loc[~is_36_mask].copy()   # everything else is GRCh37

    # Merge each with orig
    result_36 = merge_population(sent_36, mapped_36, unmapped_36)
    result_37 = merge_population(sent_37, mapped_37, unmapped_37)

    merged = pd.concat(
        [result_36, result_37],
        ignore_index=True
    )

    # Now handle the removed/invalid rows: they have no new_start/new_end,
    # and their "success" value is the fixed invalid reason
    removed_rows["new_start"] = pd.NA
    removed_rows["new_end"] = pd.NA
    removed_rows["success"] = INVALID_REASON

    # Combine the two populations back into one DataFrame.
    # Keep only the columns we actually want in the final output.
    final_cols = list(original.columns) + ["new_start", "new_end", "success"]
    merged = merged[final_cols]
    removed_rows = removed_rows[final_cols]

    final_df = pd.concat([merged, removed_rows], ignore_index=True)

    # If you need the final output in the SAME ROW ORDER as your original
    # input file, restore that order here using the original index
    original_with_idx = original.reset_index().rename(
        columns={"index": "_occurrence"})

    final_df = final_df.merge(
        original_with_idx[["UniqueID", "_occurrence"]]
        .drop_duplicates(subset="UniqueID", keep="first"),
        on="UniqueID",
        how="left"
    )

    final_df = (final_df
                .sort_values("_occurrence")
                .drop(columns=["_occurrence"])
                .reset_index(drop=True))

    # Change coordinates back to 1-based from 0-based 
  
    final_df["new_start"] = (
        pd.to_numeric(final_df["new_start"], errors="coerce")
        .add(1)
        .astype("Int64")
    )

    # Sanity check
    ncbi36_df = final_df[
        final_df["buildId"] == "NCBI36"]

    grch37_df = final_df[
            final_df["buildId"] == "GRCh37"]
    
    n_orig = len(original)
    n_final = len(final_df)
    n_ncbi36 = len(ncbi36_df)
    n_grch37 = len(grch37_df)
    n_success = (final_df["success"] == "Yes").sum()
    n_success_ncbi36 = (ncbi36_df["success"] == "Yes").sum()
    n_success_grch37 = (grch37_df["success"] == "Yes").sum()
    n_invalid = (final_df["success"] == INVALID_REASON).sum()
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
        logging.info(final_df.loc[
            (final_df["success"] != "Yes") &
            (final_df["success"] != INVALID_REASON),
            "success"
        ].value_counts())

    final_df.to_csv(os.path.join(config.OUTDIR, config.OUTPUT_FILE), sep="\t", index=False)
    logging.info(f"\nWritten to {os.path.join(config.OUTDIR, config.OUTPUT_FILE)}")

    #create another output for unsuccessful liftover cases 
    unsuccessful_df = post_unsuccessful_for_review(final_df)
    logging.info(f"Successful wrote {len(unsuccessful_df)} of {n_invalid + n_other_fail} to file.")


if __name__ == "__main__":
    main_post()

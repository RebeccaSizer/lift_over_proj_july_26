"""
Merge UCSC LiftOver mapped + unmapped output back onto the original BED file.

Adds three columns to the original BED:
    new_start   - lifted start coordinate (blank if failed)
    new_end     - lifted end coordinate (blank if failed)
    success     - "Yes" if lifted successfully, otherwise the failure reason

Assumes all three files share a common unique ID column (e.g. the BED 'UniqueID' field, column 4).
Adjust ID_COL below if your ID sits in a different column.
"""
import logging
import pandas as pd
from modules import config
import ast 

############################
#CHANGE PRINT TO LOGGING 
#############################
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

# CONFIG — edit these paths and column settings 
MAPPED_BED     = "outputs/ucsc_lifted.bed"       # UCSC liftOver "mapped" output
UNMAPPED_BED   = "outputs/ucsc_unmapped.bed"     # UCSC liftOver "unmapped" output
OUTPUT_FILE    = "outputs/merged_lifted.bed"    # where to write the final merged output
REMOVED_VARIANTS = "outputs/unammped_rows.txt"
ORIGINAL_ID_COL = "UniqueID"

BED_COLS = ["chrom", "start", "end", "UniqueID"]  # extend if your BED has more columns
INPUT_COLS = ["chrNum", "startpos", "endpos", "sampleID", "sampleName", "arrayType", "changeType", "copyNumber", "assessment", "logRatio_raw", "copyNumber", "sample_sex", "buildId", "UniqueID"]  # extend if your BED has more columns
INVALID_REASON  = "Removed before liftover - start coordinate greater than end coordinate"

def load_input(path_to_csv: str) -> pd.DataFrame:

    """
    This function loads a CSV file into a pandas DataFrame, reorders the columns to ensure that chromosome, 
    start, and end coordinates are at the beginning, creates a unique identifier for each sample, adjusts 
    the start position for BED file compatibility, and converts chromosome numbers to the appropriate format.
    """
    try:

        df = pd.read_csv(path_to_csv, sep="\t", dtype=str)
        logging.info(f"Loading file: {path_to_csv} with {len(df)} rows and {len(df.columns)} columns")
        return df
    
    except Exception as e:
        logging.error(f"Error loading file: {path_to_csv}. Error: {e}")
        raise


def load_output(path: str) -> pd.DataFrame:
    """
    Load a UCSC LiftOver output BED file (mapped or unmapped).
    Returns a DataFrame with columns: chrom, start, end, uniqueId
    """
    """Load the mapped BED4 file (no header)."""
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
 
    Uses ast.literal_eval, which is strict and only accepts genuine Python
    literals. If your dictionaries were generated from a pandas DataFrame
    (e.g. df.to_dict(orient="records") written out with str() or print()),
    they commonly contain tokens that are NOT valid literals, such as:
        - bare nan          (pandas missing value repr)
        - numpy scalar reprs like np.int64(5) or array(5)
        - pandas Timestamp(...)
    These break ast.literal_eval because they look like function/variable
    references, not literal values. We neutralise the common ones below
    before parsing. If parsing still fails, print the offending line so
    you can see exactly what's in it.
    """
    import re
 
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
        except (ValueError, SyntaxError) as e:
            try:
                records.append(ast.literal_eval(sanitise(line)))
            except (ValueError, SyntaxError):
                print(f"Could not parse line {line_num}, even after sanitising:")
                print(f"  {line}")
                raise
 
    ids = {str(r[id_col]) for r in records if id_col in r}
    print(f"{ids}")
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

def main():
    original = load_input(config.ORIGINAL_BED)
    mapped = load_output(MAPPED_BED)
    unmapped = parse_unmapped(UNMAPPED_BED)
    invalid_ids = load_removed_invalid(REMOVED_VARIANTS, ORIGINAL_ID_COL)
 
    # Split original into:
    #   - rows that were actually sent to LiftOver (everything NOT in invalid_ids)
    #   - rows that were filtered out beforehand (everything in invalid_ids)
    #
    # IMPORTANT: this assumes a removed row can be uniquely identified by
    # UniqueID. If UniqueID can repeat AND some occurrences of that ID were
    # removed while others were not, this simple set-membership check isn't
    # enough - see the note at the bottom of this script.
    is_invalid_mask = original[ORIGINAL_ID_COL].astype(str).isin(invalid_ids)
    sent_to_liftover = original.loc[~is_invalid_mask].copy()
    removed_rows = original.loc[is_invalid_mask].copy()
 
    # Occurrence-counting only happens on the rows actually sent to LiftOver,
    # since that's the population mapped.bed and unmapped.bed reflect
    sent_to_liftover = add_occurrence_index(sent_to_liftover, ORIGINAL_ID_COL)
    mapped = add_occurrence_index(mapped, "UniqueID")
    unmapped = add_occurrence_index(unmapped, "UniqueID")
 
    merged = sent_to_liftover.merge(
        mapped[["UniqueID", "_occurrence", "new_start", "new_end"]],
        left_on=[ORIGINAL_ID_COL, "_occurrence"],
        right_on=["UniqueID", "_occurrence"],
        how="left",
        suffixes=("", "_from_mapped"),
    )
    merged = merged.merge(
        unmapped[["UniqueID", "_occurrence", "reason"]],
        left_on=[ORIGINAL_ID_COL, "_occurrence"],
        right_on=["UniqueID", "_occurrence"],
        how="left",
        suffixes=("", "_from_unmapped"),
    )
 
    def success_value(row):
        if pd.notna(row["new_start"]) and pd.notna(row["new_end"]):
            return "Yes"
        if pd.notna(row["reason"]):
            return row["reason"]
        return "Unknown - not found in mapped or unmapped output"
 
    merged["success"] = merged.apply(success_value, axis=1)
 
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
    original_with_idx = original.reset_index().rename(columns={"index": "_orig_order"})
    final_df = final_df.merge(
        original_with_idx[[ORIGINAL_ID_COL, "_orig_order"]].drop_duplicates(subset=ORIGINAL_ID_COL, keep="first"),
        on=ORIGINAL_ID_COL,
        how="left"
    )
    # NOTE: the drop_duplicates above is a simplification - if UniqueID
    # repeats, this won't perfectly preserve order for every duplicate.
    # If exact original row order matters and you have duplicate IDs,
    # let me know and we can track a proper row-level index through the
    # whole pipeline instead.
    final_df = final_df.sort_values("_orig_order").drop(columns=["_orig_order"]).reset_index(drop=True)
 
    # ── Sanity checks ───────────────────────────────────────────────────────
    n_orig = len(original)
    n_final = len(final_df)
    n_success = (final_df["success"] == "Yes").sum()
    n_invalid = (final_df["success"] == INVALID_REASON).sum()
    n_other_fail = n_final - n_success - n_invalid
 
    print(f"Original rows:        {n_orig}")
    print(f"Final output rows:    {n_final}")
    if n_orig != n_final:
        print("WARNING: row count mismatch — investigate before trusting results.")
    print(f"Successfully lifted:  {n_success}")
    print(f"Removed pre-liftover (start > end): {n_invalid}  (expected 12)")
    print(f"Failed during liftover: {n_other_fail}")
    if n_other_fail:
        print("\nFailure reason breakdown (liftover failures only):")
        print(final_df.loc[
            (final_df["success"] != "Yes") & (final_df["success"] != INVALID_REASON),
            "success"
        ].value_counts())
 
    final_df.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"\nWritten to {OUTPUT_FILE}")
 
 
if __name__ == "__main__":
    main()

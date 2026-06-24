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
ORIGINAL_BED   = "data/CytoSure_Legacy_GRCh37_full.bed"     # your original GRCh37 BED file
MAPPED_BED     = "outputs/ucsc_lifted.bed"       # UCSC liftOver "mapped" output
UNMAPPED_BED   = "outputs/ucsc_unmapped.bed"     # UCSC liftOver "unmapped" output
OUTPUT_FILE    = "outputs/merged_lifted.bed"    # where to write the final merged output

# ─────────────────────────────────────────────────────────────────────────

BED_COLS = ["chrom", "start", "end", "UniqueID"]  # extend if your BED has more columns
INPUT_COLS = ["chrNum", "startpos", "endpos", "sampleID", "sampleName", "arrayType", "changeType", "copyNumber", "assessment", "logRatio_raw", "copyNumber", "sample_sex", "buildId", "UniqueID"]  # extend if your BED has more columns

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
    original = load_input(ORIGINAL_BED)
    mapped = load_output(MAPPED_BED)
    unmapped = parse_unmapped(UNMAPPED_BED)
 
    original = add_occurrence_index(original, "UniqueID")
    mapped = add_occurrence_index(mapped, "UniqueID")
    unmapped = add_occurrence_index(unmapped, "UniqueID")
 
    # Bring in lifted coordinates where the entry succeeded
    merged = original.merge(
        mapped[["UniqueID", "_occurrence", "new_start", "new_end"]],
        left_on=["UniqueID", "_occurrence"],
        right_on=["UniqueID", "_occurrence"],
        how="left",
        suffixes=("", "_from_mapped"),
    )
 
    # Bring in failure reasons where the entry failed
    merged = merged.merge(
        unmapped[["UniqueID", "_occurrence", "reason"]],
        left_on=["UniqueID", "_occurrence"],
        right_on=["UniqueID", "_occurrence"],
        how="left",
        suffixes=("", "_from_unmapped"),
    )
 
    # Build the success column
    def success_value(row):
        if pd.notna(row["new_start"]) and pd.notna(row["new_end"]):
            return "Yes"
        if pd.notna(row["reason"]):
            return row["reason"]
        return "Unknown - not found in mapped or unmapped output"
 
    merged["success"] = merged.apply(success_value, axis=1)
 
    # Drop helper/duplicate columns picked up from the merges, keep original
    # columns + new_start, new_end, success in a clean final order
    final_cols = list(original.columns.drop("_occurrence")) + ["new_start", "new_end", "success"]
    merged = merged[final_cols]
 
    # ── Sanity checks ───────────────────────────────────────────────────────
    n_orig = len(original)
    n_mapped = len(mapped)
    n_merged = len(merged)
    n_success = (merged["success"] == "Yes").sum()
    n_failed = n_merged - n_success
    n_unknown = (merged["success"] == "Unknown - not found in mapped or unmapped output").sum()
 
    print(f"Original rows: {n_orig}")
    print(f"Output rows:   {n_merged}")
    if n_orig != n_merged:
        print("WARNING: row count mismatch — investigate before trusting results.")
    print(f"Successfully lifted: {n_success}")
    print(f"Failed (with reason): {n_failed - n_unknown}")
    if n_unknown:
        print(f"WARNING: {n_unknown} rows not found in either mapped or unmapped output. "
              f"This usually means liftOver's row order assumption above doesn't hold for "
              f"your files, or a row was dropped entirely. Inspect these rows directly.")
    if n_failed - n_unknown > 0:
        print("\nFailure reason breakdown:")
        print(merged.loc[(merged["success"] != "Yes") &
                          (merged["success"] != "Unknown - not found in mapped or unmapped output"),
                          "success"].value_counts())
 
    merged.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"\nWritten to {OUTPUT_FILE}")
 


if __name__ == "__main__":
    main()
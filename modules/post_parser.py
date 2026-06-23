"""
Merge UCSC LiftOver mapped + unmapped output back onto the original BED file.

Adds three columns to the original BED:
    new_start   - lifted start coordinate (blank if failed)
    new_end     - lifted end coordinate (blank if failed)
    success     - "Yes" if lifted successfully, otherwise the failure reason

Assumes all three files share a common unique ID column (e.g. the BED 'name' field, column 4).
Adjust ID_COL below if your ID sits in a different column.
"""

import pandas as pd

# ── CONFIG — edit these paths and column settings ──────────────────────────
ORIGINAL_BED   = "original.bed"     # your original GRCh37 BED file
MAPPED_BED     = "mapped.bed"       # UCSC liftOver "mapped" output
UNMAPPED_BED   = "unmapped.bed"     # UCSC liftOver "unmapped" output
OUTPUT_FILE    = "liftover_results.tsv"

ID_COL = 3   # 0-indexed column number containing the unique ID (BED col 4 = index 3)
# ─────────────────────────────────────────────────────────────────────────

BED_COLS = ["chrom", "start", "end", "uniqueId"]  # extend if your BED has more columns


def load_bed(path: str, ncols: int = None) -> pd.DataFrame:
    """Load a plain BED file (no header) into a DataFrame."""
    df = pd.read_csv(path, sep="\t", header=None, comment=None, dtype=str)
    if ncols:
        df = df.iloc[:, :ncols]
    df.columns = BED_COLS[: df.shape[1]]
    return df


def parse_unmapped(path: str) -> pd.DataFrame:
    """
    Parse the UCSC LiftOver 'unmapped' file.
    Each failed entry is preceded by a comment line starting with '#'
    giving the reason, e.g.:
        #Deleted in new
        chr1    12345   12346   sample_id_42
    Returns a DataFrame with columns: id, reason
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
                entry_id = fields[ID_COL]
                records.append({"id": entry_id, "reason": reason})
    return pd.DataFrame(records)


def main():
    original = load_bed(ORIGINAL_BED)
    mapped = load_bed(MAPPED_BED)
    unmapped_reasons = parse_unmapped(UNMAPPED_BED)

    # Keep only what we need from mapped: id -> new_start, new_end
    mapped_slim = mapped[["uniqueId", "start", "end"]].rename(
        columns={"start": "new_start", "end": "new_end"}
    )

    # Merge mapped coordinates onto original
    merged = original.merge(mapped_slim, on="uniqueId", how="left")

    # Merge in failure reasons for anything not in mapped
    merged = merged.merge(unmapped_reasons, on="uniqueId", how="left")

    # Build the success column
    def success_value(row):
        if pd.notna(row["new_start"]) and pd.notna(row["new_end"]):
            return "Yes"
        if pd.notna(row["reason"]):
            return row["reason"]
        return "Unknown - not found in mapped or unmapped output"

    merged["success"] = merged.apply(success_value, axis=1)
    merged = merged.drop(columns=["reason"])

    # Sanity check — every original entry should appear exactly once
    n_orig = len(original)
    n_merged = len(merged)
    if n_orig != n_merged:
        print(f"WARNING: row count mismatch. Original={n_orig}, merged={n_merged}. "
              f"Check for duplicate IDs in mapped/unmapped files.")

    n_success = (merged["success"] == "Yes").sum()
    n_failed = n_merged - n_success
    print(f"Total entries: {n_merged}")
    print(f"Successfully lifted: {n_success}")
    print(f"Failed: {n_failed}")
    if n_failed:
        print("\nFailure reason breakdown:")
        print(merged.loc[merged["success"] != "Yes", "success"].value_counts())

    merged.to_csv(OUTPUT_FILE, sep="\t", index=False)
    print(f"\nWritten to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
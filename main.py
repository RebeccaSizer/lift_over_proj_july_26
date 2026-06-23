"""
compare_liftover.py
====================
Compare UCSC liftOver and CrossMap outputs against the original input BED.

Expected file layout (edit defaults in main() if different):
    data/CytoSure_Legacy_GRCh37_350.bed        -- original input
    outputs/ucsc_lifted_350.bed                -- UCSC successfully lifted
    outputs/ucsc_unmapped_350.bed              -- UCSC unmapped (with # comment lines)
    outputs/crossmap_lifted_bed_350.bed        -- CrossMap successfully lifted
    outputs/crossmap_lifted_bed_350.bed.unmap  -- CrossMap unmapped

Run:
    python compare_liftover.py
    python compare_liftover.py --input data/other.bed  (override paths)
"""

import argparse
import pandas as pd
from pathlib import Path

# ── column names ──────────────────────────────────────────────────────────────
INPUT_COLS = [
    "chrNum", "startpos", "endpos", "sampleID", "sampleName",
    "arrayType", "changeType", "copyNumber", "assessment",
    "logRatio_raw", "copyNumber2", "sample_sex", "buildId", "UniqueID"
]

# Columns in the lifted BED outputs (col 3 = UniqueID, the join key)
LIFTED_RENAME = {0: "chrom38", 1: "start38", 2: "end38", 3: "UniqueID"}

# Classification values considered clinically significant
CLINICAL_FLAGS = {"Pathogenic", "Likely_Pathogenic"}


# ── loaders ───────────────────────────────────────────────────────────────────

def load_input(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    # Assign only as many column names as there are columns
    df.columns = INPUT_COLS[: len(df.columns)]
    print(f"[INPUT]    {len(df):>6} records  |  {len(df.columns)} columns  |  {path}")
    print(f"{df.head(3)}")
    return df


def load_ucsc_lifted(path: str) -> pd.DataFrame:
    """UCSC lifted output — any number of columns, UniqueID always in col 3."""
    if not Path(path).exists():
        print(f"[WARN] UCSC lifted file not found: {path}")
        return pd.DataFrame(columns=["chrom38", "start38", "end38", "UniqueID"])
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    df = df.rename(columns=LIFTED_RENAME)
    print(f"[UCSC]     {len(df):>6} lifted   |  {len(df.columns)} columns  |  {path}")
    return df


def load_ucsc_unmapped(path: str) -> pd.DataFrame:
    """UCSC unmapped file — # comment lines give the reason for each record."""
    if not Path(path).exists():
        print(f"[WARN] UCSC unmapped file not found: {path}")
        return pd.DataFrame(columns=["UniqueID", "reason"])
    records = []
    current_reason = "Unknown"
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                current_reason = line.lstrip("#").strip()
            elif line:
                parts = line.split("\t")
                uid = parts[3] if len(parts) > 3 else "unknown"
                records.append({"UniqueID": uid, "reason": current_reason})
    df = pd.DataFrame(records)
    print(f"[UCSC]     {len(df):>6} unmapped |  {path}")
    return df


def load_crossmap_lifted(path: str) -> pd.DataFrame:
    """CrossMap lifted BED — preserves all input columns; UniqueID in col 3."""
    if not Path(path).exists():
        print(f"[WARN] CrossMap lifted file not found: {path}")
        return pd.DataFrame(columns=["chrom38", "start38", "end38", "UniqueID"])
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    df = df.rename(columns=LIFTED_RENAME)
    print(f"[CrossMap] {len(df):>6} lifted   |  {len(df.columns)} columns  |  {path}")
    return df


def load_crossmap_unmapped(path: str) -> pd.DataFrame:
    """CrossMap .unmap file — plain BED, no reason comments."""
    # Try alternate extension if primary not found
    if not Path(path).exists():
        alt = path.replace(".unmap", ".bed.unmap")
        if Path(alt).exists():
            path = alt
        else:
            print(f"[WARN] CrossMap unmapped file not found: {path}")
            return pd.DataFrame(columns=["UniqueID"])
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    df = df.rename(columns={0: "chrom", 1: "start", 2: "end", 3: "UniqueID"})
    print(f"[CrossMap] {len(df):>6} unmapped |  {path}")
    return df[["UniqueID"]]


# ── analysis functions ────────────────────────────────────────────────────────

def yield_summary(original, ucsc_lifted, ucsc_unmapped, cm_lifted, cm_unmapped):
    """Section 1: Basic yield and drop rate."""
    n = len(original)
    rows = []
    for tool, lifted, unmapped in [
        ("UCSC LiftOver", ucsc_lifted, ucsc_unmapped),
        ("CrossMap",      cm_lifted,   cm_unmapped),
    ]:
        n_lifted   = len(lifted)
        n_unmapped = len(unmapped)
        n_extra    = max(0, n_lifted - n)   # positive = more rows than input (splitting)
        rows.append({
            "Tool":                    tool,
            "Input records":           n,
            "Lifted":                  n_lifted,
            "Unmapped":                n_unmapped,
            "Total output rows":       n_lifted + n_unmapped,
            "Drop rate (%)":           round(n_unmapped / n * 100, 2) if n else 0,
            "Extra rows (splitting)":  n_extra,
        })
    return pd.DataFrame(rows).set_index("Tool")


def duplication_check(original, ucsc_lifted, cm_lifted):
    """Section 2: Interval splitting — UniqueIDs appearing more than once in output."""
    results = {}
    for tool, lifted in [("UCSC LiftOver", ucsc_lifted), ("CrossMap", cm_lifted)]:
        counts     = lifted["UniqueID"].value_counts()
        duplicated = counts[counts > 1]
        results[tool] = {
            "unique_IDs_in_output":    lifted["UniqueID"].nunique(),
            "IDs_appearing_twice":     int((counts == 2).sum()),
            "IDs_appearing_3+_times":  int((counts >= 3).sum()),
            "example_split_IDs":       duplicated.index.tolist()[:10],
        }
    return results


def coordinate_agreement(ucsc_lifted, cm_lifted, tolerance_bp=10):
    """Section 3: Compare GRCh38 coordinates for records lifted by both tools."""
    merged = ucsc_lifted[["UniqueID","chrom38","start38","end38"]].merge(
        cm_lifted[["UniqueID","chrom38","start38","end38"]],
        on="UniqueID", suffixes=("_ucsc", "_cm")
    )
    if merged.empty:
        print("[WARN] No records in common — check UniqueID column is consistent.")
        return None, merged

    merged["chrom_agree"]  = merged["chrom38_ucsc"] == merged["chrom38_cm"]
    merged["start_diff"]   = (merged["start38_ucsc"] - merged["start38_cm"]).abs()
    merged["end_diff"]     = (merged["end38_ucsc"]   - merged["end38_cm"]).abs()
    merged["coords_agree"] = (
        merged["chrom_agree"] &
        (merged["start_diff"] <= tolerance_bp) &
        (merged["end_diff"]   <= tolerance_bp)
    )

    summary = pd.DataFrame([{
        "Records lifted by both":           len(merged),
        "Chromosome agrees":                int(merged["chrom_agree"].sum()),
        f"Coords agree (±{tolerance_bp}bp)": int(merged["coords_agree"].sum()),
        "Disagreements":                    int((~merged["coords_agree"]).sum()),
        "Mean start diff (bp)":             round(merged["start_diff"].mean(), 1),
        "Max start diff (bp)":              int(merged["start_diff"].max()),
    }], index=["Value"]).T

    return summary, merged


def clinical_impact(original, ucsc_unmapped, cm_unmapped):
    """Section 4: Which clinically significant records were dropped."""
    # Use 'assessment' column if present, else skip
    if "assessment" not in original.columns:
        print("[WARN] No 'assessment' column in input — skipping clinical impact check.")
        return None

    clinical = original[original["assessment"].isin(CLINICAL_FLAGS)]
    rows = []
    for tool, unmapped in [("UCSC LiftOver", ucsc_unmapped), ("CrossMap", cm_unmapped)]:
        dropped_ids      = set(unmapped["UniqueID"].tolist())
        dropped_clinical = clinical[clinical["UniqueID"].isin(dropped_ids)]
        rows.append({
            "Tool":                     tool,
            "Total clinical records":   len(clinical),
            "Clinical records dropped": len(dropped_clinical),
            "Dropped UniqueIDs":        dropped_clinical["UniqueID"].tolist(),
        })
    return pd.DataFrame(rows).set_index("Tool")


def ucsc_failure_reasons(ucsc_unmapped):
    """Section 5: Break down UCSC unmapped reasons."""
    if ucsc_unmapped.empty or "reason" not in ucsc_unmapped.columns:
        return pd.DataFrame()
    return (ucsc_unmapped["reason"]
            .value_counts()
            .rename_axis("Reason")
            .reset_index(name="Count"))


def unique_to_each(original, ucsc_lifted, cm_lifted, ucsc_unmapped, cm_unmapped):
    """Section 6: Records lifted by one tool but not the other."""
    ucsc_ids = set(ucsc_lifted["UniqueID"])
    cm_ids   = set(cm_lifted["UniqueID"])
    all_ids  = set(original["sampleID"])

    only_ucsc = ucsc_ids - cm_ids
    only_cm   = cm_ids   - ucsc_ids
    both      = ucsc_ids & cm_ids
    neither   = all_ids  - ucsc_ids - cm_ids

    return {
        "lifted_by_both":         len(both),
        "lifted_by_ucsc_only":    len(only_ucsc),
        "lifted_by_cm_only":      len(only_cm),
        "lifted_by_neither":      len(neither),
        "UniqueIDs_ucsc_only":    sorted(only_ucsc),
        "UniqueIDs_cm_only":      sorted(only_cm),
        "UniqueIDs_neither":      sorted(neither),
    }


def metadata_preservation(ucsc_lifted_path, cm_lifted_path, n_input_cols):
    """Section 7: Check whether extra columns survived liftover."""
    rows = []
    for tool, path in [("UCSC LiftOver", ucsc_lifted_path), ("CrossMap", cm_lifted_path)]:
        if not Path(path).exists():
            rows.append({"Tool": tool, "Output columns": "file not found",
                         "All metadata preserved": "?"})
            continue
        df = pd.read_csv(path, sep="\t", header=None, nrows=5, comment="#")
        n_out = len(df.columns)
        rows.append({
            "Tool":                   tool,
            "Input columns":          n_input_cols,
            "Output columns":         n_out,
            "All metadata preserved": "Yes" if n_out >= n_input_cols else
                                      f"No — {n_input_cols - n_out} column(s) missing",
        })
    return pd.DataFrame(rows).set_index("Tool")


# ── report printer ────────────────────────────────────────────────────────────

def divider(title):
    print(f"\n{'='*62}")
    print(f"  {title}")
    print('='*62)


def print_report(original, ucsc_lifted, ucsc_unmapped, cm_lifted, cm_unmapped,
                 ucsc_path, cm_path, tolerance_bp):

    divider("1. YIELD AND DROP RATE")
    print(yield_summary(original, ucsc_lifted, ucsc_unmapped,
                        cm_lifted, cm_unmapped).to_string())

    divider("2. INTERVAL SPLITTING / DUPLICATION CHECK")
    for tool, stats in duplication_check(original, ucsc_lifted, cm_lifted).items():
        print(f"\n  {tool}:")
        for k, v in stats.items():
            if k != "example_split_IDs":
                print(f"    {k}: {v}")
        if stats["example_split_IDs"]:
            print(f"    example_split_IDs: {stats['example_split_IDs']}")

    divider("3. COORDINATE AGREEMENT (records lifted by both tools)")
    summary_df, merged_df = coordinate_agreement(ucsc_lifted, cm_lifted, tolerance_bp)
    if summary_df is not None:
        print(summary_df.to_string())
        disagreements = merged_df[~merged_df["coords_agree"]]
        if not disagreements.empty:
            print(f"\n  Records with coordinate disagreement:")
            print(disagreements[[
                "UniqueID",
                "chrom38_ucsc", "start38_ucsc", "end38_ucsc",
                "chrom38_cm",   "start38_cm",   "end38_cm",
                "start_diff",   "end_diff"
            ]].to_string(index=False))

    divider("4. CLINICAL IMPACT — PATHOGENIC / LIKELY_PATHOGENIC")
    ci = clinical_impact(original, ucsc_unmapped, cm_unmapped)
    if ci is not None:
        for tool in ci.index:
            row = ci.loc[tool]
            print(f"\n  {tool}:")
            print(f"    Total clinical records:   {row['Total clinical records']}")
            print(f"    Clinical records dropped: {row['Clinical records dropped']}")
            if row["Dropped UniqueIDs"]:
                for uid in row["Dropped UniqueIDs"]:
                    print(f"    !! DROPPED: {uid}")
            else:
                print(f"    No clinical records dropped.")

    divider("5. UCSC UNMAPPED FAILURE REASONS")
    fr = ucsc_failure_reasons(ucsc_unmapped)
    if not fr.empty:
        print(fr.to_string(index=False))
    else:
        print("  No reason data available (or no unmapped records).")

    divider("6. RECORDS UNIQUE TO EACH TOOL")
    ue = unique_to_each(original, ucsc_lifted, cm_lifted, ucsc_unmapped, cm_unmapped)
    print(f"  Lifted by both:          {ue['lifted_by_both']}")
    print(f"  Lifted by UCSC only:     {ue['lifted_by_ucsc_only']}")
    print(f"  Lifted by CrossMap only: {ue['lifted_by_cm_only']}")
    print(f"  Lifted by neither:       {ue['lifted_by_neither']}")
    if ue["UniqueIDs_ucsc_only"]:
        print(f"  UniqueIDs UCSC only:     {ue['UniqueIDs_ucsc_only']}")
    if ue["UniqueIDs_cm_only"]:
        print(f"  UniqueIDs CrossMap only: {ue['UniqueIDs_cm_only']}")
    if ue["UniqueIDs_neither"]:
        print(f"  UniqueIDs neither:       {ue['UniqueIDs_neither']}")

    divider("7. METADATA PRESERVATION")
    print(metadata_preservation(ucsc_path, cm_path, len(original.columns)).to_string())

    divider("VERDICT SUMMARY")
    n = len(original)
    for tool, lifted, unmapped in [
        ("UCSC LiftOver", ucsc_lifted, ucsc_unmapped),
        ("CrossMap",      cm_lifted,   cm_unmapped),
    ]:
        pct_lifted   = round(len(lifted)   / n * 100, 1)
        pct_unmapped = round(len(unmapped) / n * 100, 1)
        print(f"  {tool:<16} {len(lifted):>6}/{n} lifted ({pct_lifted}%)  "
              f"{len(unmapped):>5} unmapped ({pct_unmapped}%)")

    if ci is not None:
        dropped_ucsc = ci.loc["UCSC LiftOver", "Clinical records dropped"]
        dropped_cm   = ci.loc["CrossMap",       "Clinical records dropped"]
        print(f"\n  Clinical records dropped — UCSC: {dropped_ucsc}  |  CrossMap: {dropped_cm}")
        if dropped_ucsc == 0 and dropped_cm == 0:
            print("  ✓ Neither tool dropped any clinically significant records.")
        else:
            print("  !! Clinical records dropped — review Section 4 above.")

    if ue["lifted_by_cm_only"] > 0:
        print(f"\n  CrossMap rescued {ue['lifted_by_cm_only']} record(s) UCSC could not lift.")
    if ue["lifted_by_ucsc_only"] > 0:
        print(f"  UCSC rescued {ue['lifted_by_ucsc_only']} record(s) CrossMap could not lift.")


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Compare UCSC liftOver vs CrossMap outputs")
    parser.add_argument("--input",         default="data/CytoSure_Legacy_GRCh37_350.bed")
    parser.add_argument("--ucsc-lifted",   default="outputs/ucsc_lifted_350.bed")
    parser.add_argument("--ucsc-unmapped", default="outputs/ucsc_unmapped_350.bed")
    parser.add_argument("--cm-lifted",     default="outputs/crossmap_lifted_bed_350.bed")
    parser.add_argument("--cm-unmapped",   default="outputs/crossmap_lifted_bed_350.bed.unmap")
    parser.add_argument("--tolerance",     default=10, type=int,
                        help="Coordinate agreement tolerance in bp (default: 10)")
    args = parser.parse_args()

    print("\nLiftover Comparison Report")
    print(f"  Input:          {args.input}")
    print(f"  UCSC lifted:    {args.ucsc_lifted}")
    print(f"  CrossMap lifted:{args.cm_lifted}")
    print(f"  Tolerance:      ±{args.tolerance}bp\n")

    original      = load_input(args.input)
    ucsc_lifted   = load_ucsc_lifted(args.ucsc_lifted)
    ucsc_unmapped = load_ucsc_unmapped(args.ucsc_unmapped)
    cm_lifted     = load_crossmap_lifted(args.cm_lifted)
    cm_unmapped   = load_crossmap_unmapped(args.cm_unmapped)

    print_report(
        original, ucsc_lifted, ucsc_unmapped, cm_lifted, cm_unmapped,
        ucsc_path=args.ucsc_lifted,
        cm_path=args.cm_lifted,
        tolerance_bp=args.tolerance,
    )


if __name__ == "__main__":
    main()
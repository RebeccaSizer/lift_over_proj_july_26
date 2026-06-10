# ------------------------------------------------------------------
# HELPER FUNCTIONS
# ------------------------------------------------------------------
import pandas as pd

from pathlib import Path
from modules import config

def count_records(filepath):
    if not Path(filepath).exists():
        return 0

    with open(filepath) as f:
        return sum(
            1
            for line in f
            if line.strip() and not line.startswith("#")
        )


def load_bed(filepath):
    if not Path(filepath).exists():
        return pd.DataFrame()

    return pd.read_csv(
        filepath,
        sep="\t",
        header=None,
        dtype=str
    )


def count_duplicates(df):
    if len(df) == 0:
        return 0

    return df.duplicated().sum()


def metadata_columns(df):
    return len(df.columns)


# ------------------------------------------------------------------
# ANALYSIS
# ------------------------------------------------------------------

def analyse_tool(tool_name, output_file, unmapped_file=None):

    input_df = load_bed(config.BED_FILE)
    output_df = load_bed(output_file)

    results = {
        "Tool": tool_name,
        "Input Records": len(input_df),
        "Output Records": len(output_df),
        "Input Duplicates": count_duplicates(input_df),
        "Output Duplicates": count_duplicates(output_df),
        "Input Columns": metadata_columns(input_df),
        "Output Columns": metadata_columns(output_df)
    }

    if unmapped_file:
        results["Unmapped Records"] = count_records(unmapped_file)

    return results

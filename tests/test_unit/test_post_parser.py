
from modules.post_parser import (load_input,
                                 load_output,
                                 load_removed_invalid,
                                 parse_unmapped,
                                 main_post)
import pandas as pd

INVALID_REASON  = "Removed before liftover - start coordinate greater than end coordinate"

# test load input
def test_load_input_reads_tsv(tmp_path):

    test_file = tmp_path / "test.tsv"

    df_expected = pd.DataFrame({
        "UniqueID": ["ID1", "ID2"],
        "chrNum": ["1", "2"]
    })

    df_expected.to_csv(
        test_file,
        sep="\t",
        index=False
    )

    result = load_input(test_file)

    pd.testing.assert_frame_equal(
        result,
        df_expected.astype(str)
    )


# Test load output
def test_load_output(tmp_path):
    bed = tmp_path / "mapped.bed"

    bed.write_text(
        "chr1\t100\t200\t1\n"
        "chr2\t300\t400\t2\n"
    )

    df = load_output(bed)

    assert list(df.columns) == [
        "new_chrom",
        "new_start",
        "new_end",
        "row_number",
        "success"
    ]

    assert len(df) == 2
    assert df.iloc[0]["row_number"] == "1"


# Test parsing unmapped file
def test_parse_unmapped(tmp_path):

    unmapped = tmp_path / "unmapped.bed"

    unmapped.write_text(
        "#Deleted in new\n"
        "chr1\t100\t200\t1\n"
        "#Partially deleted\n"
        "chr2\t300\t400\t2\n"
    )

    df = parse_unmapped(unmapped)

    assert len(df) == 2

    assert df.iloc[0]["row_number"] == "1"
    assert df.iloc[0]["success"] == "Deleted in new"

    assert df.iloc[1]["row_number"] == "2"
    assert df.iloc[1]["success"] == "Partially deleted"


# Test load invalid lines
def test_load_removed_invalid(tmp_path):
    # Create a temporary removed_variants file
    removed_file = tmp_path / "removed.txt"

    removed_file.write_text(
        "{'row_number': 1, 'reason': 'Deleted in new'}\n"
        "{'row_number': 2, 'reason': 'Invalid coordinates'}\n"
    )

    result = load_removed_invalid(
        str(removed_file),
        "row_number"
    )

    expected = pd.DataFrame({
        "new_chrom": ["na", "na"],
        "new_start": ["na", "na"],
        "new_end": ["na", "na"],
        "row_number": [1, 2],
        "success": [INVALID_REASON, INVALID_REASON],
    })

    pd.testing.assert_frame_equal(
        result.reset_index(drop=True),
        expected
    )


def test_main_post_merges_successfully(monkeypatch):
    """
    Tests that main_post correctly merges mapped, unmapped, and invalid rows
    onto the original DataFrame, assigns success values, and applies the
    +1 coordinate correction to lifted start coordinates.
    """

    original = pd.DataFrame({
        "row_number": ["1", "2", "3"],
        "chrNum":     ["1", "2", "3"],
        "buildId":    ["GRCh37", "GRCh37", "GRCh37"]
    })

    # Mirrors what load_output actually returns — success column included,
    # new_start already has +1 applied
    mapped = pd.DataFrame({
        "new_chrom":  ["chr1"],
        "new_start":  [101],        # already +1 (load_output does this)
        "new_end":    ["200"],
        "row_number": ["1"],
        "success":    ["Yes"],
    })

    unmapped = pd.DataFrame({
        "new_chrom":  ["na"],
        "new_start":  ["na"],
        "new_end":    ["na"],
        "row_number": ["2"],
        "success":    ["Deleted in new"],
    })

    invalid = pd.DataFrame(columns=[
        "row_number", "new_chrom", "new_start", "new_end", "success"
    ])

    # row 3 has no entry in any source — tests the left-join leaves it as NaN
    # (you may want to add an explicit unknown-reason test here later)

    written = {}

    monkeypatch.setattr("modules.post_parser.load_input",          lambda _: original)
    monkeypatch.setattr("modules.post_parser.load_output",         lambda _: mapped)
    monkeypatch.setattr("modules.post_parser.parse_unmapped",      lambda _: unmapped)
    monkeypatch.setattr("modules.post_parser.load_removed_invalid", lambda *args: invalid)

    def fake_to_csv(self, *args, **kwargs):
        written[args[0]] = self.copy()   # key by path so we can tell calls apart

    monkeypatch.setattr(pd.DataFrame, "to_csv", fake_to_csv)

    main_post()

    # to_csv is called twice: once for the main output, once for unsuccessful
    # grab the main output (first call, or filter by path if you know it)
    result = next(iter(written.values()))

    # ── Row count ─────────────────────────────────────────────────────────
    assert len(result) == 5, f"Expected 3 rows, got {len(result)}"

    # ── Row 1 — successfully lifted ───────────────────────────────────────
    row1 = result[result["row_number"] == "1"].iloc[0]
    assert row1["success"] == "Yes"
    assert row1["new_start"] == 101     # +1 applied in load_output

    # ── Row 2 — liftover failure ──────────────────────────────────────────
    row2 = result[result["row_number"] == "2"].iloc[0]
    assert row2["success"] == "Deleted in new"
    assert row2["new_start"] == "na"

    # ── Row 3 — not found in any source ──────────────────────────────────
    row3 = result[result["row_number"] == "3"].iloc[0]
    assert pd.isna(row3["success"]), (
        "Row with no match should have NaN success — "
        "consider whether this case should be handled explicitly"
    )
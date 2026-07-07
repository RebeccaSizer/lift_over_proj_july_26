
from modules.post_parser import (load_input,
                                 load_output,
                                 load_removed_invalid,
                                 parse_unmapped,
                                 add_occurrence_index,
                                 main_post)
import pandas as pd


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
        "chr1\t100\t200\tID1\n"
        "chr2\t300\t400\tID2\n"
    )

    df = load_output(bed)

    assert list(df.columns) == [
        "new_chrom",
        "new_start",
        "new_end",
        "UniqueID"
    ]

    assert len(df) == 2
    assert df.iloc[0]["UniqueID"] == "ID1"


# Test parsing unmapped file
def test_parse_unmapped(tmp_path):

    unmapped = tmp_path / "unmapped.bed"

    unmapped.write_text(
        "#Deleted in new\n"
        "chr1\t100\t200\tID1\n"
        "#Partially deleted\n"
        "chr2\t300\t400\tID2\n"
    )

    df = parse_unmapped(unmapped)

    assert len(df) == 2

    assert df.iloc[0]["UniqueID"] == "ID1"
    assert df.iloc[0]["reason"] == "Deleted in new"

    assert df.iloc[1]["UniqueID"] == "ID2"
    assert df.iloc[1]["reason"] == "Partially deleted"


# Test load invalid lines
def test_load_removed_invalid(tmp_path):

    invalid = tmp_path / "invalid.txt"

    invalid.write_text(
        "{'UniqueID': 'ID1'}\n"
        "{'UniqueID': 'ID2'}\n"
    )

    ids = load_removed_invalid(
        invalid,
        "UniqueID"
    )

    assert ids == {"ID1", "ID2"}


# Test adding occurance index
def test_add_occurrence_index():

    df = pd.DataFrame({
        "UniqueID": ["A", "A", "B", "A"]
    })

    result = add_occurrence_index(df, "UniqueID")

    assert list(result["_occurrence"]) == [0, 1, 0, 2]


# Test main_post
def test_main_post_merges_successfully(monkeypatch):

    original = pd.DataFrame({
        "UniqueID": ["ID1", "ID2"],
        "chrNum": [1, 2],
        "buildId": ["GRCH37", "GRCH37"]
    })

    mapped = pd.DataFrame({
        "buildId": ["GRCH37"],
        "UniqueID": ["ID1"],
        "new_start": ["100"],
        "new_end": ["200"],
        "new_chrom": ["chr1"]
    })

    unmapped = pd.DataFrame({
        "UniqueID": ["ID2"],
        "reason": ["Deleted in new"]
    })

    written = {}

    monkeypatch.setattr(
        "modules.post_parser.load_input",
        lambda _: original
    )

    monkeypatch.setattr(
        "modules.post_parser.load_output",
        lambda _: mapped
    )

    monkeypatch.setattr(
        "modules.post_parser.parse_unmapped",
        lambda _: unmapped
    )

    monkeypatch.setattr(
        "modules.post_parser.load_removed_invalid",
        lambda *args: set()
    )

    def fake_to_csv(self, *args, **kwargs):
        written["df"] = self.copy()

    monkeypatch.setattr(
        pd.DataFrame,
        "to_csv",
        fake_to_csv
    )

    main_post()

    result = written["df"]

    assert len(result) == 2

    assert result.loc[0, "success"] == "Yes"
    assert result.loc[0, "new_start"] == 101 #add one as one based
    assert result.loc[1, "success"] == "Deleted in new"

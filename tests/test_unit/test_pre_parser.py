import pandas as pd
import pytest
from modules.pre_parser import check_start_end, load_csv, main_pre

#first check the load_csv function - check the df has the correct columns
def test_correct_headings(tmp_path):
    
    csv_file = tmp_path / "test.csv"
    
    df = pd.DataFrame({
        "chrNum": [1],
        "startpos": [100],
        "endpos": [200],
        "sampleID": ["ABC123"],
        "sampleName": ["test"],
        "arrayType": ["A"],
        "changeType": ["gain"],
        "assessment": ["pass"],
        "logRatio_raw": [0.2],
        "copyNumber": [2],
        "sample_sex": ["F"],
        "buildId": ["GRCh37"],
        "UniqueID": "ABC123_100_200"
        })

    df.to_csv(csv_file, index=False)

    expected_columns = [
        "chrNum",
        "startpos",
        "endpos",
        "sampleID",
        "sampleName",
        "arrayType",
        "changeType",
        "assessment",	
        "logRatio_raw",
        "copyNumber",
        "sample_sex",
        "buildId",
        "UniqueID",
    ]

    print(list(df.columns))
    
    assert list(df.columns) == expected_columns

#check UniqueID generation
def test_unique_id_created(tmp_path):

    csv_file = tmp_path / "test.csv"

    df = pd.DataFrame({
        "chrNum": [1],
        "startpos": [100],
        "endpos": [200],
        "sampleID": ["ABC123"],
        "sampleName": ["test"],
        "arrayType": ["A"],
        "changeType": ["gain"],
        "copyNumber": [3],
        "assessment": ["pass"],
        "logRatio_raw": [0.2],
        "sample_sex": ["F"],
        "buildId": ["GRCh37"]
    })

    df.to_csv(csv_file, index=False)

    result = load_csv(csv_file)

    assert result.loc[0, "UniqueID"] == "ABC123_100_200"

#check conversion to 0-based from 1-based
def test_bed_coordinate_conversion(tmp_path):

    csv_file = tmp_path / "test.csv"

    df = pd.DataFrame({
        "chrNum": [1],
        "startpos": [100],
        "endpos": [200],
        "sampleID": ["ABC123"],
        "sampleName": ["test"],
        "arrayType": ["A"],
        "changeType": ["gain"],
        "copyNumber": [3],
        "assessment": ["pass"],
        "logRatio_raw": [0.2],
        "sample_sex": ["F"],
        "buildId": ["GRCh37"]
        })

    df.to_csv(csv_file, index=False)

    result = load_csv(csv_file)

    assert result.loc[0, "startpos"] == 99

#check chromosome formatting
def test_chr_prefix_added(tmp_path):

    csv_file = tmp_path / "test.csv"

    df = pd.DataFrame({
        "chrNum": [1],
        "startpos": [100],
        "endpos": [200],
        "sampleID": ["ABC123"],
        "sampleName": ["test"],
        "arrayType": ["A"],
        "changeType": ["gain"],
        "copyNumber": [3],
        "assessment": ["pass"],
        "logRatio_raw": [0.2],
        "sample_sex": ["F"],
        "buildId": ["GRCh37"]
        })

    df.to_csv(csv_file, index=False)

    result = load_csv(csv_file)

    assert result.loc[0, "chrNum"] == "chr1"

#check that non-valid rows are removed
def test_check_start_end_removes_invalid_rows():

    df = pd.DataFrame({
        "startpos": [100, 200, 300],
        "endpos": [150, 200, 250]
    })

    result = check_start_end(df)

    assert len(result) == 1
    assert result.iloc[0]["startpos"] == 100


#test valid rows remain present
def test_check_start_end_removes_invalid_rows():

    df = pd.DataFrame({
        "startpos": [100, 200, 300],
        "endpos": [150, 200, 250]
    })

    result = check_start_end(df)

    assert len(result) == 1
    assert result.iloc[0]["startpos"] == 100

def test_main_pre_creates_files(monkeypatch, tmp_path):
    # Test data
    df = pd.DataFrame({
        "chrNum": [1, 2],
        "startpos": [100, 200],
        "endpos": [150, 250],
        "buildId": ["NCBI36", "GRCh37"],
        "UniqueID": ["id1", "id2"],
        "sampleID": ["s1", "s2"]
    })

    # Mock helper functions
    monkeypatch.setattr(
        "modules.pre_parser.load_csv",
        lambda _: df
    )

    monkeypatch.setattr(
        "modules.pre_parser.validate_row",
        lambda x: None
    )

    monkeypatch.setattr(
        "modules.pre_parser.check_start_end",
        lambda x: x
    )

    monkeypatch.setattr(
        "modules.pre_parser.output_dir",
        str(tmp_path)
    )

    # Run
    main_pre()

    # Check files exist
    assert (tmp_path / "CytoSure_Legacy_NCBI36_ucsc.bed").exists()
    assert (tmp_path / "CytoSure_Legacy_GRCh37_ucsc.bed").exists()
    assert (tmp_path / "CytoSure_Legacy_NCBI36_full.bed").exists()
    assert (tmp_path / "CytoSure_Legacy_GRCh37_full.bed").exists()

    ncbi = pd.read_csv(
        tmp_path / "CytoSure_Legacy_NCBI36_full.bed",
        sep="\t"
    )
    grch37 = pd.read_csv(
        tmp_path / "CytoSure_Legacy_GRCh37_full.bed",
        sep="\t"
    )

    assert len(ncbi) == 1
    assert len(grch37) == 1

    assert ncbi["buildId"].iloc[0] == "NCBI36"
    assert grch37["buildId"].iloc[0] == "GRCh37"



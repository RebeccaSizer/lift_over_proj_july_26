from pathlib import Path
from modules.ucsc_liftover import run_ucsc
from modules import config


def test_run_ucsc_builds_correct_command_37(monkeypatch):
    calls = {}

    def fake_run(cmd, check):
        calls["cmd"] = cmd
        calls["check"] = check

    monkeypatch.setattr(
        "modules.ucsc_liftover.subprocess.run",
        fake_run
    )

    lifted, unmapped = run_ucsc("input.bed", 37)

    assert calls["check"] is True

    assert calls["cmd"] == [
        "liftOver",
        "input.bed",
        config.CHAIN_FILE_37,
        str(config.OUTDIR / "ucsc_lifted_grch_37.bed"),
        str(config.OUTDIR / "ucsc_unmapped_grch_37.bed"),
        "-bedPlus=3",
        "-minMatch=0.95"
    ]

    assert lifted == config.OUTDIR / "ucsc_lifted_grch_37.bed"
    assert unmapped == config.OUTDIR / "ucsc_unmapped_grch_37.bed"



def test_run_ucsc_builds_correct_command_36(monkeypatch):
    calls = {}

    def fake_run(cmd, check):
        calls["cmd"] = cmd
        calls["check"] = check

    monkeypatch.setattr(
        "modules.ucsc_liftover.subprocess.run",
        fake_run
    )

    lifted, unmapped = run_ucsc("input.bed", 36)

    assert calls["check"] is True

    assert calls["cmd"] == [
        "liftOver",
        "input.bed",
        config.CHAIN_FILE_36,
        str(config.OUTDIR / "ucsc_lifted_ncbi_36.bed"),
        str(config.OUTDIR / "ucsc_unmapped_ncbi_36.bed"),
        "-bedPlus=3",
        "-minMatch=0.95"
    ]

    assert lifted == config.OUTDIR / "ucsc_lifted_ncbi_36.bed"
    assert unmapped == config.OUTDIR / "ucsc_unmapped_ncbi_36.bed"
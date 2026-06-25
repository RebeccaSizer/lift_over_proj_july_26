from pathlib import Path
from modules.ucsc_liftover import run_ucsc
from modules import config


def test_run_ucsc_builds_correct_command(monkeypatch):
    calls = {}

    def fake_run(cmd, check):
        calls["cmd"] = cmd
        calls["check"] = check

    monkeypatch.setattr(
        "modules.ucsc_liftover.subprocess.run",
        fake_run
    )

    lifted, unmapped = run_ucsc("input.bed")

    assert calls["check"] is True

    assert calls["cmd"] == [
        "liftOver",
        "input.bed",
        config.CHAIN_FILE,
        str(config.OUTDIR / "ucsc_lifted.bed"),
        str(config.OUTDIR / "ucsc_unmapped.bed"),
        "-bedPlus=3",
        "-minMatch=0.95"
    ]

    assert lifted == config.OUTDIR / "ucsc_lifted.bed"
    assert unmapped == config.OUTDIR / "ucsc_unmapped.bed"
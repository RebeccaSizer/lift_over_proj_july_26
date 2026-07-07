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
            str(config.OUTDIR / config.MAPPED_BED_37),
            str(config.OUTDIR / config.UNMAPPED_BED_37),
            "-bedPlus=3",
            "-minMatch=0.80"
        ]

    assert lifted == config.OUTDIR / config.MAPPED_BED_37
    assert unmapped == config.OUTDIR / config.UNMAPPED_BED_37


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
        str(config.OUTDIR / config.MAPPED_BED_36),
        str(config.OUTDIR / config.UNMAPPED_BED_36),
        "-bedPlus=3",
        "-minMatch=0.80"
    ]

    assert lifted == config.OUTDIR / config.MAPPED_BED_36
    assert unmapped == config.OUTDIR / config.UNMAPPED_BED_36

"""Exercise optional evidence discovery and both rendering paths without changing the archive."""

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def plots(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "manuscript/figures"))
    import build_all_figures
    import plotting

    return build_all_figures.FIGURES, plotting


def test_six_plates_from_core_archive_alone(plots, tmp_path, monkeypatch):
    modules, plotting = plots
    for path in ("findings_ledger.json", "tier1_public", "tier2_probes",
                 "decision_impact", "certificates", "codex_w5"):
        (tmp_path / path).symlink_to(ROOT / "evidence" / path)
    source = plotting.Evidence
    monkeypatch.setattr(plotting, "Evidence", lambda: source(tmp_path))
    assert len(modules) == 6
    for module in modules:
        plate = module.build()
        plate.check()
        assert plate.data.used
        assert not any(f"codex_w{i}/" in name for i in range(1, 5) for name in plate.data.used)
        plotting.plt.close(plate.fig)


def test_replay_uses_matching_slots_and_counts_joint_pass_separately(plots):
    modules, _ = plots
    data = json.loads((ROOT / "evidence/tier2_probes/gpu_g2_cofold_fda_audit.json").read_bytes())
    n, points = modules[4].replay_curve(data)
    assert points[0] == (7, 4) and points[-1] == (n, 11)
    assert len(points) == 1 + data["summary_by_mode"]["boltz2_default"]["stereo_corrupted"]
    data["records"] = data["records"][1:]
    with pytest.raises(ValueError):
        modules[4].replay_curve(data)


def test_compatible_peer_file_supersedes_missing_or_partial_input(plots, tmp_path):
    modules, plotting = plots
    folder = tmp_path / "codex_w1"
    folder.mkdir()
    (folder / "pending.json").write_text("{")
    (folder / "other.json").write_text('{"status":"pending"}')
    data = json.loads((ROOT / "evidence/tier2_probes/gpu_g2_cofold_fda_audit.json").read_bytes())
    # Synthetic wall times test the optional seconds scale only. Nothing is exported.
    for i, mode in enumerate(modules[4].MODES, 1):
        data["summary_by_mode"][mode]["elapsed_s"] = float(i)
    (folder / "test.json").write_text(json.dumps(data))
    plate = plotting.Plate(434)
    plate.data = plotting.Evidence(tmp_path)
    modules[4].selective(plate)
    assert list(plate.data.used) == ["evidence/codex_w1/test.json"]
    assert any(label.get_text() == "Projected runtime (s)" for label in plate.labels)
    plate.check()
    plotting.plt.close(plate.fig)


def test_plot_checks_reject_cropped_overlapping_and_missing_values(plots):
    _, plotting = plots
    p = plotting.Plate(100)
    with pytest.raises(ValueError, match="Non-finite"):
        p.text(50, 50, "NaN")
    p.text(10, 10, "first label")
    p.text(10, 10, "second label")
    with pytest.raises(ValueError, match="overlaps"):
        p.check()
    p.text(-20, 10, "off page")
    with pytest.raises(ValueError, match="Clipped"):
        p.check()
    plotting.plt.close(p.fig)

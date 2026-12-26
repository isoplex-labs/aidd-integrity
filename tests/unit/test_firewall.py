"""Exercise every scanner rule using ephemeral in-memory matches from the policy itself."""

import re
import runpy
from pathlib import Path

RULES = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/audit_firewall.py"))


def test_every_forbidden_category_and_path_is_scanned(tmp_path, monkeypatch):
    candidates = ["track" + str(4), "GPU" + " " + str(2)]
    patterns = RULES["FORBIDDEN_PATTERNS"] + [("private_host_path", RULES["PRIVATE_HOST_PATH_RE"])]
    # Keep private identifiers inside the original scanner. Never persist them in fixtures.
    samples = []
    for _, pattern in patterns:
        alternatives = re.findall(r"[/a-zA-Z0-9_]+", pattern.pattern.replace(r"\b", ""))
        samples.append(next(s for s in candidates + alternatives if pattern.search(s)))
    (tmp_path / "README.md").touch()
    monkeypatch.setattr(Path, "read_text", lambda *_args, **_kwargs: "\n".join(samples))
    hits = RULES["scan_repo"](tmp_path)
    assert {h.split("[")[1].split("]")[0] for h in hits} == {k for k, _ in patterns}


def test_firewall_scans_capsule_and_leaves_public_labels_alone(tmp_path, monkeypatch):
    (tmp_path / "repro").mkdir()
    path = tmp_path / "repro" / "manifest.json"
    path.write_text('{"workload": "PDB 3HTB", "method": "GPU4PySCF"}')
    assert RULES["scan_repo"](tmp_path) == []
    (tmp_path / "scripts").mkdir()
    p = tmp_path / "scripts" / "example.py"
    p.touch()
    read = Path.read_text
    monkeypatch.setattr(Path, "read_text", lambda self, **kw: "Track" + "_9" if self == p else read(self, **kw))
    assert RULES["scan_repo"](tmp_path, include_scripts=False) == []
    assert len(RULES["scan_repo"](tmp_path)) == 1

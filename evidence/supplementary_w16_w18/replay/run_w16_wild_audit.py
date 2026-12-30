#!/usr/bin/env python3
"""W16: In-the-Wild Public Scientific Codebase Vulnerability Prevalence Audit.

Queries GitHub Code Search via authenticated `gh api` across 8 concrete P1-P4
configuration and format-seam patterns in independent public repositories
(excluding upstream packages themselves and forks), deduplicated at repository
level (`owner/repo`), and computes exact prevalence + 95% Wilson confidence intervals.
"""
from __future__ import annotations

import base64
import hashlib
import json
import math
import re
import subprocess
import time
import urllib.parse
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR.mkdir(parents=True, exist_ok=True)

EXCLUDED_OWNERS = {
    "isoplex-labs",
    "jwohlwend",
    "boltz-community",
    "acesuit",
    "dptech-corp",
    "maabuu",
    "martinbuttenschoen",
    "facebookresearch",
    "chemprop",
    "openfreeenergy",
    "parmed",
    "amber-md",
    "gnina",
    "forlilab",
    "chemosim-lab",
    "gromacs",
    "openmm",
    "bytedance",
    "chaidiscovery",
    "pyscf",
    "gpu4pyscf",
}


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) / n) + (z * z / (4.0 * n * n)))
    return (max(0.0, center - half), min(1.0, center + half))


def gh_get_json(endpoint: str, retries: int = 3) -> dict | None:
    for attempt in range(retries):
        proc = subprocess.run(
            ["gh", "api", endpoint],
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0:
            try:
                return json.loads(proc.stdout)
            except Exception:
                return None
        stderr = proc.stderr.lower()
        if "rate limit" in stderr or "secondary rate" in stderr or "403" in stderr:
            time.sleep(15 * (attempt + 1))
            continue
        time.sleep(2)
    return None


def search_code_items(query: str, max_pages: int = 2, per_page: int = 50) -> list[dict]:
    items: list[dict] = []
    for page in range(1, max_pages + 1):
        q_enc = urllib.parse.quote(query)
        data = gh_get_json(f"search/code?q={q_enc}&per_page={per_page}&page={page}")
        time.sleep(6.8)  # Stay strictly within 10 code-search req/min
        if not data or "items" not in data:
            break
        batch = data["items"]
        items.extend(batch)
        if len(batch) < per_page:
            break
    return items


def fetch_file_text(repo_full: str, path: str, ref_url: str | None = None) -> str | None:
    endpoint = f"repos/{repo_full}/contents/{urllib.parse.quote(path)}"
    if ref_url and "ref=" in ref_url:
        ref = ref_url.split("ref=")[-1].split("&")[0]
        endpoint += f"?ref={ref}"
    data = gh_get_json(endpoint)
    if not data or not isinstance(data, dict):
        return None
    if data.get("encoding") == "base64" and data.get("content"):
        try:
            raw = base64.b64decode(data["content"])
            return raw.decode("utf-8", errors="replace")
        except Exception:
            return None
    return None


AUDITS = [
    {
        "id": "W16-P1-MACE-FP32",
        "pathology": "P1",
        "label_zh": "MACE-OFF 有机势显式设为 FP32（水合大体系越界隐患）",
        "label_en": "MACE-OFF explicit float32 without FP64 E0 readout",
        "query": "mace_off default_dtype language:Python",
        "classify": lambda txt: (
            "vulnerable"
            if re.search(r'default_dtype\s*=\s*["\']float32["\']', txt)
            and "float64" not in txt
            else ("guarded" if re.search(r'default_dtype\s*=\s*["\']float64["\']', txt) else "skip")
        ),
    },
    {
        "id": "W16-P2-PARMCHK2-GAFF2",
        "pathology": "P4",
        "label_zh": "AmberTools parmchk2 传字符串 -s gaff2（24.6% 随机退回 GAFF1）",
        "label_en": "AmberTools parmchk2 -s gaff2 string flag vs numeric -s 2",
        "query": "parmchk2 gaff2",
        "classify": lambda txt: (
            "vulnerable"
            if re.search(r"parmchk2[^\n]*-s\s+['\"]?gaff2\b", txt, re.I)
            else ("guarded" if re.search(r"parmchk2[^\n]*-s\s+['\"]?2\b", txt) else "skip")
        ),
    },
    {
        "id": "W16-P2-UMA-CHARGE",
        "pathology": "P2",
        "label_zh": "FairChem UMA 调用未显式写入 atoms.info['charge']/['spin']",
        "label_en": "FairChem UMA calculator without atoms.info charge/spin",
        "query": "FAIRChemCalculator language:Python",
        "classify": lambda txt: (
            "skip"
            if "FAIRChemCalculator" not in txt
            else (
                "guarded"
                if re.search(r'\.info\s*(\[\s*["\']charge["\']|\.update\(\s*\{[^}]*["\']charge["\']|\.get\(\s*["\']charge["\'])', txt)
                else "vulnerable"
            )
        ),
    },
    {
        "id": "W16-P2-GNINA-SEAM",
        "pathology": "P2",
        "label_zh": "GNINA 重打分直接喂裸 PDBQT 或 OpenBabel 转换（未用 Meeko 模板还原）",
        "label_en": "GNINA rescoring fed raw PDBQT or OpenBabel SDF without Meeko template",
        "query": "gnina score_only pdbqt",
        "classify": lambda txt: (
            "skip"
            if "gnina" not in txt.lower()
            else (
                "guarded"
                if ("mk_export" in txt or "RDKitMolCreate" in txt or "meeko" in txt.lower())
                and "obabel" not in txt.lower()
                else (
                    "vulnerable"
                    if (".pdbqt" in txt.lower() or "obabel" in txt.lower() or "openbabel" in txt.lower())
                    else "skip"
                )
            )
        ),
    },
    {
        "id": "W16-P3-POSEBUSTERS-PROSPECTIVE",
        "pathology": "P3",
        "label_zh": "PoseBusters 前瞻 mol/dock 模式未附加输入 SMILES 立体构型核验",
        "label_en": "PoseBusters prospective mol/dock without input-SMILES stereo check",
        "query": "PoseBusters config dock language:Python",
        "classify": lambda txt: (
            "skip"
            if "PoseBusters" not in txt
            else (
                "skip"
                if re.search(r'config\s*=\s*["\']redock["\']', txt)
                else (
                    "guarded"
                    if (
                        "mol_true" in txt
                        or "useChirality=True" in txt
                        or "FindMolChiralCenters" in txt
                        or "MolToInchiKey" in txt
                    )
                    else (
                        "vulnerable"
                        if re.search(r'config\s*=\s*["\'](dock|mol)["\']', txt)
                        else "skip"
                    )
                )
            )
        ),
    },
    {
        "id": "W16-P3-BOLTZ-POTENTIALS",
        "pathology": "P3",
        "label_zh": "Boltz 共折叠推理未开启 --use_potentials 物理势引导",
        "label_en": "boltz predict invoked without --use_potentials stereo guidance",
        "query": "\"boltz predict\"",
        "classify": lambda txt: (
            "skip"
            if "boltz predict" not in txt
            else ("guarded" if "--use_potentials" in txt or "use_potentials" in txt else "vulnerable")
        ),
    },
    {
        "id": "W16-P4-UNIDOCK-OMP",
        "pathology": "P4",
        "label_zh": "Uni-Dock 脚本未锁定 OMP_NUM_THREADS=1（多线程解析竞态）",
        "label_en": "Uni-Dock workflow without OMP_NUM_THREADS=1 lock",
        "query": "unidock gpu_batch_ligand",
        "classify": lambda txt: (
            "skip"
            if "unidock" not in txt.lower()
            else ("guarded" if re.search(r"OMP_NUM_THREADS\s*=\s*['\"]?1\b", txt) else "vulnerable")
        ),
    },
    {
        "id": "W16-P4-GROMACS-TUNEPME",
        "pathology": "P4",
        "label_zh": "GROMACS mdrun GPU 运行未显式指定 -notunepme 锁定 PME 网格",
        "label_en": "gmx mdrun GPU workflow without explicit -notunepme Hamiltonian lock",
        "query": "\"gmx mdrun\" \"-nb gpu\"",
        "classify": lambda txt: (
            "skip"
            if "mdrun" not in txt
            else ("guarded" if "-notunepme" in txt or "-tunepme no" in txt else "vulnerable")
        ),
    },
]


def main() -> int:
    all_records: list[dict] = []
    summary_rows: list[dict] = []

    for spec in AUDITS:
        aid = spec["id"]
        print(f"[W16] Auditing {aid} ({spec['query']})...", flush=True)
        items = search_code_items(spec["query"], max_pages=2, per_page=50)
        seen_repos: set[str] = set()
        n_vuln = 0
        n_guard = 0
        for it in items:
            repo_info = it.get("repository", {})
            full_name = repo_info.get("full_name", "")
            if not full_name or "/" not in full_name:
                continue
            owner = full_name.split("/")[0].lower()
            if owner in EXCLUDED_OWNERS or repo_info.get("fork"):
                continue
            if full_name.lower() in seen_repos:
                continue
            path = it.get("path", "")
            # Skip obvious documentation/markdown files
            if path.lower().endswith((".md", ".rst", ".txt", ".html", ".csv")):
                continue
            txt = fetch_file_text(full_name, path, it.get("url"))
            if not txt:
                continue
            verdict = spec["classify"](txt)
            if verdict == "skip":
                continue
            seen_repos.add(full_name.lower())
            sha256 = hashlib.sha256(txt.encode("utf-8")).hexdigest()
            if verdict == "vulnerable":
                n_vuln += 1
            elif verdict == "guarded":
                n_guard += 1
            all_records.append(
                {
                    "audit_id": aid,
                    "pathology": spec["pathology"],
                    "repo": full_name,
                    "path": path,
                    "verdict": verdict,
                    "content_sha256": sha256,
                }
            )
            if len(seen_repos) >= 45:
                break

        n_total = n_vuln + n_guard
        rate = (n_vuln / n_total) if n_total else 0.0
        lo, hi = wilson_ci(n_vuln, n_total)
        row = {
            "audit_id": aid,
            "pathology": spec["pathology"],
            "label_zh": spec["label_zh"],
            "label_en": spec["label_en"],
            "query": spec["query"],
            "n_repos_evaluated": n_total,
            "n_vulnerable": n_vuln,
            "n_guarded": n_guard,
            "vulnerable_rate": round(rate, 4),
            "wilson_95_lo": round(lo, 4),
            "wilson_95_hi": round(hi, 4),
        }
        summary_rows.append(row)
        print(
            f"  -> {aid}: {n_vuln}/{n_total} ({rate:.1%}, 95% CI [{lo:.1%}, {hi:.1%}]) vulnerable across unique repos",
            flush=True,
        )

    total_eval = sum(r["n_repos_evaluated"] for r in summary_rows)
    total_vuln = sum(r["n_vulnerable"] for r in summary_rows)
    unique_repos_overall = len({r["repo"].lower() for r in all_records})

    payload = {
        "study": "W16_in_the_wild_public_codebase_prevalence_audit",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "unique_independent_repos_audited": unique_repos_overall,
        "total_repo_pattern_evaluations": total_eval,
        "total_vulnerable_evaluations": total_vuln,
        "overall_pooled_vulnerable_rate": round(total_vuln / max(total_eval, 1), 4),
        "summary_by_pattern": summary_rows,
        "records": all_records,
    }
    out_json = OUT_DIR / "w16_wild_prevalence_audit.json"
    out_json.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        f"\n[W16 COMPLETE] Unique independent repos={unique_repos_overall}, "
        f"evaluations={total_vuln}/{total_eval} ({total_vuln/max(total_eval,1):.1%}) -> {out_json}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

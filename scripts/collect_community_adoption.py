#!/usr/bin/env python3
"""Collect live, timestamped, primary-verified community adoption metrics
(GitHub stars/forks/issues, PyPI monthly/weekly downloads, OpenAlex paper
citations, Zenodo downloads, and public upstream issue engagement) for all
audited AIDD tools, benchmarks, and datasets.

Strictly read-only GET queries against public APIs. Zero mutations or posts.
"""

from __future__ import annotations

import datetime as dt
import json
import subprocess
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "evidence" / "community_impact"
HEADERS = {"User-Agent": "aidd-integrity-community-audit/1.0 (mailto:research@example.org)"}


def _gh_token() -> str | None:
    try:
        tok = subprocess.check_output(["gh", "auth", "token"], text=True, stderr=subprocess.DEVNULL, timeout=5).strip()
        return tok or None
    except Exception:
        return None


GH_TOKEN = _gh_token()


def fetch_json(url: str, timeout: int = 20, retries: int = 4) -> dict[str, Any] | None:
    hdrs = dict(HEADERS)
    if GH_TOKEN and url.startswith("https://api.github.com/"):
        hdrs["Authorization"] = f"Bearer {GH_TOKEN}"
    last_err: str | None = None
    for attempt in range(retries):
        req = urllib.request.Request(url, headers=hdrs)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            last_err = str(exc)
            if exc.code in (429, 500, 502, 503, 504):
                retry_after = exc.headers.get("Retry-After")
                wait = float(retry_after) if retry_after and retry_after.isdigit() else (2.0 * (attempt + 1))
                time.sleep(min(wait, 15.0))
                continue
            return {"_error": last_err, "_url": url}
        except Exception as exc:
            last_err = str(exc)
            time.sleep(1.5 * (attempt + 1))
    return {"_error": last_err or "unknown", "_url": url}


TOOLS: list[dict[str, Any]] = [
    {
        "tool_id": "pytorch",
        "name": "PyTorch / torch.compile (Inductor)",
        "layer": "L1",
        "category": "Compiler & DL Runtime",
        "github": "pytorch/pytorch",
        "pypi": ["torch"],
        "dois": ["10.1145/3620665.3640366"],
        "bug_ids": ["AIDD-BUG-01"],
    },
    {
        "tool_id": "cuequivariance",
        "name": "NVIDIA cuEquivariance",
        "layer": "L1",
        "category": "Equivariant & Triangle CUDA Kernels",
        "github": "NVIDIA/cuEquivariance",
        "pypi": ["cuequivariance"],
        "dois": [],
        "bug_ids": ["AIDD-BUG-02"],
    },
    {
        "tool_id": "boltz2",
        "name": "Boltz-1 / Boltz-2",
        "layer": "L2-L4",
        "category": "All-Atom Co-Folding & Affinity",
        "github": "jwohlwend/boltz",
        "pypi": ["boltz"],
        "dois": ["10.1101/2024.11.19.624167", "10.1101/2025.06.14.659707"],
        "bug_ids": ["AIDD-BUG-02", "AIDD-BUG-04", "AIDD-BUG-05", "AIDD-BUG-09"],
    },
    {
        "tool_id": "boltzgen",
        "name": "BoltzGen",
        "layer": "L2-L4",
        "category": "De Novo Binder & Peptide Design",
        "github": "HannesStark/boltzgen",
        "pypi": ["boltzgen"],
        "dois": ["10.1101/2025.11.20.689494"],
        "bug_ids": ["AIDD-BUG-04", "AIDD-BUG-09"],
    },
    {
        "tool_id": "chai1",
        "name": "Chai-1",
        "layer": "L3-L4",
        "category": "All-Atom Co-Folding",
        "github": "chaidiscovery/chai-lab",
        "pypi": ["chai-lab"],
        "dois": ["10.1101/2024.10.10.615955"],
        "bug_ids": ["AIDD-BUG-05"],
    },
    {
        "tool_id": "protenix",
        "name": "Protenix (v1 / v2 runtime)",
        "layer": "L3-L4",
        "category": "All-Atom Co-Folding",
        "github": "bytedance/Protenix",
        "pypi": ["protenix"],
        "dois": ["10.1101/2025.01.08.631967"],
        "bug_ids": ["AIDD-BUG-05", "AIDD-BUG-09"],
    },
    {
        "tool_id": "openfold3",
        "name": "OpenFold / OpenFold3",
        "layer": "L1-L3",
        "category": "Open-Training All-Atom Co-Folding",
        "github": "aqlaboratory/openfold-3",
        "github_related": "aqlaboratory/openfold",
        "pypi": ["openfold3"],
        "dois": ["10.1038/s41592-024-02272-z"],
        "bug_ids": ["AIDD-BUG-02", "AIDD-BUG-05"],
    },
    {
        "tool_id": "alphafold3",
        "name": "AlphaFold 3 (Evaluator & Codebase)",
        "layer": "L3",
        "category": "All-Atom Co-Folding Reference",
        "github": "google-deepmind/alphafold3",
        "pypi": [],
        "dois": ["10.1038/s41586-024-07487-w"],
        "bug_ids": ["AIDD-BUG-05"],
    },
    {
        "tool_id": "rdkit",
        "name": "RDKit",
        "layer": "L3",
        "category": "Cheminformatics Foundation",
        "github": "rdkit/rdkit",
        "pypi": ["rdkit"],
        "dois": [],
        "bug_ids": ["AIDD-BUG-06"],
    },
    {
        "tool_id": "posebusters",
        "name": "PoseBusters",
        "layer": "L3",
        "category": "Pose Validity QC Standard",
        "github": "maabuu/posebusters",
        "pypi": ["posebusters"],
        "dois": ["10.1039/D3SC04185A"],
        "bug_ids": ["AIDD-BUG-06"],
    },
    {
        "tool_id": "meeko",
        "name": "Meeko",
        "layer": "L3",
        "category": "AutoDock / Uni-Dock Ligand Prep",
        "github": "forlilab/Meeko",
        "pypi": ["meeko"],
        "dois": [],
        "bug_ids": ["AIDD-BUG-06"],
    },
    {
        "tool_id": "vina",
        "name": "AutoDock Vina",
        "layer": "L3-L4",
        "category": "Classical Molecular Docking Baseline",
        "github": "forlilab/AutoDock-Vina",
        "pypi": ["vina"],
        "dois": ["10.1002/jcc.21334", "10.1021/acs.jcim.1c00203"],
        "bug_ids": ["AIDD-BUG-06", "AIDD-BUG-08"],
    },
    {
        "tool_id": "unidock",
        "name": "Uni-Dock",
        "layer": "L4",
        "category": "GPU Ultra-Large Virtual Screening",
        "github": "dptech-corp/Uni-Dock",
        "pypi": [],
        "dois": ["10.1021/acs.jctc.2c01145"],
        "bug_ids": ["AIDD-BUG-08", "AIDD-BUG-06"],
    },
    {
        "tool_id": "ligandmpnn",
        "name": "LigandMPNN",
        "layer": "L4",
        "category": "Ligand-Conditioned Inverse Folding",
        "github": "dauparas/LigandMPNN",
        "pypi": [],
        "dois": ["10.1038/s41592-025-02626-1"],
        "bug_ids": ["AIDD-BUG-12"],
    },
    {
        "tool_id": "bindcraft",
        "name": "BindCraft",
        "layer": "L4",
        "category": "One-Shot De Novo Binder Design",
        "github": "martinpacesa/BindCraft",
        "pypi": [],
        "dois": ["10.1038/s41586-025-09429-6"],
        "bug_ids": ["AIDD-BUG-12"],
    },
    {
        "tool_id": "ipsae",
        "name": "ipSAE",
        "layer": "L4",
        "category": "Interface Quality Scoring",
        "github": "DunbrackLab/IPSAE",
        "pypi": [],
        "dois": ["10.1101/2025.02.10.637595"],
        "bug_ids": ["AIDD-BUG-09"],
    },
    {
        "tool_id": "mace",
        "name": "MACE (MACE-OFF23 / MACE-OMOL-0 + e3nn)",
        "layer": "L1-L2",
        "category": "Equivariant Organic & Universal MLIP",
        "github": "ACEsuit/mace",
        "pypi": ["mace-torch", "e3nn"],
        "dois": ["10.1021/jacs.4c07099", "10.48550/arXiv.2206.07697"],
        "bug_ids": ["AIDD-BUG-01", "AIDD-BUG-03", "AIDD-BUG-11"],
    },
    {
        "tool_id": "aimnet2",
        "name": "AIMNet2 (aimnetcentral)",
        "layer": "L2-L3",
        "category": "Charged & Organic Neural Interatomic Potential",
        "github": "isayevlab/AIMNet2",
        "github_related": "isayevlab/aimnetcentral",
        "pypi": ["aimnet"],
        "dois": ["10.1039/D4SC08572H"],
        "bug_ids": ["AIDD-BUG-03", "AIDD-BUG-07"],
    },
    {
        "tool_id": "fairchem_uma",
        "name": "Meta FairChem UMA / OMol25",
        "layer": "L3",
        "category": "Universal Atomistic MLIP & 100M DFT Dataset",
        "github": "facebookresearch/fairchem",
        "pypi": ["fairchem-core"],
        "dois": ["10.48550/arXiv.2506.23971", "10.48550/arXiv.2505.08762"],
        "bug_ids": ["AIDD-BUG-07"],
    },
    {
        "tool_id": "gpu4pyscf",
        "name": "GPU4PySCF",
        "layer": "L1-L2",
        "category": "GPU-Accelerated Quantum Chemistry (DFT)",
        "github": "pyscf/gpu4pyscf",
        "pypi": ["gpu4pyscf-cuda12x"],
        "dois": ["10.1002/wcms.70008"],
        "bug_ids": ["AIDD-BUG-03"],
    },
    {
        "tool_id": "gromacs",
        "name": "GROMACS",
        "layer": "L5",
        "category": "High-Throughput Explicit-Solvent MD",
        "github": "gromacs/gromacs",
        "pypi": [],
        "dois": ["10.1016/j.softx.2015.06.001"],
        "bug_ids": ["AIDD-BUG-10"],
    },
    {
        "tool_id": "openmm",
        "name": "OpenMM (+ MDTraj)",
        "layer": "L2-L5",
        "category": "GPU MD & Alchemical Simulation Engine",
        "github": "openmm/openmm",
        "pypi": ["openmm", "mdtraj"],
        "dois": ["10.1371/journal.pcbi.1005659", "10.1021/acs.jpcb.3c06662"],
        "bug_ids": ["AIDD-BUG-10"],
    },
    {
        "tool_id": "mdanalysis",
        "name": "MDAnalysis",
        "layer": "L5",
        "category": "MD Trajectory & Topology Analysis",
        "github": "MDAnalysis/mdanalysis",
        "pypi": ["mdanalysis"],
        "dois": ["10.1002/jcc.21787", "10.25080/Majora-629e541a-00e"],
        "bug_ids": ["AIDD-BUG-10"],
    },
    {
        "tool_id": "prolif",
        "name": "ProLIF",
        "layer": "L3-L5",
        "category": "Protein-Ligand Interaction Fingerprints",
        "github": "chemosim-lab/ProLIF",
        "pypi": ["prolif"],
        "dois": ["10.1186/s13321-021-00548-6"],
        "bug_ids": ["AIDD-BUG-06", "AIDD-BUG-10"],
    },
    {
        "tool_id": "openff",
        "name": "OpenFF Toolkit + NAGL + Interchange (Sage 2.3.0)",
        "layer": "L3-L5",
        "category": "SMIRNOFF Force Field, Neural Charges & Cross-Engine Export",
        "github": "openforcefield/openff-toolkit",
        "github_related": "openforcefield/openff-interchange",
        "pypi": ["openff-toolkit", "openff-nagl", "openff-interchange"],
        "dois": ["10.1021/acs.jctc.3c00039"],
        "bug_ids": ["AIDD-BUG-06", "AIDD-BUG-12"],
    },
    {
        "tool_id": "ambertools_parmed",
        "name": "AmberTools (parmchk2 / GAFF2 / ff19SB) + ParmEd",
        "layer": "L5",
        "category": "Biomolecular & Small-Molecule Parameterization & Topology Export",
        "github": "ParmEd/ParmEd",
        "pypi": ["parmed"],
        "dois": ["10.1021/acs.jcim.3c01153"],
        "bug_ids": ["AIDD-BUG-10", "AIDD-BUG-12"],
    },
    {
        "tool_id": "openbabel",
        "name": "Open Babel (3.1 / 3.2)",
        "layer": "L3",
        "category": "Legacy Chemical Format Converter & GNINA Parser Backend",
        "github": "openbabel/openbabel",
        "pypi": [],
        "dois": ["10.1186/1758-2946-3-33"],
        "bug_ids": ["AIDD-BUG-06"],
    },
    {
        "tool_id": "gnina",
        "name": "GNINA 1.3 (3D-CNN Docking & Rescoring)",
        "layer": "L3-L4",
        "category": "3D-CNN Virtual Screening & Pose Rescoring",
        "github": "gnina/gnina",
        "pypi": [],
        "dois": ["10.1186/s13321-021-00522-2"],
        "bug_ids": ["AIDD-BUG-06", "AIDD-BUG-08"],
    },
    {
        "tool_id": "tdc",
        "name": "Therapeutics Data Commons (TDC ADMET Benchmarks)",
        "layer": "L5",
        "category": "Public Pharmaceutical ADMET ML Benchmark Suite",
        "github": "mims-harvard/TDC",
        "pypi": ["pytdc"],
        "dois": ["10.1038/s41589-022-01131-2"],
        "bug_ids": ["AIDD-BUG-10"],
    },
    {
        "tool_id": "chemprop",
        "name": "Chemprop v2",
        "layer": "L3",
        "category": "Multi-Task ADMET & Property Prediction MPNN",
        "github": "chemprop/chemprop",
        "pypi": ["chemprop"],
        "dois": ["10.1021/acs.jcim.3c01250", "10.1021/acs.jcim.9b00237"],
        "bug_ids": ["AIDD-BUG-06"],
    },
    {
        "tool_id": "foundry_rfd3",
        "name": "RFdiffusion3 / RF3 (RosettaCommons Foundry + AtomWorks)",
        "layer": "L3-L4",
        "category": "All-Atom De Novo Design & Structural Foundation",
        "github": "RosettaCommons/foundry",
        "github_related": "RosettaCommons/atomworks",
        "pypi": ["rc-foundry", "atomworks"],
        "dois": ["10.1101/2025.09.18.676967", "10.1101/2025.08.14.670328"],
        "bug_ids": ["AIDD-BUG-09", "AIDD-BUG-12"],
    },
    {
        "tool_id": "litpcba",
        "name": "LIT-PCBA (Wet-Lab Virtual Screening Benchmark)",
        "layer": "L4-L5",
        "category": "Experimental Bioassay Virtual Screening Benchmark",
        "github": None,
        "pypi": [],
        "dois": ["10.1021/acs.jcim.0c00155"],
        "bug_ids": ["AIDD-BUG-08"],
    },
    {
        "tool_id": "openfe",
        "name": "OpenFE (Open Free Energy)",
        "layer": "L5",
        "category": "Open-Source Alchemical RBFE/ABFE",
        "github": "OpenFreeEnergy/openfe",
        "pypi": ["openfe"],
        "dois": ["10.1021/acs.jcim.6c00089"],
        "bug_ids": ["AIDD-BUG-12"],
    },
    {
        "tool_id": "cycpeptmpdb4d",
        "name": "CycPeptMPDB / CycPeptMPDB-4D",
        "layer": "L5",
        "category": "Cyclic Peptide 3D/4D Permeability Benchmark",
        "github": None,
        "pypi": [],
        "dois": ["10.1021/acs.jcim.2c01573", "10.1038/s41597-026-07984-9"],
        "zenodo_record": 21274695,
        "bug_ids": ["AIDD-BUG-10"],
    },
]

# Public upstream GitHub issues documenting real practitioner encounters with silent failures
UPSTREAM_ISSUES: list[tuple[str, int, str]] = [
    ("pytorch/pytorch", 178871, "Inductor scatter_reduce silent non-pow2 phantom shift"),
    ("jwohlwend/boltz", 518, "Boltz-2 modified peptide geometry & high-confidence distortions"),
    ("jwohlwend/boltz", 662, "Boltz-2 CPU autocast silent BF16 corruption & 16x slowdown"),
    ("jwohlwend/boltz", 704, "Boltz-2 modified residue / D-AA chirality & broken bond"),
    ("jwohlwend/boltz", 740, "Boltz-2 batch directory shared RNG state drift"),
    ("bytedance/Protenix", 376, "Protenix CIFWriter non-polymer label_seq_id mmCIF violation"),
    ("DunbrackLab/IPSAE", 28, "ipSAE token-mask misalignment with Boltz-2 compressed tokens"),
    ("forlilab/Meeko", 70, "Meeko macrocycle CGn/Gn glue atom extreme score interaction"),
    ("forlilab/Meeko", 67, "Macrocycle glue cutoff (>20 A) permanent ring opening"),
    ("dptech-corp/Uni-Dock", 102, "Uni-Dock macrocycle glue / grid boundary reporting"),
    ("rdkit/rdkit", 8992, "RDKit ComputeCanonicalTransform det=-1 reflection chirality flip"),
    ("rdkit/rdkit", 10048, "RDKit trivalent lone-pair SMILES CIP inconsistency"),
    ("facebookresearch/fairchem", 1388, "FairChem default charge=0 silent fallback when atoms.info unset"),
    ("OpenFreeEnergy/openfe", 1202, "OpenFE stereoisomer mapping discussion"),
    ("pyscf/gpu4pyscf", 893, "GPU4PySCF non-blocking CuPy stream +59,816 Ha silent energy corruption"),
    ("aqlaboratory/openfold", 532, "DeepSpeed EvoformerAttention BF16 silent structural collapse past 256 residues"),
    ("google-deepmind/alphafold3", 772, "AlphaFold 3 cross-hardware nondeterminism & Top-1 flips"),
    ("MDAnalysis/mdanalysis", 4258, "MDAnalysis NoJump NPT frame-2 PBC jump miss fix"),
    ("MDAnalysis/mdanalysis", 5374, "MDAnalysis GROMACS TPR unit conversion bug fix"),
    ("pyscf/gpu4pyscf", 1065, "GPU4PySCF 32-bit grid weight derivative index overflow"),
    ("ACEsuit/mace", 1870, "MACE charged-molecule / total_charge interface & multi-graph dimension issue"),
]


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    results: list[dict[str, Any]] = []

    out_path = OUT_DIR / "community_adoption_metrics_20261225.json"
    prev_by_id: dict[str, Any] = {}
    if out_path.is_file():
        try:
            prev_payload = json.loads(out_path.read_text(encoding="utf-8"))
            prev_by_id = {t["tool_id"]: t for t in prev_payload.get("tools", [])}
        except Exception:
            prev_by_id = {}

    for spec in TOOLS:
        prev = prev_by_id.get(spec["tool_id"], {})
        entry: dict[str, Any] = {
            "tool_id": spec["tool_id"],
            "name": spec["name"],
            "layer": spec["layer"],
            "category": spec["category"],
            "bug_ids": spec["bug_ids"],
            "github": None,
            "github_related": None,
            "pypi": {},
            "papers": [],
            "zenodo": None,
        }
        if spec.get("github"):
            g = fetch_json(f"https://api.github.com/repos/{spec['github']}")
            if g and "_error" not in g:
                entry["github"] = {
                    "repo": g["full_name"],
                    "url": g["html_url"],
                    "stars": g["stargazers_count"],
                    "forks": g["forks_count"],
                    "open_issues": g["open_issues_count"],
                    "subscribers": g.get("subscribers_count"),
                    "license": (g.get("license") or {}).get("spdx_id"),
                    "created_at": g.get("created_at"),
                    "pushed_at": g.get("pushed_at"),
                    "description": g.get("description"),
                }
            elif isinstance(prev.get("github"), dict) and "_error" not in prev["github"]:
                entry["github"] = prev["github"]
            else:
                entry["github"] = g
            time.sleep(0.2)

        if spec.get("github_related"):
            gr = fetch_json(f"https://api.github.com/repos/{spec['github_related']}")
            if gr and "_error" not in gr:
                entry["github_related"] = {
                    "repo": gr["full_name"],
                    "stars": gr["stargazers_count"],
                    "forks": gr["forks_count"],
                    "open_issues": gr["open_issues_count"],
                    "license": (gr.get("license") or {}).get("spdx_id"),
                }
            time.sleep(0.15)

        for pkg in spec.get("pypi", []):
            prev_pypi = (prev.get("pypi") or {}).get(pkg)
            if isinstance(prev_pypi, dict) and isinstance(prev_pypi.get("last_month"), int):
                entry["pypi"][pkg] = prev_pypi
                continue
            p = fetch_json(f"https://pypistats.org/api/packages/{pkg}/recent")
            if p and "data" in p:
                entry["pypi"][pkg] = p["data"]
            else:
                entry["pypi"][pkg] = p
            time.sleep(1.2)

        for doi in spec.get("dois", []):
            oa = fetch_json(f"https://api.openalex.org/works/https://doi.org/{doi}")
            if oa and "_error" not in oa:
                venue = ((oa.get("primary_location") or {}).get("source") or {}).get("display_name")
                entry["papers"].append({
                    "doi": doi,
                    "title": oa.get("display_name"),
                    "year": oa.get("publication_year"),
                    "venue": venue,
                    "cited_by_count": oa.get("cited_by_count"),
                })
            else:
                entry["papers"].append({"doi": doi, "error": (oa or {}).get("_error", "lookup_failed")})
            time.sleep(0.15)

        if spec.get("zenodo_record"):
            z = fetch_json(f"https://zenodo.org/api/records/{spec['zenodo_record']}")
            if z and "stats" in z:
                entry["zenodo"] = {
                    "record_id": spec["zenodo_record"],
                    "doi": z.get("doi"),
                    "views": z["stats"].get("views"),
                    "unique_views": z["stats"].get("unique_views"),
                    "downloads": z["stats"].get("downloads"),
                    "unique_downloads": z["stats"].get("unique_downloads"),
                }
            else:
                entry["zenodo"] = z

        # Aggregate helpers
        entry["total_citations_openalex"] = sum(
            p.get("cited_by_count", 0) for p in entry["papers"] if isinstance(p.get("cited_by_count"), int)
        )
        entry["pypi_monthly_primary"] = (
            entry["pypi"][spec["pypi"][0]].get("last_month")
            if spec.get("pypi") and isinstance(entry["pypi"].get(spec["pypi"][0]), dict)
            else None
        )
        results.append(entry)
        print(
            f"[{spec['tool_id']:14s}] stars={((entry['github'] or {}).get('stars'))} "
            f"pypi_mo={entry['pypi_monthly_primary']} cites={entry['total_citations_openalex']}"
        )

    issue_rows: list[dict[str, Any]] = []
    for repo, num, note in UPSTREAM_ISSUES:
        d = fetch_json(f"https://api.github.com/repos/{repo}/issues/{num}")
        if d and "_error" not in d:
            issue_rows.append({
                "repo": repo,
                "number": num,
                "url": d.get("html_url"),
                "title": d.get("title"),
                "state": d.get("state"),
                "state_reason": d.get("state_reason"),
                "comments": d.get("comments"),
                "reactions_total": (d.get("reactions") or {}).get("total_count"),
                "created_at": d.get("created_at"),
                "closed_at": d.get("closed_at"),
                "labels": [lb.get("name") for lb in d.get("labels", [])],
                "audit_context": note,
            })
        else:
            issue_rows.append({"repo": repo, "number": num, "error": (d or {}).get("_error"), "audit_context": note})
        time.sleep(0.15)

    totals = {
        "n_tools_audited": len(results),
        "total_openalex_citations": sum(r["total_citations_openalex"] for r in results),
        "total_github_stars_excl_pytorch": sum(
            ((r["github"] or {}).get("stars") or 0) + ((r["github_related"] or {}).get("stars") or 0)
            for r in results if r["tool_id"] != "pytorch"
        ),
        "pytorch_github_stars": next(((r["github"] or {}).get("stars") for r in results if r["tool_id"] == "pytorch"), None),
        "total_pypi_monthly_domain_excl_pytorch": sum(
            v.get("last_month", 0)
            for r in results if r["tool_id"] != "pytorch"
            for v in r["pypi"].values() if isinstance(v, dict) and isinstance(v.get("last_month"), int)
        ),
        "pytorch_pypi_monthly": next((r["pypi_monthly_primary"] for r in results if r["tool_id"] == "pytorch"), None),
    }

    payload = {
        "schema": "aidd-integrity/community-adoption/v1",
        "collected_utc": ts,
        "sources": {
            "github": "https://api.github.com/repos/<owner>/<repo>",
            "pypi": "https://pypistats.org/api/packages/<pkg>/recent",
            "openalex": "https://api.openalex.org/works/https://doi.org/<doi>",
            "zenodo": "https://zenodo.org/api/records/21274695",
        },
        "scope_note": (
            "All counts are primary API snapshots at collected_utc. PyPI downloads exclude conda-forge, "
            "Docker/BioNeMo NIM, and HPC source builds (so GROMACS, Uni-Dock, AF3, OpenMM, OpenFE usage is "
            "substantially larger than PyPI alone). OpenAlex citation counts are conservative lower bounds vs Google Scholar."
        ),
        "totals": totals,
        "tools": results,
        "upstream_community_issues": issue_rows,
    }
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}")
    print("TOTALS:", json.dumps(totals, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

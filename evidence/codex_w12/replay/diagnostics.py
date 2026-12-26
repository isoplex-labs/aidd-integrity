"""Keep selected runtime notices and digests without copying system-identifying log headers."""

from pathlib import Path
from hashlib import sha256
import json, re


def get(path):
    data = path.read_bytes()
    return data.decode(errors="replace"), sha256(data).hexdigest()


def main():
    logs = Path("logs")
    folds = {}
    for path in sorted([*logs.glob("fold_*.log"), *logs.glob("repeat_*.log")]):
        if not re.fullmatch(r"(fold_(A|B|C|A_common)_[0-9]+_p[0-9]+|repeat_[ABC])\.log", path.name):
            continue
        txt, sha = get(path)
        if "completed " not in txt:
            continue
        messages = dict(
            generic_bias_to_FP32=txt.count("Generic kernel expects bias to be float32"),
            shape_precludes_specific_kernel=txt.count("Can't use SM120f kernel"),
            newer_checkpoint_message=txt.count("The loaded checkpoint was produced with Lightning"),
            empty_MSA=txt.count("Found explicit empty MSA"),
            output_records=len(re.findall(r"W12 p\d+ (?:structure|affinity) ", txt)),
            failed_batches=[int(v) for v in re.findall(r"Number of failed examples:\s*(\d+)", txt)],
        )
        assert not any(messages["failed_batches"])
        folds[path.stem] = dict(sha256=sha, **messages)
    md = {}
    for path in sorted(Path("out").glob("w12_s5_*.json")):
        run = json.loads(path.read_bytes())
        job = run["job"]
        if job != run["origin"]:
            continue
        md[job] = {}
        for record in run["rows"]:
            key = record["id"]
            d = Path("work/s5") / job / key
            text, sha = get(d / "tleap.log")
            warnings = re.findall(r"Warning!\s*\n([^\n]+)", text)
            assert len(warnings) == record["ff"]["tleap_warnings"]
            close = [float(v) for v in re.findall(r"Close contact of ([\d.]+) angstroms", text)]
            nonzero = sum("unperturbed charge of the unit" in line for line in warnings)
            notes = {
                p: len(
                    re.findall(
                        r"^WARNING", get(d / (p + (".txt" if p == "em_grompp2" else ".out")))[0], re.M
                    )
                )
                for p in ["ions", "em_grompp", "em_grompp2", "md_grompp"]
            }
            messages, grompp_sha = get(d / "md_grompp.out")
            periods = re.findall(
                r"The bond in molecule-type (\S+) between atoms (.{1,80}?) has an\s+estimated oscillational period of ([\d.eE+-]+) ps",
                messages,
            )
            comments = len(re.findall(r"^NOTE \d+", messages, re.M))
            md[job][key] = dict(
                tleap_sha256=sha,
                md_grompp_sha256=grompp_sha,
                md_preprocessing_notes=comments,
                md_oscillation_notes=[
                    dict(molecule=name, bond=bond, period_ps=float(t)) for name, bond, t in periods
                ],
                initial_short_contacts=len(close),
                minimum_reported_A=min(close) if close else None,
                pre_neutralization_charge_notice=nonzero,
                other_tleap_warnings=len(warnings) - len(close) - nonzero,
                preprocessing_warnings=notes,
            )
    Path("out/w12_diagnostics.json").write_text(json.dumps(dict(fold=folds, md=md), indent=2))


if __name__ == "__main__":
    main()

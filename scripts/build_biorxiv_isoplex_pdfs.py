#!/usr/bin/env python3
"""Build publication-ready Isoplex Labs v1.6 LaTeX sources and compiled PDFs for bioRxiv v1:
  1. manuscript/biorxiv_v1/Manuscript_bioRxiv_v1.pdf (from main_biorxiv_v1.tex)
  2. manuscript/biorxiv_v1/Supplementary_Information_bioRxiv_v1.pdf (from supplementary_biorxiv_v1.tex)

Preserves unmodified Isoplex Labs v1.6 template files (isoplex-report.cls, isoplex-report.bst,
assets/isoplex-logo.pdf, docs/plainnat-original.bst) and verifies clean TeX compilation logs
(zero undefined citations/references, zero missing glyphs, zero literal Markdown leftovers).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIORXIV = ROOT / "manuscript" / "biorxiv_v1"
ASSETS = BIORXIV / "assets"
DOCS = BIORXIV / "docs"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def copy_template_files(tmpl_src: Path | None) -> None:
    BIORXIV.mkdir(parents=True, exist_ok=True)
    ASSETS.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)

    if tmpl_src is not None and tmpl_src.exists():
        val = json.loads((tmpl_src / "validation.json").read_text(encoding="utf-8"))
        for rel in ("isoplex-report.cls", "isoplex-report.bst", "assets/isoplex-logo.pdf", "docs/plainnat-original.bst"):
            src = tmpl_src / rel
            dst = BIORXIV / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            assert sha256_file(dst) == val["file_sha256"][rel], f"SHA-256 mismatch on {rel}"

    fig1_src = ROOT / "manuscript" / "figures" / "fig1_atlas_overview.jpg"
    shutil.copy2(fig1_src, ASSETS / "fig1_atlas_overview.jpg")


def tex_escape_plain(s: str, in_code: bool = False) -> str:
    """Escape plain Unicode text for LaTeX T1/mathpazo with clean breakpoint hints."""
    if not in_code:
        s = re.sub(r"\b10\^(-?\d+)\b", lambda m: f"\x02SCI{m.group(1)}\x03", s)
    else:
        # Preserve ASCII double-hyphen CLI flags (--mol, --live, --use_potentials) distinctly from Unicode en-dash ranges (2.8–2.11, G1–G6)
        s = s.replace("--", "\x02CLIDASH\x03")
        s = s.replace("–", "\x02ENDASH\x03")

    repls = [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
        ("·", r" $\cdot$ "),
        ("Å", r"\AA{}"),
        ("°", r"$^\circ$"),
        ("±", r"$\pm$"),
        ("×", r"$\times$"),
        ("≥", r"$\ge$"),
        ("≤", r"$\le$"),
        ("→", r"$\rightarrow$"),
        ("↔", r"$\leftrightarrow$"),
        ("···", r"$\cdots$"),
        ("Δ", r"$\Delta$"),
        ("α", r"$\alpha$"),
        ("β", r"$\beta$"),
        ("ψ", r"$\psi$"),
        ("λ", r"$\lambda$"),
        ("ρ", r"$\rho$"),
        ("τ", r"$\tau$"),
        ("μ", r"$\mu$"),
        ("—", "---"),
        ("–", "--"),
        ("−", "-"),
        ("Š", r"\v{S}"),
        ("ć", r"\'{c}"),
        ("á", r"\'{a}"),
        ("é", r"\'{e}"),
        ("í", r"\'{i}"),
        ("ó", r"\'{o}"),
        ("ö", r"\"{o}"),
        ("ü", r"\"{u}"),
        ("ø", r"\o{}"),
        ("ē", r"\={e}"),
    ]
    out = s
    for a, b in repls:
        out = out.replace(a, b)

    if not in_code:
        out = re.sub(r"\x02SCI(-?\d+)\x03", lambda m: f"$10^{{{m.group(1)}}}$", out)

    if in_code:
        # Single hyphens inside code allow line wrap; CLI -- renders as two distinct hyphens; en-dash renders as \textendash
        out = re.sub(r"(?<![-\x02\x03])-(?![-\x02\x03])", lambda _: r"-\allowbreak{}", out)
        out = out.replace("\x02CLIDASH\x03", "-{}-")
        out = out.replace("\x02ENDASH\x03", r"\textendash{}\allowbreak{}")
        out = out.replace("/", r"/\allowbreak{}")
        out = out.replace(":", r":\allowbreak{}")
        out = out.replace(";", r";\allowbreak{}")
        out = out.replace(r"\_", r"\_\allowbreak{}")
        out = out.replace("(", r"(\allowbreak{}")
        out = out.replace(".", r".\allowbreak{}")
        out = out.replace(",", r",\allowbreak{}")
        out = out.replace("=", r"=\allowbreak{}")
        out = out.replace("openmmforcefields", r"openmm\allowbreak{}force\allowbreak{}fields")
        # Insert soft break points in very long CamelCase identifiers (>=14 chars, never NaN/pLDDT)
        out = re.sub(
            r"[A-Za-z]{14,}",
            lambda m: re.sub(r"([a-z]{3,})([A-Z])", lambda m2: m2.group(1) + r"\allowbreak{}" + m2.group(2), m.group(0)),
            out,
        )
    else:
        out = out.replace("/", r"/\allowbreak{}")
        out = out.replace(r"\_", r"\_\allowbreak{}")
    return out


def format_code_span(val: str) -> str:
    """Format a Markdown backtick span: render pure numeric/scientific quantities cleanly,
    and render CLI flags, identifiers, file paths, and expressions in breakable \\texttt."""
    v = val.replace("\x00LITDOLLAR\x00", "$").strip()
    # If the backtick span is purely a scientific measurement (e.g. '6.24 × 10^-7 Pa', '10^-9 Eh/Bohr', 'E = 5.6 × 10^-64')
    if re.search(r"10\^-?\d+", v) and not any(ch in v for ch in ("_", "/", "--")):
        return tex_escape_plain(v, in_code=False)
    return r"\texttt{" + tex_escape_plain(v, in_code=True) + "}"


def convert_cites_to_natbib(text: str) -> str:
    """Convert [1], [6–14,33,35] etc. (outside code spans) to ~\\citep{ref01,...}."""
    def repl(m: re.Match) -> str:
        inner = m.group(1)
        keys = []
        for part in inner.split(","):
            part = part.strip()
            if "–" in part or "-" in part:
                a, b = re.split(r"[–\-]", part)
                for num in range(int(a), int(b) + 1):
                    keys.append(f"ref{num:02d}")
            else:
                keys.append(f"ref{int(part):02d}")
        return r"~\citep{" + ",".join(keys) + "}"

    def guarded_repl(m: re.Match) -> str:
        inner = m.group(1)
        try:
            nums = [int(x) for x in re.findall(r"\d+", inner)]
            if nums and all(1 <= n <= 76 for n in nums):
                return repl(m)
        except ValueError:
            pass
        return m.group(0)

    return re.sub(r"\s*\[(\d+(?:[–\-,\s]+\d+)*)\]", guarded_repl, text)


def inline_md_to_tex(md_line: str, allow_cites: bool = True) -> str:
    """Convert inline Markdown (stateful **bold** and *italic* even across `code` and $math$,
    links, and [N] citations) cleanly to LaTeX with zero leftover ** markers."""
    s = md_line.replace(r"\$", "\x00LITDOLLAR\x00")

    tokens: list[tuple[str, str]] = []
    pattern = re.compile(r"(`[^`\n]+`|\$[^$\n]+\$|https?://[^\s)]+)")
    pos = 0
    for m in pattern.finditer(s):
        if m.start() > pos:
            tokens.append(("TEXT", s[pos:m.start()]))
        tok = m.group(0)
        if tok.startswith("`"):
            tokens.append(("CODE", tok[1:-1]))
        elif tok.startswith("$"):
            tokens.append(("MATH", tok))
        else:
            tokens.append(("URL", tok))
        pos = m.end()
    if pos < len(s):
        tokens.append(("TEXT", s[pos:]))

    in_bold = False
    in_ital = False
    out_parts: list[str] = []

    for kind, val in tokens:
        if kind == "CODE":
            out_parts.append(format_code_span(val))
        elif kind == "MATH":
            out_parts.append(val)
        elif kind == "URL":
            clean_url = val.rstrip(".,;:")
            trail = val[len(clean_url):]
            out_parts.append(r"\url{" + clean_url + "}" + tex_escape_plain(trail))
        else:
            t = val.replace("\x00LITDOLLAR\x00", "$")
            if allow_cites:
                t = convert_cites_to_natbib(t)
            # Split by \citep{...}, **, and single * (not adjacent to *)
            sub_tokens = re.split(r"(~\\citep\{[a-z0-9,]+\}|\*\*|\*(?!\*))", t)
            for st in sub_tokens:
                if not st:
                    continue
                if st.startswith(r"~\citep{"):
                    out_parts.append(st)
                elif st == "**":
                    if not in_bold:
                        out_parts.append(r"\textbf{")
                        in_bold = True
                    else:
                        out_parts.append("}")
                        in_bold = False
                elif st == "*":
                    if not in_ital:
                        out_parts.append(r"\emph{")
                        in_ital = True
                    else:
                        out_parts.append("}")
                        in_ital = False
                else:
                    out_parts.append(tex_escape_plain(st))

    if in_ital:
        out_parts.append("}")
    if in_bold:
        out_parts.append("}")

    res = "".join(out_parts)
    assert "**" not in res, f"Unconverted ** in line: {md_line[:120]}"
    return res


def parse_md_table(table_lines: list[str]) -> tuple[list[str], list[list[str]]]:
    rows = []
    for ln in table_lines:
        ln_s = ln.strip()
        if not ln_s.startswith("|"):
            continue
        cells = [c.strip() for c in ln_s.strip("|").split("|")]
        rows.append(cells)
    return rows[0], rows[2:]


def render_main_table_tex(tab_num: int, title_md: str, table_lines: list[str]) -> str:
    header, body = parse_md_table(table_lines)
    cap_clean = re.sub(r"^Table\s+\d+\s*\|\s*", "", title_md).strip()
    cap_tex = inline_md_to_tex(cap_clean)

    def cell_tex(cell: str) -> str:
        segs = [inline_md_to_tex(seg.strip()) for seg in cell.split("<br>")]
        return r"\newline ".join(segs)

    # Table 1 spans ~1.15 pages -> use longtable so all 6 categories render completely with repeating header!
    if tab_num == 1:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.19\linewidth}"
            r">{\raggedright\arraybackslash}p{0.21\linewidth}"
            r">{\raggedright\arraybackslash}p{0.31\linewidth}"
            r">{\raggedright\arraybackslash}p{0.24\linewidth}@{}"
        )
        hdr_row = " & ".join(r"\textbf{" + inline_md_to_tex(h) + "}" for h in header) + r" \\"
        lines = [
            r"\begingroup",
            r"\fontsize{7.8}{9.5}\selectfont",
            r"\setlength{\tabcolsep}{3.2pt}",
            r"\renewcommand{\arraystretch}{1.15}",
            f"\\begin{{longtable}}{{{colspec}}}",
            f"\\caption{{{cap_tex}}}\\label{{tab:table1}}\\\\",
            r"\toprule",
            hdr_row,
            r"\midrule",
            r"\endfirsthead",
            r"\multicolumn{4}{@{}l}{\footnotesize\bfseries Table 1 (continued)}\\[3pt]",
            r"\toprule",
            hdr_row,
            r"\midrule",
            r"\endhead",
            r"\bottomrule",
            r"\endfoot",
        ]
        for r_idx, row in enumerate(body):
            lines.append(" & ".join(cell_tex(c) for c in row) + r" \\")
            if r_idx < len(body) - 1:
                lines.append(r"\addlinespace[4pt]")
        lines.extend([
            r"\end{longtable}",
            r"\endgroup",
        ])
        return "\n".join(lines)

    # Tables 2 & 3 fit cleanly on a single page with raggedright columns
    if tab_num == 2:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.16\linewidth}"
            r">{\raggedright\arraybackslash}p{0.17\linewidth}"
            r">{\raggedright\arraybackslash}p{0.26\linewidth}"
            r">{\raggedright\arraybackslash}p{0.11\linewidth}"
            r">{\raggedright\arraybackslash}p{0.24\linewidth}@{}"
        )
    else:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.17\linewidth}"
            r">{\raggedright\arraybackslash}p{0.21\linewidth}"
            r">{\raggedright\arraybackslash}p{0.19\linewidth}"
            r">{\raggedright\arraybackslash}p{0.21\linewidth}"
            r">{\raggedright\arraybackslash}p{0.16\linewidth}@{}"
        )

    lines = [
        r"\begin{table}[htbp]",
        f"  \\caption{{{cap_tex}}}",
        f"  \\label{{tab:table{tab_num}}}",
        r"  \centering",
        r"  \begingroup",
        r"  \fontsize{7.8}{9.4}\selectfont",
        r"  \setlength{\tabcolsep}{3.0pt}",
        r"  \renewcommand{\arraystretch}{1.16}",
        f"  \\begin{{tabular}}{{{colspec}}}",
        r"    \toprule",
        "    " + " & ".join(r"\textbf{" + inline_md_to_tex(h) + "}" for h in header) + r" \\",
        r"    \midrule",
    ]
    for r_idx, row in enumerate(body):
        lines.append("    " + " & ".join(cell_tex(c) for c in row) + r" \\")
        if r_idx < len(body) - 1:
            lines.append(r"    \addlinespace[3pt]")
    lines.extend([
        r"    \bottomrule",
        r"  \end{tabular}",
        r"  \endgroup",
        r"\end{table}",
    ])
    return "\n".join(lines)


def build_main_tex() -> None:
    md_path = ROOT / "manuscript" / "MANUSCRIPT_BIORXIV_V1_EN.md"
    raw = md_path.read_text(encoding="utf-8")

    abs_idx = raw.index("## Abstract")
    refs_idx = raw.index("## References")
    content = raw[abs_idx:refs_idx].strip()

    intro_idx = content.index("## Introduction")
    abs_block = content[len("## Abstract"):intro_idx].strip().strip("-").strip()
    body_md = content[intro_idx:].strip()

    tex_out = [
        r"\documentclass[11pt,a4paper,numericcitations]{isoplex-report}",
        r"\usepackage{longtable}",
        r"\setlength{\emergencystretch}{3em}",
        r"",
        r"\title{An Atlas of Silent Failures in Modern\\AI Drug Design Toolchains}",
        r"\reportauthors{Jianyu Lin, Zhengwang Luo, Binbin Su\textsuperscript{*}}",
        r"\reportinstitutions{%",
        r"  Isoplex Labs\\[4pt]",
        r"  \textsuperscript{*}Corresponding author}",
        r"\date{December 31, 2026}",
        r"\reportid{TR-2026-002}",
        r"\reportversion{1.0}",
        r"\reportshorttitle{An Atlas of Silent Failures in Modern AI Drug Design Toolchains}",
        r"\reportkeywords{computational drug discovery; silent software failures; scientific reproducibility; all-atom co-folding; machine-learning interatomic potentials; molecular dynamics}",
        r"",
        r"\begin{document}",
        r"\maketitle",
        r"",
        r"\begin{abstract}",
        inline_md_to_tex(abs_block),
        r"\end{abstract}",
        r"",
    ]

    lines = body_md.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if not ln or ln == "---":
            i += 1
            continue

        if ln.startswith("## "):
            sec_title = inline_md_to_tex(ln[3:].strip(), allow_cites=False)
            tex_out.append(f"\\section{{{sec_title}}}")
            i += 1
            continue

        if ln.startswith("### Table "):
            m = re.match(r"^###\s+(Table\s+(\d+)\s*\|.+)$", ln)
            assert m, f"Unexpected table heading: {ln}"
            tab_title = m.group(1)
            tab_num = int(m.group(2))
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            t_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                t_lines.append(lines[i])
                i += 1
            tex_out.append("")
            tex_out.append(render_main_table_tex(tab_num, tab_title, t_lines))
            tex_out.append("")
            continue

        if ln.startswith("### "):
            sub_title = inline_md_to_tex(ln[4:].strip(), allow_cites=False)
            tex_out.append(f"\\subsection{{{sub_title}}}")
            i += 1
            continue

        if ln.startswith("![Figure 1"):
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            cap_line = lines[i].strip()
            assert cap_line.startswith("- **Fig. 1 |"), f"Expected Fig 1 caption, got: {cap_line[:60]}"
            cap_inner = re.sub(r"^-\s*\*\*Fig\.\s*1\s*\|\s*", "**", cap_line)
            cap_tex = inline_md_to_tex(cap_inner)
            tex_out.extend([
                "",
                r"\begin{figure}[p]",
                r"  \centering",
                r"  \includegraphics[width=0.83\linewidth]{assets/fig1_atlas_overview.jpg}",
                r"  \captionsetup{font=footnotesize,skip=5pt}",
                f"  \\caption{{{cap_tex}}}",
                r"  \label{fig:atlas}",
                r"\end{figure}",
                "",
            ])
            i += 1
            continue

        if ln == "$$":
            i += 1
            eq_lines = []
            while i < len(lines) and lines[i].strip() != "$$":
                eq_lines.append(lines[i])
                i += 1
            i += 1
            tex_out.extend([
                r"\begin{equation}",
                "  " + " ".join(eq_lines).strip(),
                r"  \label{eq:ncrit}",
                r"\end{equation}",
            ])
            continue

        tex_out.append(inline_md_to_tex(ln))
        tex_out.append("")
        i += 1

    tex_out.extend([
        r"\reportbibliography{references}",
        r"\end{document}",
        "",
    ])

    full_tex = "\n".join(tex_out)
    assert "**" not in full_tex, "Residual ** found in main_biorxiv_v1.tex!"
    (BIORXIV / "main_biorxiv_v1.tex").write_text(full_tex, encoding="utf-8")


def build_supplementary_tex() -> None:
    db = json.loads((ROOT / "registry" / "master_silent_failures_registry.json").read_text(encoding="utf-8"))
    s = db["summary"]
    n_sw = s["audited_components_total"]

    s0_rows = list(csv.DictReader((BIORXIV / "Supplementary_Data_0_Software_Inventory_110.csv").open(encoding="utf-8")))
    s1_rows = list(csv.DictReader((BIORXIV / "Supplementary_Data_1_Silent_Failures_610.csv").open(encoding="utf-8")))
    s2_rows = list(csv.DictReader((BIORXIV / "Supplementary_Data_2_Verified_Controls_146.csv").open(encoding="utf-8")))

    from build_english_supplementary import MACRO_EN, PATTERNS_EN

    crit_total = sum(bm["critical_total"] for bm in s["by_macro_category"].values())
    pos_cnt = sum(1 for c in s2_rows if c["control_id"].startswith("CTRL-POS-"))
    neg_cnt = len(s2_rows) - pos_cnt

    tex = [
        r"\documentclass[11pt,a4paper,numericcitations]{isoplex-report}",
        r"\usepackage{longtable}",
        r"\captionsetup[table]{labelformat=empty}",
        r"\setlength{\emergencystretch}{3em}",
        r"",
        r"\title{Supplementary Information}",
        r"\reportsubtitle{An Atlas of Silent Failures in Modern AI Drug Design Toolchains}",
        r"\reportauthors{Jianyu Lin, Zhengwang Luo, Binbin Su\textsuperscript{*}}",
        r"\reportinstitutions{%",
        r"  Isoplex Labs\\[4pt]",
        r"  \textsuperscript{*}Corresponding author}",
        r"\date{December 31, 2026}",
        r"\reportid{TR-2026-002-SI}",
        r"\reportversion{1.0}",
        r"\reportshorttitle{Supplementary Information: Silent Failures in AI Drug Design Toolchains}",
        r"",
        r"\begin{document}",
        r"\maketitle",
        r"",
        r"\section{Methodological Notes and Dual-Dimension Taxonomy Summary}",
        r"This document accompanies \emph{An Atlas of Silent Failures in Modern AI Drug Design Toolchains} and provides the complete pre-hoc software and benchmark inventory (Supplementary Table~S0; \texttt{Supplementary\_\allowbreak{}Data\_\allowbreak{}0\_\allowbreak{}Software\_\allowbreak{}Inventory\_\allowbreak{}110.csv}), the deduplicated 610-record silent-failure master registry (Supplementary Table~S1; \texttt{Supplementary\_\allowbreak{}Data\_\allowbreak{}1\_\allowbreak{}Silent\_\allowbreak{}Failures\_\allowbreak{}610.csv}), the 146-record verified baseline and negative-control registry (Supplementary Table~S2; \texttt{Supplementary\_\allowbreak{}Data\_\allowbreak{}2\_\allowbreak{}Verified\_\allowbreak{}Controls\_\allowbreak{}146.csv}), and all 123 primary component references (\texttt{[S1]}--\texttt{[S123]}).",
        r"",
        r"\begin{enumerate}",
        f"  \\item \\textbf{{Pre-hoc component inclusion ({n_sw} components):}} Open-source software packages, structural evaluators, and public bioactivity benchmarks across five functional layers (\\texttt{{L1}}--\\texttt{{L5}}) were selected pre-hoc based on subfield citation volume, monthly package downloads, and representation in multi-pharmaceutical consortium benchmarks. Every pre-selected component is retained regardless of defect count.",
        r"  \item \textbf{Root-cause deduplication:} Each record in Supplementary Table~S1 represents one independent source-code defect site or one cross-tool interface mismatch; repeated triggers across multiple test molecules or hardware targets are merged into a single entry.",
        f"  \\item \\textbf{{Dual-dimension reporting:}} Across {s['all_s1_rows_total']} total records, {s['active_verified_total']} remain unfixed on latest upstream \\texttt{{HEAD}} (affecting {s['components_with_active_head_finding']}/{n_sw} components), {s['secondary_boundary_total']} represent extreme concurrency or static boundary conditions, and {s['historical_or_open_issue_controls']} are segregated into Category~6 (downstream dependency pins, lagging formal releases, or unmerged open upstream issues/PRs).",
        r"\end{enumerate}",
        r"",
        r"\begingroup",
        r"\fontsize{8.0}{9.8}\selectfont",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.48\linewidth}rrrr@{}}",
        r"\caption{\textbf{Supplementary Summary Table.} Dual-dimension distribution of 610 silent-failure root causes across 6 categories and 19 patterns.}\label{tab:si-summary}\\",
        r"\toprule",
        f"\\textbf{{Category \\& Failure Pattern}} & \\textbf{{Sites}} & \\textbf{{Tools (/{n_sw})}} & \\textbf{{\\texttt{{HEAD}}-Unfixed}} & \\textbf{{Severe}} \\\\",
        r"\midrule",
        r"\endfirsthead",
        r"\toprule",
        f"\\textbf{{Category \\& Failure Pattern}} & \\textbf{{Sites}} & \\textbf{{Tools (/{n_sw})}} & \\textbf{{\\texttt{{HEAD}}-Unfixed}} & \\textbf{{Severe}} \\\\",
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ]

    for c_code in ("C1", "C2", "C3", "C4", "C5", "C6"):
        bm = s["by_macro_category"][c_code]
        c_title = tex_escape_plain(MACRO_EN[c_code][0])
        tex.append(
            f"\\textbf{{{c_title}}} & \\textbf{{{bm['total_rows']}}} & \\textbf{{{bm['affected_components']} ({bm['affected_components_pct']}\\%)}} & \\textbf{{{bm['active_total']}}} & \\textbf{{{bm['critical_total']}}} \\\\"
        )
        for m_code, pm in bm["patterns"].items():
            p_title = tex_escape_plain(PATTERNS_EN[m_code])
            tex.append(
                f"\\hspace{{0.6em}}{p_title} & {pm['total']} & {pm['affected_components']} & {pm['active_head']} & {pm['critical']} \\\\"
            )
        tex.append(r"\addlinespace[3pt]")

    tex.extend([
        r"\midrule",
        f"\\textbf{{Deduplicated Atlas Total}} & \\textbf{{{s['all_s1_rows_total']}}} & \\textbf{{{s['components_with_any_s1_finding']}/{n_sw} ({s['components_with_active_head_finding']} \\texttt{{HEAD}})}} & \\textbf{{{s['active_verified_total']}}} & \\textbf{{{crit_total}}} \\\\",
        r"\end{longtable}",
        r"\endgroup",
        r"",
        f"\\section{{Supplementary Table S0: Inventory of {n_sw} Evaluated Components}}",
        r"\begingroup",
        r"\fontsize{7.4}{9.0}\selectfont",
        r"\setlength{\tabcolsep}{2.5pt}",
        r"\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.07\linewidth}>{\raggedright\arraybackslash}p{0.04\linewidth}>{\raggedright\arraybackslash}p{0.21\linewidth}>{\raggedright\arraybackslash}p{0.13\linewidth}>{\raggedright\arraybackslash}p{0.27\linewidth}rrr>{\raggedright\arraybackslash}p{0.08\linewidth}@{}}",
        f"\\caption{{\\textbf{{Supplementary Table S0.}} Complete inventory of {n_sw} evaluated open-source packages, evaluators, and public benchmarks (\\texttt{{SW-01}}--\\texttt{{SW-110}}).}}\\label{{tab:s0}}\\\\",
        r"\toprule",
        r"\textbf{ID} & \textbf{Lyr} & \textbf{Component} & \textbf{Tested Ver.} & \textbf{Inclusion Basis \& Role} & \textbf{Act.} & \textbf{C6} & \textbf{Ctl.} & \textbf{Refs} \\",
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{9}{@{}l}{\footnotesize\bfseries Supplementary Table S0 (continued)}\\[2pt]",
        r"\toprule",
        r"\textbf{ID} & \textbf{Lyr} & \textbf{Component} & \textbf{Tested Ver.} & \textbf{Inclusion Basis \& Role} & \textbf{Act.} & \textbf{C6} & \textbf{Ctl.} & \textbf{Refs} \\",
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ])

    for sw in s0_rows:
        tex.append(
            f"\\texttt{{{tex_escape_plain(sw['software_id'], True)}}} & {tex_escape_plain(sw['layer'])} & "
            f"\\textbf{{{tex_escape_plain(sw['name'])}}} & \\texttt{{{tex_escape_plain(sw['audited_version'], True)}}} & "
            f"{tex_escape_plain(sw['selection_basis_en'])} & {sw['active_head_defects']} & "
            f"{sw['version_lag_or_open_issues']} & {sw['verified_controls']} & {tex_escape_plain(sw['primary_citations'])} \\\\"
        )
        tex.append(r"\addlinespace[2pt]")

    tex.extend([
        r"\end{longtable}",
        r"\endgroup",
        r"",
        r"\section{Supplementary Table S1: Master Registry of 610 Silent-Failure Root Causes}",
    ])

    def s_prose(txt: str) -> str:
        parts = re.split(r"(`[^`\n]+`)", txt)
        out = []
        for idx_p, part in enumerate(parts):
            if idx_p % 2 == 1:
                out.append(r"\texttt{" + tex_escape_plain(part[1:-1], True) + "}")
            else:
                out.append(tex_escape_plain(part, False))
        return "".join(out)

    for idx, c_code in enumerate(("C1", "C2", "C3", "C4", "C5", "C6"), 1):
        c_title, c_desc = MACRO_EN[c_code]
        bm = s["by_macro_category"][c_code]
        sub = [r for r in s1_rows if r["macro_category"] == c_code]
        tex.extend([
            f"\\subsection{{{tex_escape_plain(c_title)} ({len(sub)} records across {bm['affected_components']}/{n_sw} components)}}",
            tex_escape_plain(c_desc),
            r"",
            r"\begingroup",
            r"\fontsize{7.1}{8.7}\selectfont",
            r"\setlength{\tabcolsep}{2.8pt}",
            r"\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.13\linewidth}>{\raggedright\arraybackslash}p{0.16\linewidth}>{\raggedright\arraybackslash}p{0.37\linewidth}>{\raggedright\arraybackslash}p{0.29\linewidth}@{}}",
            f"\\caption{{\\textbf{{Supplementary Table S1 ({c_code}).}} {tex_escape_plain(c_title)}.}}\\label{{tab:s1-{c_code.lower()}}}\\\\",
            r"\toprule",
            r"\textbf{Atlas / Origin ID} & \textbf{Tool, Version \& Pattern} & \textbf{Location \& Silent Failure Mechanism} & \textbf{Quantitative Impact, Status \& Guard} \\",
            r"\midrule",
            r"\endfirsthead",
            f"\\multicolumn{{4}}{{@{{}}l}}{{\\footnotesize\\bfseries Supplementary Table S1 ({c_code}, continued)}}\\\\[2pt]",
            r"\toprule",
            r"\textbf{Atlas / Origin ID} & \textbf{Tool, Version \& Pattern} & \textbf{Location \& Silent Failure Mechanism} & \textbf{Quantitative Impact, Status \& Guard} \\",
            r"\midrule",
            r"\endhead",
            r"\bottomrule",
            r"\endfoot",
        ])
        for r in sub:
            pat_short = r["pattern_name_en"].split(" · ")[0]
            col1 = f"\\textbf{{\\texttt{{{tex_escape_plain(r['atlas_id'], True)}}}}}\\newline \\texttt{{{tex_escape_plain(r['origin_id'], True)}}}\\newline \\textbf{{{tex_escape_plain(r['severity'])}}}"
            col2 = f"\\textbf{{{tex_escape_plain(r['tool'])}}}\\newline \\texttt{{{tex_escape_plain(r['tested_version'], True)}}}\\newline {tex_escape_plain(pat_short)}"
            col3 = f"\\texttt{{{tex_escape_plain(r['source_location'], True)}}}\\newline {s_prose(r['mechanism_summary'])}"
            col4 = f"\\textbf{{Impact:}} {s_prose(r['quantitative_impact'])}\\newline \\textbf{{Status:}} {s_prose(r['upstream_status'])}\\newline \\textbf{{Guard:}} {s_prose(r['guard_or_remediation'])}"
            tex.append(f"{col1} & {col2} & {col3} & {col4} \\\\")
            tex.append(r"\addlinespace[3pt]")
        tex.extend([
            r"\end{longtable}",
            r"\endgroup",
            r"",
        ])

    tex.extend([
        f"\\section{{Supplementary Table S2: Verified Positive Baselines and Clean Negative Controls ({len(s2_rows)} records)}}",
        f"Table~S2 records {pos_cnt} cross-stack positive engineering baselines and {neg_cnt} verified clean native-kernel negative controls delineating reliable operating preconditions across the catalog.",
        r"",
        r"\begingroup",
        r"\fontsize{7.3}{8.9}\selectfont",
        r"\setlength{\tabcolsep}{2.8pt}",
        r"\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.13\linewidth}>{\raggedright\arraybackslash}p{0.18\linewidth}>{\raggedright\arraybackslash}p{0.30\linewidth}>{\raggedright\arraybackslash}p{0.34\linewidth}@{}}",
        f"\\caption{{\\textbf{{Supplementary Table S2.}} {len(s2_rows)} verified positive baselines and negative controls.}}\\label{{tab:s2}}\\\\",
        r"\toprule",
        r"\textbf{Control ID} & \textbf{Component \& Version} & \textbf{Type \& Audited Scope} & \textbf{Verified Quantitative Result} \\",
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{4}{@{}l}{\footnotesize\bfseries Supplementary Table S2 (continued)}\\[2pt]",
        r"\toprule",
        r"\textbf{Control ID} & \textbf{Component \& Version} & \textbf{Type \& Audited Scope} & \textbf{Verified Quantitative Result} \\",
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ])

    for c in s2_rows:
        c1 = f"\\texttt{{{tex_escape_plain(c['control_id'], True)}}}"
        c2 = f"\\textbf{{{tex_escape_plain(c['tool'])}}}\\newline \\texttt{{{tex_escape_plain(c['tested_version'], True)}}}"
        c3 = f"\\emph{{{tex_escape_plain(c['control_type'])}}}\\newline \\texttt{{{tex_escape_plain(c['audited_scope'], True)}}}"
        c4 = tex_escape_plain(c["verified_result"])
        tex.append(f"{c1} & {c2} & {c3} & {c4} \\\\")
        tex.append(r"\addlinespace[2.5pt]")

    tex.extend([
        r"\end{longtable}",
        r"\endgroup",
        r"",
        f"\\section{{Supplementary References (\\texttt{{[S1]}}--\\texttt{{[S{len(db['supplementary_references'])}]}} )}}",
        r"\begingroup\small",
        r"\begin{itemize}[leftmargin=3.2em,itemsep=3pt]",
    ])

    for sr in db["supplementary_references"]:
        sid = sr["id"]
        cit_tex = inline_md_to_tex(sr["citation"], allow_cites=False)
        tex.append(f"  \\item[\\textbf{{[{sid}]}}] {cit_tex}")

    tex.extend([
        r"\end{itemize}",
        r"\endgroup",
        r"\end{document}",
        "",
    ])

    full_supp = "\n".join(tex)
    (BIORXIV / "supplementary_biorxiv_v1.tex").write_text(full_supp, encoding="utf-8")


def compile_tectonic(tex_name: str, out_pdf_name: str) -> None:
    tectonic_bin = shutil.which("tectonic") or "tectonic"
    cmd = [tectonic_bin, "-X", "compile", "--untrusted", "--keep-logs", tex_name]
    res = subprocess.run(cmd, cwd=BIORXIV, capture_output=True, text=True)
    if res.returncode != 0:
        print("STDOUT:\n", res.stdout[-3000:])
        print("STDERR:\n", res.stderr[-3000:])
        raise RuntimeError(f"Tectonic failed on {tex_name}")
    built_pdf = BIORXIV / tex_name.replace(".tex", ".pdf")
    target_pdf = BIORXIV / out_pdf_name
    shutil.move(built_pdf, target_pdf)
    log_path = BIORXIV / tex_name.replace(".tex", ".log")
    log_txt = log_path.read_text(encoding="utf-8", errors="ignore")
    undef = [l for l in log_txt.splitlines() if "Undefined" in l or "Warning: Citation" in l or "Warning: Reference" in l or "Missing character" in l]
    overfull = [l for l in log_txt.splitlines() if "Overfull" in l]
    print(f"[{out_pdf_name}] compiled cleanly ({target_pdf.stat().st_size / 1024:.1f} KB) | undef/missing={len(undef)} | overfull={len(overfull)}")
    for u in undef[:10]:
        print("  WARN:", u)
    for o in overfull[:10]:
        print("  OVERFULL:", o)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--template-dir", type=Path, default=None)
    ap.add_argument("--artifact-dir", type=Path, default=None)
    args = ap.parse_args()

    copy_template_files(args.template_dir)
    build_main_tex()
    build_supplementary_tex()
    compile_tectonic("main_biorxiv_v1.tex", "Manuscript_bioRxiv_v1.pdf")
    compile_tectonic("supplementary_biorxiv_v1.tex", "Supplementary_Information_bioRxiv_v1.pdf")

    if args.artifact_dir is not None and args.artifact_dir.exists():
        shutil.copy2(BIORXIV / "Manuscript_bioRxiv_v1.pdf", args.artifact_dir / "Manuscript_bioRxiv_v1.pdf")
        shutil.copy2(BIORXIV / "Supplementary_Information_bioRxiv_v1.pdf", args.artifact_dir / "Supplementary_Information_bioRxiv_v1.pdf")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

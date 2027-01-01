#!/usr/bin/env python3
"""Build publication-ready Isoplex Labs v1.6 LaTeX sources and compiled PDFs for bioRxiv v2:
  1. manuscript/biorxiv_v2/Manuscript_bioRxiv_v2.pdf (from main_biorxiv_v2.tex)
  2. manuscript/biorxiv_v2/Supplementary_Information_bioRxiv_v2.pdf (from supplementary_biorxiv_v2.tex)

Copies unmodified Isoplex Labs v1.6 template files from manuscript/biorxiv_v1/ with SHA-256
verification (leaving manuscript/biorxiv_v1/ strictly untouched), embeds all 8 vector PDF figures
(Main Figures 1-6 + Extended Data Figures 1-2), and verifies clean Tectonic compilation logs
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
BIORXIV_V1 = ROOT / "manuscript" / "biorxiv_v1"
BIORXIV_V2 = ROOT / "manuscript" / "biorxiv_v2"
ASSETS_V2 = BIORXIV_V2 / "assets"
DOCS_V2 = BIORXIV_V2 / "docs"
FIG_SRC_DIR = ROOT / "manuscript" / "figures" / "atlas_ncs_en" / "out"

FIG_FILES = [
    "fig1_atlas_overview.pdf",
    "fig2_principle1_lossless.pdf",
    "fig3_principle2_alignment.pdf",
    "fig4_principle3_determinism.pdf",
    "fig5_principle4_precision.pdf",
    "fig6_ecosystem_and_remediation.pdf",
    "ed_fig1_cost_and_overhead.pdf",
    "ed_fig2_live_environment_audit.pdf",
]


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def copy_template_and_figures() -> None:
    BIORXIV_V2.mkdir(parents=True, exist_ok=True)
    ASSETS_V2.mkdir(parents=True, exist_ok=True)
    DOCS_V2.mkdir(parents=True, exist_ok=True)

    for rel in (
        "isoplex-report.cls",
        "isoplex-report.bst",
        "assets/isoplex-logo.pdf",
        "docs/plainnat-original.bst",
    ):
        src = BIORXIV_V1 / rel
        dst = BIORXIV_V2 / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        assert sha256_file(dst) == sha256_file(src), f"Template SHA-256 mismatch on {rel}"

    for fname in FIG_FILES:
        src = FIG_SRC_DIR / fname
        assert src.exists(), f"Missing vector figure PDF: {src}"
        shutil.copy2(src, ASSETS_V2 / fname)


def tex_escape_plain(s: str, in_code: bool = False) -> str:
    """Escape plain Unicode text for LaTeX T1/mathpazo with clean breakpoint hints."""
    if not in_code:
        s = re.sub(r"\b10\^(-?\d+)\b", lambda m: f"\x02SCI{m.group(1)}\x03", s)
        s = re.sub(r"\ba0\^2\b", "\x02AZERO2\x03", s)
        s = re.sub(r"Å\^-1", "\x02ANGINV\x03", s)
    else:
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
        ("∈", r"$\in$"),
        ("⁺", r"$^+$"),
        ("⁻", r"$^-$"),
        ("²", r"$^2$"),
        ("³", r"$^3$"),
        ("Δ", r"$\Delta$"),
        ("α", r"$\alpha$"),
        ("β", r"$\beta$"),
        ("π", r"$\pi$"),
        ("ψ", r"$\psi$"),
        ("λ", r"$\lambda$"),
        ("ρ", r"$\rho$"),
        ("τ", r"$\tau$"),
        ("μ", r"$\mu$"),
        ("η", r"$\eta$"),
        ("—", "---"),
        ("–", "--"),
        ("−", "-"),
        ("Š", r"\v{S}"),
        ("š", r"\v{s}"),
        ("Ž", r"\v{Z}"),
        ("ž", r"\v{z}"),
        ("ć", r"\'{c}"),
        ("á", r"\'{a}"),
        ("é", r"\'{e}"),
        ("í", r"\'{i}"),
        ("ó", r"\'{o}"),
        ("ú", r"\'{u}"),
        ("ö", r"\"{o}"),
        ("ü", r"\"{u}"),
        ("ä", r"\"{a}"),
        ("ø", r"\o{}"),
        ("ē", r"\={e}"),
        ("ğ", r"\u{g}"),
        ("ł", r"\l{}"),
        ("ă", r"\u{a}"),
        ("ã", r"\~{a}"),
        ("ñ", r"\~{n}"),
        ("ç", r"\c{c}"),
        ("ė", r"\.{e}"),
    ]
    out = s
    for a, b in repls:
        out = out.replace(a, b)

    if not in_code:
        out = re.sub(r"\x02SCI(-?\d+)\x03", lambda m: f"$10^{{{m.group(1)}}}$", out)
        out = out.replace("\x02AZERO2\x03", r"$a_0^2$")
        out = out.replace("\x02ANGINV\x03", r"\AA{}$^{-1}$")

    if in_code:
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
        out = re.sub(
            r"[A-Za-z]{14,}",
            lambda m: re.sub(r"([a-z]{3,})([A-Z])", lambda m2: m2.group(1) + r"\allowbreak{}" + m2.group(2), m.group(0)),
            out,
        )
    else:
        out = out.replace("/", r"/\allowbreak{}")
        out = out.replace(r"\_", r"\_\allowbreak{}")
        out = out.replace(",'", r",\allowbreak{}'")
    return out


def format_code_span(val: str) -> str:
    """Format a Markdown backtick span cleanly for LaTeX."""
    v = val.replace("\x00LITDOLLAR\x00", "$").strip()
    if (re.search(r"10\^-?\d+", v) or "a0^2" in v or "Å^-1" in v) and not any(ch in v for ch in ("_", "--")):
        return tex_escape_plain(v, in_code=False)
    return r"\texttt{" + tex_escape_plain(v, in_code=True) + "}"


def convert_cites_to_natbib(text: str) -> str:
    """Convert [1], [6–14,33,35,77–82] etc. (outside code spans) to ~\\citep{ref01,...}."""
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
            if nums and all(1 <= n <= 82 for n in nums):
                return repl(m)
        except ValueError:
            pass
        return m.group(0)

    return re.sub(r"\s*\[(\d+(?:[–\-,\s]+\d+)*)\]", guarded_repl, text)


def inline_md_to_tex(md_line: str, allow_cites: bool = True) -> str:
    """Convert inline Markdown (**bold**, *italic*, `code`, $math$, URLs, [N] cites) cleanly to LaTeX."""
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


def render_table_tex(
    label_prefix: str,
    tab_num: int,
    title_md: str,
    table_lines: list[str],
    is_extended: bool = False,
) -> str:
    header, body = parse_md_table(table_lines)
    cap_clean = re.sub(r"^(?:Extended Data\s+)?Table\s+\d+\s*\|\s*", "", title_md).strip()
    cap_tex = inline_md_to_tex(cap_clean)

    def cell_tex(cell: str) -> str:
        segs = [inline_md_to_tex(seg.strip()) for seg in cell.split("<br>")]
        return r"\newline ".join(segs)

    # Use longtable for Table 1, Table 2, and Extended Data Tables 1 & 2 so dense multi-row tables never clip vertically
    if not is_extended and tab_num == 1:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.18\linewidth}"
            r">{\raggedright\arraybackslash}p{0.20\linewidth}"
            r">{\raggedright\arraybackslash}p{0.34\linewidth}"
            r">{\raggedright\arraybackslash}p{0.23\linewidth}@{}"
        )
        lbl = "tab:table1"
        cont_lbl = "Table 1 (continued)"
        ncols = 4
        use_long = True
        fs = (7.4, 8.9)
    elif not is_extended and tab_num == 2:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.16\linewidth}"
            r">{\raggedright\arraybackslash}p{0.17\linewidth}"
            r">{\raggedright\arraybackslash}p{0.27\linewidth}"
            r">{\raggedright\arraybackslash}p{0.10\linewidth}"
            r">{\raggedright\arraybackslash}p{0.24\linewidth}@{}"
        )
        lbl = "tab:table2"
        cont_lbl = "Table 2 (continued)"
        ncols = 5
        use_long = True
        fs = (7.4, 8.9)
    elif not is_extended and tab_num == 3:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.17\linewidth}"
            r">{\raggedright\arraybackslash}p{0.22\linewidth}"
            r">{\raggedright\arraybackslash}p{0.19\linewidth}"
            r">{\raggedright\arraybackslash}p{0.21\linewidth}"
            r">{\raggedright\arraybackslash}p{0.15\linewidth}@{}"
        )
        lbl = "tab:table3"
        cont_lbl = "Table 3 (continued)"
        ncols = 5
        use_long = False
        fs = (7.4, 8.9)
    elif is_extended and tab_num == 1:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.16\linewidth}"
            r">{\raggedright\arraybackslash}p{0.19\linewidth}"
            r">{\raggedright\arraybackslash}p{0.36\linewidth}"
            r">{\raggedright\arraybackslash}p{0.24\linewidth}@{}"
        )
        lbl = "tab:ed_table1"
        cont_lbl = "Extended Data Table 1 (continued)"
        ncols = 4
        use_long = True
        fs = (7.4, 8.9)
    else:
        colspec = (
            r"@{}>{\raggedright\arraybackslash}p{0.17\linewidth}"
            r">{\centering\arraybackslash}p{0.12\linewidth}"
            r">{\centering\arraybackslash}p{0.10\linewidth}"
            r">{\raggedright\arraybackslash}p{0.33\linewidth}"
            r">{\raggedright\arraybackslash}p{0.22\linewidth}@{}"
        )
        lbl = "tab:ed_table2"
        cont_lbl = "Extended Data Table 2 (continued)"
        ncols = 5
        use_long = True
        fs = (7.3, 8.8)

    hdr_row = " & ".join(r"\textbf{" + inline_md_to_tex(h) + "}" for h in header) + r" \\"

    if use_long:
        lines = [
            r"\begingroup",
            f"\\fontsize{{{fs[0]}}}{{{fs[1]}}}\\selectfont",
            r"\setlength{\tabcolsep}{2.8pt}",
            r"\renewcommand{\arraystretch}{1.15}",
            f"\\begin{{longtable}}{{{colspec}}}",
            f"\\caption{{{cap_tex}}}\\label{{{lbl}}}\\\\",
            r"\toprule",
            hdr_row,
            r"\midrule",
            r"\endfirsthead",
            f"\\multicolumn{{{ncols}}}{{@{{}}l}}{{\\footnotesize\\bfseries {cont_lbl}}}\\\\[3pt]",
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
                lines.append(r"\addlinespace[3.5pt]")
        lines.extend([
            r"\end{longtable}",
            r"\endgroup",
        ])
        return "\n".join(lines)

    lines = [
        r"\begin{table}[htbp]",
        f"  \\caption{{{cap_tex}}}",
        f"  \\label{{{lbl}}}",
        r"  \centering",
        r"  \begingroup",
        f"  \\fontsize{{{fs[0]}}}{{{fs[1]}}}\\selectfont",
        r"  \setlength{\tabcolsep}{2.8pt}",
        r"  \renewcommand{\arraystretch}{1.16}",
        f"  \\begin{{tabular}}{{{colspec}}}",
        r"    \toprule",
        "    " + hdr_row,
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
    md_path = ROOT / "manuscript" / "MANUSCRIPT_BIORXIV_V2_EN.md"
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
        r"\reportversion{2.0}",
        r"\reportshorttitle{An Atlas of Silent Failures in Modern AI Drug Design Toolchains}",
        r"\reportkeywords{computational drug discovery; silent software failures; scientific reproducibility; all-atom co-folding; generative chemistry; machine-learning interatomic potentials; molecular dynamics}",
        r"",
        r"\begin{document}",
        r"\maketitle",
        r"",
        r"\begin{abstract}",
        inline_md_to_tex(abs_block),
        r"\end{abstract}",
        r"",
    ]

    fig_map = {
        "Figure 1": ("assets/fig1_atlas_overview.pdf", "0.86", "p", "fig:fig1"),
        "Figure 2": ("assets/fig2_principle1_lossless.pdf", "0.96", "htbp", "fig:fig2"),
        "Figure 3": ("assets/fig3_principle2_alignment.pdf", "0.96", "htbp", "fig:fig3"),
        "Figure 4": ("assets/fig4_principle3_determinism.pdf", "0.96", "htbp", "fig:fig4"),
        "Figure 5": ("assets/fig5_principle4_precision.pdf", "0.96", "htbp", "fig:fig5"),
        "Figure 6": ("assets/fig6_ecosystem_and_remediation.pdf", "0.96", "htbp", "fig:fig6"),
        "Extended Data Figure 1": ("assets/ed_fig1_cost_and_overhead.pdf", "0.96", "htbp", "fig:ed1"),
        "Extended Data Figure 2": ("assets/ed_fig2_live_environment_audit.pdf", "0.96", "htbp", "fig:ed2"),
    }

    lines = body_md.splitlines()
    i = 0
    in_ed = False
    while i < len(lines):
        ln = lines[i].strip()
        if not ln or ln == "---":
            i += 1
            continue

        if ln.startswith("## "):
            if in_ed:
                tex_out.append(r"\clearpage")
                in_ed = False
            sec_title = inline_md_to_tex(ln[3:].strip(), allow_cites=False)
            tex_out.append(f"\\section{{{sec_title}}}")
            i += 1
            continue

        if ln == "### Extended Data Figures and Extended Data Tables":
            in_ed = True
            tex_out.extend([
                r"\clearpage",
                r"\section*{Extended Data Figures and Extended Data Tables}",
                r"\addcontentsline{toc}{section}{Extended Data Figures and Extended Data Tables}",
                r"\setcounter{figure}{0}",
                r"\setcounter{table}{0}",
                r"\renewcommand{\figurename}{Extended Data Fig.}",
                r"\renewcommand{\tablename}{Extended Data Table}",
                "",
            ])
            i += 1
            continue

        if ln.startswith("### Table ") or ln.startswith("### Extended Data Table "):
            is_ext = ln.startswith("### Extended Data Table ")
            m = re.match(r"^###\s+((?:Extended Data\s+)?Table\s+(\d+)\s*\|.+)$", ln)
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
            if is_ext:
                tex_out.append(r"\clearpage")
            tex_out.append(render_table_tex("Extended Data Table" if is_ext else "Table", tab_num, tab_title, t_lines, is_extended=is_ext))
            tex_out.append("")
            continue

        if ln.startswith("### "):
            sub_title = inline_md_to_tex(ln[4:].strip(), allow_cites=False)
            tex_out.append(f"\\subsection{{{sub_title}}}")
            i += 1
            continue

        m_fig = re.match(r"^!\[((?:Extended Data\s+)?Figure\s+\d+)\s*\|", ln)
        if m_fig:
            fkey = m_fig.group(1)
            assert fkey in fig_map, f"Unmapped figure: {fkey}"
            asset_rel, width_frac, float_pos, flabel = fig_map[fkey]
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            cap_line = lines[i].strip()
            cap_inner = re.sub(r"^-\s*\*\*(?:Extended Data\s+)?Fig\.\s*\d+\s*\|\s*", "**", cap_line)
            cap_tex = inline_md_to_tex(cap_inner)
            tex_out.extend([
                "",
                f"\\begin{{figure}}[{float_pos}]",
                r"  \centering",
                f"  \\includegraphics[width={width_frac}\\linewidth]{{{asset_rel}}}",
                r"  \captionsetup{font=footnotesize,skip=5pt}",
                f"  \\caption{{{cap_tex}}}",
                f"  \\label{{{flabel}}}",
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

        if re.match(r"^\d+\.\s+", ln):
            tex_out.append(r"\begin{enumerate}")
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                item_txt = re.sub(r"^\d+\.\s+", "", lines[i].strip())
                tex_out.append("  \\item " + inline_md_to_tex(item_txt))
                i += 1
            tex_out.append(r"\end{enumerate}")
            tex_out.append("")
            continue

        tex_out.append(inline_md_to_tex(ln))
        tex_out.append("")
        i += 1

    tex_out.extend([
        r"\clearpage",
        r"\reportbibliography{references}",
        r"\end{document}",
        "",
    ])

    full_tex = "\n".join(tex_out)
    assert "**" not in full_tex, "Residual ** found in main_biorxiv_v2.tex!"
    (BIORXIV_V2 / "main_biorxiv_v2.tex").write_text(full_tex, encoding="utf-8")


def build_supplementary_tex() -> None:
    db = json.loads((ROOT / "registry" / "master_silent_failures_registry.json").read_text(encoding="utf-8"))
    s = db["summary"]
    n_sw = s["audited_components_total"]

    s0_rows = list(csv.DictReader(next(BIORXIV_V2.glob("Supplementary_Data_0_Software_Inventory_*.csv")).open(encoding="utf-8")))
    s1_rows = list(csv.DictReader(next(BIORXIV_V2.glob("Supplementary_Data_1_Silent_Failures_*.csv")).open(encoding="utf-8")))
    s2_rows = list(csv.DictReader(next(BIORXIV_V2.glob("Supplementary_Data_2_Verified_Controls_*.csv")).open(encoding="utf-8")))
    w20_census = list(csv.DictReader((ROOT / "evidence" / "supplementary_w20" / "ds_w20_r8_github_exposure_census.csv").open(encoding="utf-8")))

    from build_english_supplementary import MACRO_EN, PATTERNS_EN

    crit_total = sum(bm["critical_total"] for bm in s["by_macro_category"].values())
    pos_cnt = sum(1 for c in s2_rows if c["control_id"].startswith("CTRL-POS-"))
    neg_cnt = len(s2_rows) - pos_cnt
    n_srefs = len(db["supplementary_references"])

    tex = [
        r"\documentclass[11pt,a4paper,numericcitations]{isoplex-report}",
        r"\usepackage{longtable}",
        r"\captionsetup[table]{labelformat=empty}",
        r"\setlength{\emergencystretch}{3em}",
        r"",
        r"\title{Supplementary Information}",
        r"\reportsubtitle{An Atlas of Silent Failures in Modern AI Drug Design Toolchains (v2)}",
        r"\reportauthors{Jianyu Lin, Zhengwang Luo, Binbin Su\textsuperscript{*}}",
        r"\reportinstitutions{%",
        r"  Isoplex Labs\\[4pt]",
        r"  \textsuperscript{*}Corresponding author}",
        r"\date{December 31, 2026}",
        r"\reportid{TR-2026-002-SI}",
        r"\reportversion{2.0}",
        r"\reportshorttitle{Supplementary Information (v2): Silent Failures in AI Drug Design Toolchains}",
        r"",
        r"\begin{document}",
        r"\maketitle",
        r"",
        r"\section{Methodological Notes and Dual-Dimension Taxonomy Summary}",
        f"This document accompanies \\emph{{An Atlas of Silent Failures in Modern AI Drug Design Toolchains}} (\\texttt{{bioRxiv v2}}) and provides the complete pre-hoc software and benchmark inventory (Supplementary Table~S0; \\texttt{{Supplementary\\_\\allowbreak{{}}Data\\_\\allowbreak{{}}0\\_\\allowbreak{{}}Software\\_\\allowbreak{{}}Inventory\\_\\allowbreak{{}}{n_sw}.csv}}), the deduplicated {s['all_s1_rows_total']}-record silent-failure master registry (Supplementary Table~S1; \\texttt{{Supplementary\\_\\allowbreak{{}}Data\\_\\allowbreak{{}}1\\_\\allowbreak{{}}Silent\\_\\allowbreak{{}}Failures\\_\\allowbreak{{}}{s['all_s1_rows_total']}.csv}}), the {len(s2_rows)}-record verified baseline and negative-control registry (Supplementary Table~S2; \\texttt{{Supplementary\\_\\allowbreak{{}}Data\\_\\allowbreak{{}}2\\_\\allowbreak{{}}Verified\\_\\allowbreak{{}}Controls\\_\\allowbreak{{}}{len(s2_rows)}.csv}}), the W20 Round-8 paired counterfactual benchmarks and 356-repository public GitHub exposure census (Supplementary Table~S3), the archival index of 15 maintainer-ready disclosure and minimal-patch packets (\\texttt{{PKT-01}}--\\texttt{{PKT-15}}), and all {n_srefs} primary component references (\\texttt{{[S1]}}--\\texttt{{[S{n_srefs}]}}).",
        r"",
        r"\begin{enumerate}",
        f"  \\item \\textbf{{Pre-hoc component inclusion ({n_sw} components):}} Open-source software packages, structural evaluators, and public bioactivity benchmarks across five functional layers (\\texttt{{L1}}--\\texttt{{L5}}) were selected pre-hoc based on subfield citation volume, monthly package downloads, representation in multi-pharmaceutical consortium benchmarks, and active 2025--2026 supply-chain coverage (including Round-9 additions \\texttt{{REINVENT4}}, \\texttt{{AiZynthFinder}}, \\texttt{{Psi4}}, \\texttt{{JAX / XLA}}, \\texttt{{OpenDDE}}, and \\texttt{{BioEmu-2}}). Every pre-selected component is retained regardless of defect count.",
        r"  \item \textbf{Root-cause deduplication:} Each record in Supplementary Table~S1 represents one independent source-code defect site or one cross-tool interface mismatch verified end-to-end (zero AST-only records); repeated triggers across multiple test molecules or hardware targets are merged into a single entry.",
        f"  \\item \\textbf{{Dual-dimension reporting:}} Across {s['all_s1_rows_total']} total records, {s['active_verified_total']} remain unfixed on latest upstream \\texttt{{HEAD}} (affecting {s['components_with_active_head_finding']}/{n_sw} components, {round(100 * s['components_with_active_head_finding'] / n_sw, 1)}\\%), {s['secondary_boundary_total']} represent extreme concurrency or static boundary conditions, and {s['historical_or_open_issue_controls']} are segregated into Category~6 (downstream dependency pins, lagging formal releases, or unmerged open upstream issues/PRs).",
        r"\end{enumerate}",
        r"",
        r"\begingroup",
        r"\fontsize{8.0}{9.8}\selectfont",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.48\linewidth}rrrr@{}}",
        f"\\caption{{\\textbf{{Supplementary Summary Table.}} Dual-dimension distribution of {s['all_s1_rows_total']} silent-failure root causes across 6 categories and 19 patterns.}}\\label{{tab:si-summary}}\\\\",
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
        f"\\caption{{\\textbf{{Supplementary Table S0.}} Complete inventory of {n_sw} evaluated open-source packages, evaluators, and public benchmarks (\\texttt{{SW-01}}--\\texttt{{SW-{n_sw}}}).}}\\label{{tab:s0}}\\\\",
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
        f"\\section{{Supplementary Table S1: Master Registry of {len(s1_rows)} Silent-Failure Root Causes}}",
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

    for c_code in ("C1", "C2", "C3", "C4", "C5", "C6"):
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
        r"\section{Supplementary Table S3: W20 Counterfactual Benchmarks and Public GitHub Exposure Census}",
        r"Paired CPU counterfactual benchmarks across six active supply-chain modules (\texttt{141,710} live rows across \texttt{24} Round-8 \texttt{NC} IDs) and an expanded 18-query read-only GitHub exposure census (\texttt{356} distinct non-upstream repositories, \texttt{352} inspected; exact inclusion--exclusion union across identifiable classified repositories: \texttt{268} \texttt{W16} + \texttt{318} \texttt{W19} + \texttt{352} \texttt{W20} $-$ \texttt{12} $-$ \texttt{24} $-$ \texttt{9} + \texttt{3} = \texttt{896} distinct classified repositories) are summarized below (raw tables in \texttt{evidence/\allowbreak{}supplementary\_\allowbreak{}w20/}).",
        r"",
        r"\subsection{W20 Read-Only Public GitHub Exposure Census (18 Queries, 356 Distinct Repositories)}",
        r"\begingroup",
        r"\fontsize{7.4}{9.0}\selectfont",
        r"\setlength{\tabcolsep}{2.8pt}",
        r"\begin{longtable}{@{}>{\raggedright\arraybackslash}p{0.08\linewidth}>{\raggedright\arraybackslash}p{0.31\linewidth}>{\raggedright\arraybackslash}p{0.25\linewidth}rr>{\raggedright\arraybackslash}p{0.18\linewidth}@{}}",
        r"\caption{\textbf{Supplementary Table S3.} W20 Round-8 public GitHub default exposure census across 18 single-term queries.}\label{tab:s3-census}\\",
        r"\toprule",
        r"\textbf{Query} & \textbf{Package \& Default API Pattern} & \textbf{Mechanism} & \textbf{Insp.} & \textbf{Exp.} & \textbf{Rate (95\% Wilson CI)} \\",
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{6}{@{}l}{\footnotesize\bfseries Supplementary Table S3 (continued)}\\[2pt]",
        r"\toprule",
        r"\textbf{Query} & \textbf{Package \& Default API Pattern} & \textbf{Mechanism} & \textbf{Insp.} & \textbf{Exp.} & \textbf{Rate (95\% Wilson CI)} \\",
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ])

    for wr in w20_census:
        rate_str = f"\\textbf{{{float(wr['pct']):.1f}\\%}} ({float(wr['wilson_low_pct']):.1f}--{float(wr['wilson_high_pct']):.1f}\\%)"
        tex.append(
            f"\\texttt{{{tex_escape_plain(wr['query_id'], True)}}} & {tex_escape_plain(wr['tool_pattern'])} & "
            f"\\texttt{{{tex_escape_plain(wr['mechanism'], True)}}} & {wr['inspected']} & {wr['exposed']} & {rate_str} \\\\"
        )
        tex.append(r"\addlinespace[2pt]")

    tex.extend([
        r"\end{longtable}",
        r"\endgroup",
        r"",
        r"\section{Offline Responsible Upstream Disclosure and Minimal Patch Packets (\texttt{PKT-01}--\texttt{PKT-15})}",
        r"Fifteen archival, maintainer-ready responsible disclosure packets with pinned commit SHAs, minimal standalone reproducers, and isolated-copy verified minimal patches are staged offline under \texttt{upstream\_\allowbreak{}disclosures/\allowbreak{}v2\_\allowbreak{}patch\_\allowbreak{}packets/} (strictly archival; zero automated upstream issues or pull requests submitted): \texttt{01\_\allowbreak{}pyg\_\allowbreak{}chiral\_\allowbreak{}ez.md} (\texttt{NC-490/491}), \texttt{02\_\allowbreak{}openadmet\_\allowbreak{}scaffold\_\allowbreak{}cv.md} (\texttt{NC-500/501}), \texttt{03\_\allowbreak{}lammps\_\allowbreak{}softcore\_\allowbreak{}respa\_\allowbreak{}ewald\_\allowbreak{}class2.md} (\texttt{NC-461/462/463}), \texttt{04\_\allowbreak{}gufe\_\allowbreak{}fe2\_\allowbreak{}ez.md} (\texttt{NC-466/467/468}), \texttt{05\_\allowbreak{}cinnabar\_\allowbreak{}bootstrap\_\allowbreak{}cycle.md} (\texttt{NC-464/465}), \texttt{06\_\allowbreak{}openmm\_\allowbreak{}ml\_\allowbreak{}offset\_\allowbreak{}linkatom.md} (\texttt{NC-473/474/475}), \texttt{07\_\allowbreak{}reinvent4\_\allowbreak{}libinvent\_\allowbreak{}scoring.md} (\texttt{NC-502}--\texttt{509}), \texttt{08\_\allowbreak{}aizynthfinder\_\allowbreak{}ez\_\allowbreak{}fingerprint\_\allowbreak{}scorer.md} (\texttt{NC-510}--\texttt{515}), \texttt{09\_\allowbreak{}psi4\_\allowbreak{}ddx\_\allowbreak{}field\_\allowbreak{}extern.md} (\texttt{NC-516}--\texttt{518}, \texttt{ISS-63}), \texttt{10\_\allowbreak{}jax\_\allowbreak{}polar\_\allowbreak{}betainc\_\allowbreak{}norm.md} (\texttt{NC-519}--\texttt{521}), \texttt{11\_\allowbreak{}opendde\_\allowbreak{}dihedral\_\allowbreak{}clash\_\allowbreak{}cif.md} (\texttt{NC-522}--\texttt{530}), \texttt{12\_\allowbreak{}bioemu2\_\allowbreak{}rigid\_\allowbreak{}align\_\allowbreak{}stereo\_\allowbreak{}mse.md} (\texttt{NC-531}--\texttt{537}), \texttt{13\_\allowbreak{}plinder\_\allowbreak{}metal\_\allowbreak{}ecfp4.md} (\texttt{NC-498/499}), \texttt{14\_\allowbreak{}mlip\_\allowbreak{}mattersim\_\allowbreak{}orb\_\allowbreak{}nequip.md} (\texttt{NC-496/497/484/477/478}), and \texttt{15\_\allowbreak{}rdkit\_\allowbreak{}gromacs\_\allowbreak{}parmchk2.md} (\texttt{NC-385}, \texttt{CS-P3-03}, \texttt{CS-P3-04}).",
        r"",
        f"\\section{{Supplementary References (\\texttt{{[S1]}}--\\texttt{{[S{n_srefs}]}})}}",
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
    (BIORXIV_V2 / "supplementary_biorxiv_v2.tex").write_text(full_supp, encoding="utf-8")


def compile_tectonic(tex_name: str, out_pdf_name: str, keep_logs: bool = False) -> None:
    tectonic_bin = shutil.which("tectonic") or "/opt/homebrew/bin/tectonic"
    cmd = [tectonic_bin, "-X", "compile", "--untrusted", "--keep-logs", tex_name]
    res = subprocess.run(cmd, cwd=BIORXIV_V2, capture_output=True, text=True)
    if res.returncode != 0:
        print("STDOUT:\n", res.stdout[-3000:])
        print("STDERR:\n", res.stderr[-3000:])
        raise RuntimeError(f"Tectonic failed on {tex_name}")
    built_pdf = BIORXIV_V2 / tex_name.replace(".tex", ".pdf")
    target_pdf = BIORXIV_V2 / out_pdf_name
    shutil.move(built_pdf, target_pdf)
    log_path = BIORXIV_V2 / tex_name.replace(".tex", ".log")
    log_txt = log_path.read_text(encoding="utf-8", errors="ignore")
    undef = [
        l for l in log_txt.splitlines()
        if "Undefined" in l or "Warning: Citation" in l or "Warning: Reference" in l or "Missing character" in l
    ]
    overfull = [l for l in log_txt.splitlines() if "Overfull" in l]
    print(f"[{out_pdf_name}] compiled cleanly ({target_pdf.stat().st_size / 1024:.1f} KB) | undef/missing={len(undef)} | overfull={len(overfull)}")
    for u in undef[:20]:
        print("  WARN:", u)
    for o in overfull[:15]:
        print("  OVERFULL:", o)
    if not keep_logs:
        for ext in (".log", ".blg"):
            p_tmp = BIORXIV_V2 / tex_name.replace(".tex", ext)
            if p_tmp.exists():
                p_tmp.unlink()
    if undef:
        raise RuntimeError(f"Found {len(undef)} undefined/missing warnings in {tex_name}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep-logs", action="store_true")
    args = ap.parse_args()

    copy_template_and_figures()
    build_main_tex()
    build_supplementary_tex()
    compile_tectonic("main_biorxiv_v2.tex", "Manuscript_bioRxiv_v2.pdf", keep_logs=args.keep_logs)
    compile_tectonic("supplementary_biorxiv_v2.tex", "Supplementary_Information_bioRxiv_v2.pdf", keep_logs=args.keep_logs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Non-destructive GitHub Flavored Markdown (GFM) math sanitizer for research/afrt.

Fixes the five verified GFM / MathJax rendering failures found in the repository:
  1. Excess indentation (>= 4 spaces) inside display $$ ... $$ blocks.
  2. Missing blank lines immediately before/after standalone $$ ... $$ blocks.
  3. Unspaced '<letter' inside inline $...$ (e.g. $m<p$), which GFM parses as HTML tags.
  4. Unbraced \\mathbf1 / \\mathbf0 commands inside math mode.
  5. Reports any remaining lines with unbalanced '$' or '\\\\' inside inline math.

By default, writes sanitized copies of top-level & key README/Markdown files to
`unified_paper/cleaned_docs/` without modifying `research/afrt` or its SHA256SUMS.
Pass `--all` to mirror all .md files into `cleaned_docs/`.
"""
from __future__ import annotations

import argparse
import os
import re
import glob
from collections import Counter


SOURCE_ROOT = r"C:\Users\81808\.openclaw\gvqcc\research\afrt"
DEFAULT_OUT = r"C:\Users\81808\.openclaw\gvqcc\research\unified_paper\cleaned_docs"

KEY_REL_PATHS = [
    r"README.md",
    r"research\fiber-rectangle\README.md",
    r"research\fiber-rectangle\BRIDGES.md",
    r"research\fiber-rectangle\negative-cycles\README.md",
    r"research\fiber-rectangle\negative-cycles\GUIDE.md",
    r"research\fiber-rectangle\negative-cycles\papers\README.md",
    r"research\fiber-rectangle\negative-cycles\atlas\README.md",
    r"research\fiber-rectangle\negative-cycles\core\spectrum\README.md",
    r"research\fiber-rectangle\negative-cycles\core\spectrum\fourier.md",
    r"research\fiber-rectangle\negative-cycles\core\spectrum\fields.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\cusp\README.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\contacts\README.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\jacobian\README.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\marked\README.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\cm_modes\README.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\eleventh\modular.md",
    r"research\fiber-rectangle\negative-cycles\core\finite\fourteenth\fourier41.md",
]


def fix_inline_math_segment(seg: str, stats: Counter) -> str:
    orig = seg
    # Fix \mathbf1 / \mathbf0 -> \mathbf{1} / \mathbf{0}
    seg2 = re.sub(r"\\mathbf([0-9])", r"\\mathbf{\1}", seg)
    if seg2 != seg:
        stats["mathbf_braced"] += 1
        seg = seg2
    # Fix <letter (e.g. m<p, 0<x<1) -> space after '<' so GFM never sees an HTML tag
    seg2 = re.sub(r"<([A-Za-z\\])", r"< \1", seg)
    if seg2 != seg:
        stats["lt_spaced"] += 1
        seg = seg2
    return seg


def sanitize_markdown(text: str) -> tuple[str, Counter, list[tuple[int, str]]]:
    stats: Counter = Counter()
    warnings: list[tuple[int, str]] = []
    # Pre-pass: join consecutive paragraph lines when an inline $...$ wraps across a newline
    raw_lines = text.splitlines()
    lines: list[str] = []
    in_c = False
    in_d = False
    idx = 0
    while idx < len(raw_lines):
        ln = raw_lines[idx]
        st = ln.strip()
        if st.startswith("```") or st.startswith("~~~"):
            in_c = not in_c
            lines.append(ln)
            idx += 1
            continue
        if not in_c and st == "$$":
            in_d = not in_d
            lines.append(ln)
            idx += 1
            continue
        if not in_c and not in_d:
            chk = re.sub(r"`[^`]*`", "", ln).replace(r"\$", "")
            chk = re.sub(r"\$\$[^$]+\$\$", "", chk)
            if chk.count("$") % 2 == 1 and idx + 1 < len(raw_lines):
                nxt = raw_lines[idx + 1]
                nxt_st = nxt.strip()
                if nxt_st and nxt_st != "$$" and not nxt_st.startswith(("#", "|", "-", "*", "```", "~~~")):
                    nxt_chk = re.sub(r"`[^`]*`", "", nxt).replace(r"\$", "")
                    nxt_chk = re.sub(r"\$\$[^$]+\$\$", "", nxt_chk)
                    if nxt_chk.count("$") % 2 == 1:
                        lines.append(ln.rstrip() + " " + nxt.lstrip())
                        stats["joined_wrapped_$"] += 1
                        idx += 2
                        continue
        lines.append(ln)
        idx += 1

    out: list[str] = []

    in_code = False
    in_disp = False
    disp_buf: list[str] = []

    i = 0
    while i < len(lines):
        ln = lines[i]
        stripped = ln.strip()

        # Toggle fenced code blocks
        if stripped.startswith("```") or stripped.startswith("~~~"):
            if in_disp:
                # Defensive flush
                out.extend(disp_buf)
                disp_buf = []
                in_disp = False
            in_code = not in_code
            out.append(ln)
            i += 1
            continue

        if in_code:
            out.append(ln)
            i += 1
            continue

        # Handle standalone $$ delimiter
        if stripped == "$$":
            if not in_disp:
                # Ensure blank line before opening $$ (unless start of doc or already blank)
                if out and out[-1].strip() != "":
                    out.append("")
                    stats["blank_before_$$"] += 1
                in_disp = True
                disp_buf = []
            else:
                # Close display block: strip excess indentation from inner lines & brace \mathbf1
                cleaned_body: list[str] = []
                for bl in disp_buf:
                    if re.match(r"^ {2,}\S", bl):
                        stats["dedent_$$"] += 1
                    bl2 = bl.lstrip(" \t")
                    bl3 = re.sub(r"\\mathbf([0-9])", r"\\mathbf{\1}", bl2)
                    if bl3 != bl2:
                        stats["mathbf_braced"] += 1
                    cleaned_body.append(bl3)
                out.append("$$")
                out.extend(cleaned_body)
                out.append("$$")
                in_disp = False
                disp_buf = []
                # Ensure blank line after closing $$ if next line is non-empty
                if i + 1 < len(lines) and lines[i + 1].strip() != "":
                    out.append("")
                    stats["blank_after_$$"] += 1
            i += 1
            continue

        if in_disp:
            disp_buf.append(ln)
            i += 1
            continue

        # Outside code and display math: sanitize inline $...$ while preserving inline `code`
        code_chunks: list[str] = []

        def _stash_code(m: re.Match) -> str:
            code_chunks.append(m.group(0))
            return f"\x00CODE{len(code_chunks)-1}\x00"

        masked = re.sub(r"`[^`]*`", _stash_code, ln)
        # Protect escaped \$
        masked = masked.replace(r"\$", "\x00ESCDOLLAR\x00")
        # Protect single-line $$...$$
        disp_chunks: list[str] = []

        def _stash_disp(m: re.Match) -> str:
            inner = re.sub(r"\\mathbf([0-9])", r"\\mathbf{\1}", m.group(1))
            disp_chunks.append(f"$${inner}$$")
            return f"\x00DISP{len(disp_chunks)-1}\x00"

        masked = re.sub(r"\$\$([^$]+)\$\$", _stash_disp, masked)

        parts = masked.split("$")
        if len(parts) % 2 == 0:
            warnings.append((i + 1, "unbalanced-$"))
            fixed_line = ln
        else:
            for k in range(1, len(parts), 2):
                if r"\\" in parts[k]:
                    warnings.append((i + 1, "double-backslash-in-inline-math"))
                parts[k] = fix_inline_math_segment(parts[k], stats)
            rebuilt = "$".join(parts)
            for idx, dc in enumerate(disp_chunks):
                rebuilt = rebuilt.replace(f"\x00DISP{idx}\x00", dc)
            rebuilt = rebuilt.replace("\x00ESCDOLLAR\x00", r"\$")
            for idx, cc in enumerate(code_chunks):
                rebuilt = rebuilt.replace(f"\x00CODE{idx}\x00", cc)
            fixed_line = rebuilt

        out.append(fixed_line)
        i += 1

    if in_disp:
        out.append("$$")
        out.extend(disp_buf)
        warnings.append((len(lines), "unclosed-$$"))

    result = "\n".join(out) + ("\n" if text.endswith("\n") else "")
    return result, stats, warnings


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="Sanitize all .md files under research/afrt")
    ap.add_argument("--out", default=DEFAULT_OUT, help="Output mirror directory")
    args = ap.parse_args()

    if args.all:
        targets = sorted(glob.glob(os.path.join(SOURCE_ROOT, "**", "*.md"), recursive=True))
    else:
        targets = [os.path.join(SOURCE_ROOT, r) for r in KEY_REL_PATHS if os.path.exists(os.path.join(SOURCE_ROOT, r))]

    total_stats: Counter = Counter()
    total_changed = 0
    warn_files: list[tuple[str, list[tuple[int, str]]]] = []

    for src in targets:
        rel = os.path.relpath(src, SOURCE_ROOT)
        dst = os.path.join(args.out, rel)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        raw = open(src, encoding="utf-8", errors="replace").read()
        fixed, st, warns = sanitize_markdown(raw)
        if fixed != raw:
            total_changed += 1
        total_stats.update(st)
        if warns:
            warn_files.append((rel, warns))
        with open(dst, "w", encoding="utf-8", newline="\n") as f:
            f.write(fixed)

    print(f"Processed {len(targets)} markdown files -> {args.out}")
    print(f"Modified  {total_changed} files (source research/afrt untouched)")
    print(f"Fix totals: {dict(total_stats)}")
    print(f"Remaining manual-review warnings: {len(warn_files)} files")
    for rel, ws in warn_files[:15]:
        print(f"  WARN {rel}: {ws[:4]}")


if __name__ == "__main__":
    main()

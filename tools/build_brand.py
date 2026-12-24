#!/usr/bin/env python3
"""Generate the ChronosForge marks in docs/assets/brand/. Needs only the standard library.

The frame is the one shared by the PhosKinTime projects: a navy rounded square with two
copper angle brackets. The glyph is this repository's subject: a raw spectrum (teal peaks)
comes in on the left, passes a chevron (the public pipeline that runs on it) and leaves as
the rows of a recorded table (blue, the last one amber). The letters are monoline strokes
drawn here (no font outlines; c, h, r, o, n, s and e follow the sibling projects' glyphs,
f and g are new); the subtitle is SVG text in the viewer's sans-serif font. All shapes are
original work of this project.

Usage:
    python3 tools/build_brand.py [--no-rasters]
Rasters (PNG, ICO) are made from the SVGs with Inkscape when it is on PATH."""

import argparse
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "assets" / "brand"
NAVY, NAVY_DARK, COPPER = "#1f2a44", "#141c30", "#c4692f"
TEAL, BLUE, AMBER = "#2ec4b6", "#3a8fd6", "#ffbf69"
NAME = "ChronosForge"
SUBTITLE = "raw MS and RNA-seq runs in, recorded files out"
FONT = "'Segoe UI', 'Helvetica Neue', Helvetica, Arial, sans-serif"
# A spectrum on a baseline: four peaks of different heights.
SPECTRUM = "M92 330H118L132 236L146 330H160L176 168L192 330H204L216 270L228 330H244"
CHEVRON = "M264 214L302 256L264 298"
ROWS = ((330, 186, BLUE), (330, 242, BLUE), (330, 298, AMBER))  # x, y, colour; each 84 x 28


def brackets(left, right, top, bottom, depth, width):
    """The two copper angle brackets of the shared frame."""
    mid = (top + bottom) / 2
    d = (
        f"M{left + depth} {top}L{left} {mid:g}L{left + depth} {bottom}"
        f"M{right - depth} {top}L{right} {mid:g}L{right - depth} {bottom}"
    )
    return (
        f'<path d="{d}" fill="none" stroke="{COPPER}" stroke-width="{width}" '
        'stroke-linecap="round" stroke-linejoin="round"/>'
    )


def mark():
    """The full mark on a 512 x 512 canvas."""
    rows = "".join(
        f'<rect x="{x}" y="{y}" width="84" height="28" rx="10" fill="{c}"/>' for x, y, c in ROWS
    )
    return (
        f'<rect width="512" height="512" rx="104" fill="{NAVY}"/>'
        f"{brackets(38, 474, 168, 344, 30, 18)}"
        f'<path d="{SPECTRUM}" fill="none" stroke="{TEAL}" stroke-width="16" '
        'stroke-linecap="round" stroke-linejoin="round"/>'
        f'<path d="{CHEVRON}" fill="none" stroke="{AMBER}" stroke-width="18" '
        'stroke-linecap="round" stroke-linejoin="round"/>'
        f"{rows}"
    )


def favicon():
    """Simplified for 16 px: frame, two peaks, two rows."""
    return (
        f'<rect width="64" height="64" rx="14" fill="{NAVY}"/>{brackets(5, 59, 21, 43, 4, 3.5)}'
        '<path d="M11 42H15L21 20L26 42L29 32L32 42H33" fill="none" '
        f'stroke="{TEAL}" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/>'
        f'<rect x="37" y="25" width="14" height="5" rx="2" fill="{BLUE}"/>'
        f'<rect x="37" y="35" width="14" height="5" rx="2" fill="{AMBER}"/>'
    )


# Monoline glyphs, x-height 54 (top y = 58), baseline y = 112, ascender to 36, descender to 138:
# (path at pen position x, advance width).
GLYPHS = {
    "c": (lambda x: f"M{x + 48} 66q-8 -8 -20 -8q-24 0 -24 27q0 27 24 27q12 0 20 -8", 56),
    "h": (lambda x: f"M{x + 6} 36V112M{x + 6} 80q0 -22 22 -22q22 0 22 22V112", 58),
    "r": (lambda x: f"M{x + 6} 58V112M{x + 6} 82q0 -24 30 -24", 42),
    "o": (lambda x: f"M{x + 4} 85a24 27 0 1 0 48 0a24 27 0 1 0 -48 0Z", 60),
    "n": (lambda x: f"M{x + 6} 58V112M{x + 6} 80q0 -22 22 -22q22 0 22 22V112", 58),
    "s": (
        lambda x: (
            f"M{x + 42} 64q-6 -6 -18 -6q-18 0 -18 13q0 12 18 14q20 2 20 14q0 13 -20 13q-14 0 -22 -8"
        ),
        52,
    ),
    "f": (lambda x: f"M{x + 34} 40q-4 -4 -10 -4q-10 0 -10 12V112M{x + 2} 60H{x + 30}", 40),
    "g": (
        lambda x: (
            f"M{x + 48} 58V122q0 16 -22 16q-12 0 -20 -6"
            f"M{x + 48} 85a21 27 0 1 0 -42 0a21 27 0 1 0 42 0"
        ),
        60,
    ),
    "e": (lambda x: f"M{x + 6} 86H{x + 50}q0 -28 -22 -28q-24 0 -24 27q0 27 26 27q14 0 20 -8", 58),
}


def letters(text, x, color, width=15):
    """``text`` as stroked glyphs starting at ``x``; returns (svg, advance width)."""
    parts, pen = [], x
    for ch in text:
        draw, advance = GLYPHS[ch]
        parts.append(draw(pen))
        pen += advance
    return (
        f'<path d="{"".join(parts)}" fill="none" stroke="{color}" stroke-width="{width}" '
        'stroke-linecap="round" stroke-linejoin="round"/>'
    ), pen - x


def svg(w, h, body, label):
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" '
        f'aria-label="{label}">{body}</svg>\n'
    )


def lettering(x, ink, accent, sub):
    """Name and subtitle; returns (svg, right edge)."""
    a, wa = letters("chronos", x, ink)
    b, wb = letters("forge", x + wa + 6, accent)
    text = (
        f'<text x="{x + 2}" y="182" font-family="{FONT}" font-size="30" font-weight="600" '
        f'fill="{sub}">{SUBTITLE}</text>'
    )
    return a + b + text, x + wa + 6 + wb


def wordmark(ink, accent, sub):
    body, right = lettering(196, ink, accent, sub)
    width = max(round(right + 12), 196 + 700)
    icon = f'<g transform="translate(0 6) scale({168 / 512})">{mark()}</g>'
    return svg(width, 192, icon + body, f"{NAME}: {SUBTITLE}")


def social():
    """The 1280 x 640 GitHub card: mark above the lettering."""
    body, right = lettering(0, "#f4f6fb", TEAL, "#e8935c")
    return svg(
        1280,
        640,
        f'<rect width="1280" height="640" fill="{NAVY_DARK}"/>'
        f'<g transform="translate(500 70) scale({280 / 512})">{mark()}</g>'
        f'<g transform="translate({(1280 - right) / 2:.1f} 370)">{body}</g>',
        f"{NAME}: {SUBTITLE}",
    )


def svgs():
    return {
        "logo.svg": svg(512, 512, mark(), NAME).replace(
            "<svg ", '<svg width="512" height="512" ', 1
        ),
        "favicon.svg": svg(64, 64, favicon(), NAME).replace(
            "<svg ", '<svg width="64" height="64" ', 1
        ),
        "wordmark-light.svg": wordmark(NAVY, "#12857b", "#a3531f"),
        "wordmark-dark.svg": wordmark("#f4f6fb", TEAL, "#e8935c"),
    }


def rasters():
    inkscape = shutil.which("inkscape")
    if not inkscape:
        print("inkscape not found: no PNG or ICO written")
        return
    sizes = (16, 32, 48)
    with tempfile.TemporaryDirectory() as tmp_name:
        tmp = Path(tmp_name)
        (tmp / "social.svg").write_text(social())

        def png(src, out, w, h):
            cmd = [inkscape, str(src), "-w", str(w), "-h", str(h), "-o", str(out)]
            subprocess.run(cmd, check=True, capture_output=True)

        png(OUT / "logo.svg", OUT / "logo-512.png", 512, 512)
        png(OUT / "logo.svg", OUT / "apple-touch-icon.png", 180, 180)
        png(tmp / "social.svg", OUT / "social-preview.png", 1280, 640)
        for s in sizes:
            png(OUT / "favicon.svg", tmp / f"{s}.png", s, s)
        data = [(tmp / f"{s}.png").read_bytes() for s in sizes]
    # ICO container with PNG entries
    head, offset = bytearray(struct.pack("<HHH", 0, 1, len(sizes))), 6 + 16 * len(sizes)
    for s, d in zip(sizes, data, strict=True):
        head += struct.pack("<BBBBHHII", s, s, 0, 0, 1, 32, len(d), offset)
        offset += len(d)
    ico = bytes(head) + b"".join(data)
    (OUT / "favicon.ico").write_bytes(ico)
    # The default MkDocs theme takes its favicon from docs/img/favicon.ico.
    (ROOT / "docs" / "img").mkdir(exist_ok=True)
    (ROOT / "docs" / "img" / "favicon.ico").write_bytes(ico)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--no-rasters", action="store_true", help="write only the SVGs")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, text in svgs().items():
        (OUT / name).write_text(text)
    if not args.no_rasters:
        rasters()
    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()

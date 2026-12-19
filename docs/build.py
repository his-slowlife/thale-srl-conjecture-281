#!/usr/bin/env python3
"""Build the Project Thale overview: inline the webfont, then render the PDF.

Two font tracks, because one format does not serve both outputs.

index.html carries Cormorant Garamond as four woff2 subsets (roman and
italic, latin and latin-ext) inlined as data URIs. That keeps the page a
single self-contained document, around 240 KB, that can be emailed or
opened straight from disk with no server and no external request.

The PDF is rendered from a throwaway copy that inlines the static TTFs
instead. Headless Chrome does not decode woff2 here and silently falls back
to a system serif, which is easy to miss because the PDF still looks
plausible. The TTFs are variable fonts, so one face per style covers the
whole 300-700 range. They are not referenced by index.html and only exist
for this step.

Both are Cormorant Garamond under the SIL Open Font License 1.1; see
assets/fonts/OFL.txt.

Idempotent. Run it again after editing index.html and it re-inlines cleanly.

    python3 docs/build.py            # inline the webfont and render the PDF
    python3 docs/build.py --no-pdf   # inline only
"""
import argparse
import base64
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent
HTML = ROOT / "index.html"
FONTS = ROOT / "assets" / "fonts"
PDF = ROOT / "project-overview.pdf"

BEGIN = "<!-- begin inlined font: Cormorant Garamond, SIL Open Font License 1.1 -->"
END = "<!-- end inlined font -->"
LINK = '<link rel="stylesheet" href="assets/fonts/cormorant-garamond.css">'

LATIN = ("U+0000-00FF,U+0131,U+0152-0153,U+02BB-02BC,U+02C6,U+02DA,U+02DC,U+0304,"
         "U+0308,U+0329,U+2000-206F,U+20AC,U+2122,U+2191,U+2193,U+2212,U+2215,"
         "U+FEFF,U+FFFD")
LATIN_EXT = ("U+0100-02BA,U+02BD-02C5,U+02C7-02CC,U+02CE-02D7,U+02DD-02FF,U+0304,"
             "U+0308,U+0329,U+1D00-1DBF,U+1E00-1E9F,U+1EF2-1EFF,U+2020,U+20A0-20AB,"
             "U+20AD-20C4,U+2113,U+2C60-2C7F,U+A720-A7FF")

# Screen: woff2 subsets. One face per (style, subset); the files are variable
# fonts, so a single declaration covers 300-700 without duplicating the payload.
FACES = [
    ("normal", "cormorant-garamond-300-normal-latin.woff2", "woff2", LATIN),
    ("normal", "cormorant-garamond-300-normal-latin-ext.woff2", "woff2", LATIN_EXT),
    ("italic", "cormorant-garamond-400-italic-latin.woff2", "woff2", LATIN),
    ("italic", "cormorant-garamond-400-italic-latin-ext.woff2", "woff2", LATIN_EXT),
]

# Print: the full static TTFs, which headless Chrome actually embeds.
PRINT_FACES = [
    ("normal", "CormorantGaramond.ttf", "truetype", None),
    ("italic", "CormorantGaramond-Italic.ttf", "truetype", None),
]


def font_css(faces):
    mime = {"woff2": "font/woff2", "truetype": "font/ttf"}
    rules = []
    for style, filename, fmt, unicode_range in faces:
        path = FONTS / filename
        if not path.exists():
            sys.exit(f"missing font file: {path}")
        b64 = base64.b64encode(path.read_bytes()).decode("ascii")
        rule = ("@font-face{"
                "font-family:'Cormorant Garamond';"
                f"font-style:{style};"
                "font-weight:300 700;"
                "font-display:block;"
                f"src:url(\"data:{mime[fmt]};base64,{b64}\") format('{fmt}')")
        if unicode_range:
            rule += f";unicode-range:{unicode_range}"
        rules.append(rule + "}")
    return f"{BEGIN}\n<style>\n" + "\n".join(rules) + f"\n</style>\n{END}"


def inline(html, faces=FACES):
    block = font_css(faces)
    if BEGIN in html:
        return re.sub(re.escape(BEGIN) + r".*?" + re.escape(END), lambda _: block,
                      html, count=1, flags=re.S)
    if LINK in html:
        return html.replace(LINK, block, 1)
    sys.exit("found neither the stylesheet link nor a previously inlined block")


def render_pdf(html):
    chrome = next((c for c in [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        shutil.which("chromium"), shutil.which("google-chrome"),
    ] if c and pathlib.Path(c).exists()), None)
    if not chrome:
        sys.exit("no Chrome or Chromium found; skip with --no-pdf")

    # Throwaway copy beside index.html so its relative paths still resolve.
    source = ROOT / ".print-build.html"
    source.write_text(inline(html, PRINT_FACES))
    try:
        subprocess.run([
            chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
            "--run-all-compositor-stages-before-draw", "--virtual-time-budget=20000",
            "--no-pdf-header-footer", f"--print-to-pdf={PDF}", f"file://{source}",
        ], check=True, capture_output=True)
    finally:
        source.unlink(missing_ok=True)

    data = PDF.read_bytes()
    pages = len(re.findall(rb"/Type\s*/Page[^s]", data))
    # Chrome embeds an instanced variable font as a Type3 subset, which carries
    # /FontName but no /BaseFont. Check both, or the fallback goes unnoticed.
    fonts = sorted({f.decode() for f in
                    re.findall(rb"/(?:BaseFont|FontName)\s*/([A-Za-z0-9+\-]+)", data)})
    print(f"  {PDF.name}: {len(data)/1024:.0f} KB, {pages} pages")
    print(f"  embedded fonts: {', '.join(fonts)}")
    if not any("Cormorant" in f for f in fonts):
        sys.exit("ERROR: Cormorant Garamond is not embedded; the PDF fell back to a system serif")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-pdf", action="store_true")
    args = parser.parse_args()

    html = HTML.read_text()
    built = inline(html)
    if built != html:
        HTML.write_text(built)
    print(f"  {HTML.name}: {len(built)/1024:.0f} KB with the font inlined")
    if not args.no_pdf:
        render_pdf(built)


if __name__ == "__main__":
    main()

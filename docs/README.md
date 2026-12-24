# Partner-facing overview

A single-page overview of Project Thale for prospective host laboratories, in the visual register of the conjecture it tests.

| File | What it is |
|---|---|
| [`index.html`](index.html) | The document. Self-contained: the webfont is inlined, so it opens from disk and sends as one attachment with no external request. |
| [`project-overview.pdf`](project-overview.pdf) | A4 print version, 16 pages, text selectable and searchable. |
| [`build.py`](build.py) | Inlines the font and renders the PDF. Idempotent. |
| `assets/fonts/` | Cormorant Garamond under the SIL Open Font License 1.1, plus the subset ranges as `cormorant-garamond.css` for reference. |

```bash
python3 docs/build.py            # inline the font and render the PDF
python3 docs/build.py --no-pdf   # inline only
```

Edit `index.html` directly, then re-run the build. The inlined font block is delimited by comment markers and is replaced in place, so repeated runs stay clean.

## Two font tracks

`index.html` carries four woff2 subsets (roman and italic, latin and latin-ext). The PDF is rendered from a throwaway copy that inlines the static TTFs instead.

This is not redundancy. Headless Chrome does not decode woff2 in this environment and falls back to a system serif without reporting anything, which is easy to miss because the output still looks plausible. `build.py` therefore checks the finished PDF for an embedded Cormorant face and fails loudly if it finds none. Chrome embeds an instanced variable font as a Type3 subset carrying `/FontName` rather than `/BaseFont`, so the check looks for both.

## Source and figures

The prose is maintained as [`grant/project_overview.md`](../grant/project_overview.md). The four figures are hand-written inline SVG rather than generated, since they are explanatory rather than data plots; the numbers in them come from the committed analyses:

| Figure | Source |
|---|---|
| 1 · splice architecture and products | [`analysis/derive_srl_products.py`](../analysis/derive_srl_products.py) |
| 2 · evidence audit and colocalization | [`analysis/evidence_audit/`](../analysis/evidence_audit/) |
| 3 · public RNA-seq and depth | [`analysis/stage0_feasibility/`](../analysis/stage0_feasibility/) |
| 4 · stage plan | [`grant/anthropic_application.md`](../grant/anthropic_application.md) |

Changing a number in an analysis means changing it in the figure by hand. The consistency tests do not cover this directory.

## Things that drift

Three values live in more than one place and have to be moved together. None is checked by CI.

| Value | Where it appears |
|---|---|
| Page count | the table above, after every `build.py` run that changes the length |
| Contact name and address | the closing line of `index.html` and of [`grant/project_overview.md`](../grant/project_overview.md) |
| Figure numbers | the inline SVGs here and the analyses they come from |

`build.py` reports the page count it produced, so check it against the table whenever the prose changes.

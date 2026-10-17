"""Update framework labels while preserving its existing vector layout.

Requires PyMuPDF (``python -m pip install pymupdf``). Outputs PDF, PNG, and
SVG under code/paper_result without modifying external manuscript folders.
"""

from pathlib import Path
import hashlib
import shutil
import sys


ROOT = Path(__file__).resolve().parent
try:
    import pymupdf as fitz
except ImportError:
    sys.path.insert(0, str(ROOT / "tmp" / "pymupdf_lib"))
    try:
        import pymupdf as fitz
    except ImportError as exc:
        raise SystemExit("Install PyMuPDF: python -m pip install pymupdf") from exc

LAYOUT = ROOT / "code" / "figure_sources" / "HEARGRN_framework_layout.pdf"
OUT = ROOT / "code" / "paper_result"


def render() -> None:
    if not LAYOUT.is_file():
        LAYOUT.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / "paper" / "figures" / "HEARGRN_framework.pdf", LAYOUT)
    OUT.mkdir(parents=True, exist_ok=True)
    document = fitz.open(LAYOUT)
    page = document[0]
    from matplotlib.font_manager import findfont, FontProperties
    fonts = {
        False: ("FigureArial", Path(findfont(FontProperties(family="DejaVu Sans")))),
        True: ("FigureArialBold", Path(findfont(FontProperties(family="DejaVu Sans", weight="bold")))),
    }

    # Original text, revised text, alignment, size override.
    edits = [
        ("Choose next query", "Next evidence selection", "left", 16),
        ("Budget", "State", "center", None),
        ("Rank eligible (edge, evidence) pairs",
         "Rank eligible hypothesis-evidence pairs", "center", 11),
        ("Next query: (edge h, evidence q)",
         "Next pair: (hypothesis h, evidence q)", "center", 11),
        ("new eligible pair while budget remains",
         "Update candidates and evidence states", "center", None),
        ("Uncertain candidates and query history remain available for audit.",
         "Uncertain candidates and evidence records remain available for audit.",
         "left", None),
    ]
    spans = [s for b in page.get_text("dict")["blocks"] if "lines" in b
             for line in b["lines"] for s in line["spans"]]
    replacements = []
    for old, new, alignment, size in edits:
        matches = [s for s in spans if s["text"] == old]
        if len(matches) != 1:
            raise ValueError(f"Expected exactly one label: {old!r}")
        span = matches[0]
        rect = fitz.Rect(span["bbox"])
        page.add_redact_annot(rect, fill=False)
        bold = "Bold" in span["font"]
        fontname, fontfile = fonts[bold]
        size = size or span["size"]
        width = fitz.Font(fontfile=str(fontfile)).text_length(new, fontsize=size)
        x = span["origin"][0]
        if alignment == "center":
            x = (rect.x0 + rect.x1 - width) / 2
        if old == "Choose next query" and x + width > 337:
            raise ValueError("Step 4 title exceeds its card")
        if old.startswith(("Rank eligible", "Next query")) and width > 246:
            raise ValueError("Selection label exceeds its box")
        replacements.append((span, new, x, size, fontname))

    # Remove only old text. Keep nearby connectors, fills, and illustrations.
    page.apply_redactions(images=0, graphics=0)
    for fontname, fontfile in fonts.values():
        page.insert_font(fontname=fontname, fontfile=str(fontfile))
    for span, new, x, size, fontname in replacements:
        color = tuple(((span["color"] >> shift) & 255) / 255 for shift in (16, 8, 0))
        page.insert_text((x, span["origin"][1]), new,
                         fontname=fontname, fontsize=size, color=color)

    pdf = OUT / "HEARGRN_framework.pdf"
    document.save(pdf, garbage=4, deflate=True)
    document.close()
    with fitz.open(pdf) as check:
        text = " ".join(check[0].get_text().split())
        assert "budget" not in text.lower()
        assert "Next evidence selection" in text
        check[0].get_pixmap(matrix=fitz.Matrix(2, 2), alpha=False).save(
            OUT / "HEARGRN_framework.png")
        # Use glyph paths to preserve mathematical notation and font appearance.
        (OUT / "HEARGRN_framework.svg").write_text(
            check[0].get_svg_image(text_as_path=True), encoding="utf-8")

    print(pdf)


if __name__ == "__main__":
    render()

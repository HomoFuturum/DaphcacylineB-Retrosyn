"""Build the one-slide summary deck (IMDA of Reagent A)."""
from __future__ import annotations

from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Emu, Inches, Pt

HERE = Path(__file__).resolve().parent
NAVY = RGBColor(0x12, 0x33, 0x55)
ACCENT = RGBColor(0x1F, 0x4E, 0x9C)
ORANGE = RGBColor(0xD1, 0x60, 0x3D)
INK = RGBColor(0x1E, 0x24, 0x2B)
MUTED = RGBColor(0x5A, 0x66, 0x72)
LIGHT = RGBColor(0xEE, 0xF2, 0xF7)
GREEN = RGBColor(0x2F, 0x7D, 0x4F)
FONT = "Segoe UI"


def textbox(slide, x, y, w, h, anchor=MSO_ANCHOR.TOP):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    for side in ("left", "right", "top", "bottom"):
        setattr(tf, f"margin_{side}", 0)
    return tf


def para(tf, text, size=10.5, bold=False, color=INK, space_after=3,
         space_before=0, align=PP_ALIGN.LEFT, first=False, line=1.0, italic=False):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = align
    p.space_after = Pt(space_after)
    p.space_before = Pt(space_before)
    p.line_spacing = line
    r = p.add_run()
    r.text = text
    r.font.size = Pt(size)
    r.font.bold = bold
    r.font.italic = italic
    r.font.color.rgb = color
    r.font.name = FONT
    return p


def bullets(tf, items, size=10.2, color=INK, space_after=4, first=False):
    for i, item in enumerate(items):
        p = para(tf, "", size=size, color=color, space_after=space_after,
                 first=(first and i == 0), line=0.95)
        r1 = p.runs[0]
        r1.text = "\u25aa  "
        r1.font.color.rgb = ACCENT
        r2 = p.add_run()
        r2.text = item
        r2.font.size = Pt(size)
        r2.font.color.rgb = color
        r2.font.name = FONT


def heading(slide, x, y, w, text, color=ACCENT):
    tf = textbox(slide, x, y, w, 0.32)
    para(tf, text, size=12.5, bold=True, color=color, first=True, space_after=0)


def band(slide, x, y, w, h, fill, line=None):
    shp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y),
                                 Inches(w), Inches(h))
    shp.fill.solid()
    shp.fill.fore_color.rgb = fill
    if line is None:
        shp.line.fill.background()
    else:
        shp.line.color.rgb = line
        shp.line.width = Pt(0.75)
    shp.shadow.inherit = False
    return shp


def main():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    s = prs.slides.add_slide(prs.slide_layouts[6])

    band(s, 0, 0, 13.333, 1.05, NAVY)
    band(s, 0, 1.05, 13.333, 0.045, ORANGE)

    tf = textbox(s, 0.42, 0.06, 12.5, 0.44)
    para(tf, "Intramolecular Diels-Alder of Reagent A", size=25, bold=True,
         color=RGBColor(0xFF, 0xFF, 0xFF), first=True, space_after=0)
    tf = textbox(s, 0.44, 0.50, 12.5, 0.26)
    para(tf, "Transition-state validation, activation energies and complete "
             "diastereocontrol of the IMDA", size=12.5,
         color=RGBColor(0xC6, 0xD4, 0xE6), first=True, space_after=0)
    tf = textbox(s, 0.44, 0.76, 12.5, 0.22)
    para(tf, "ORCA GFN2-xTB OptTS / frequencies / IRC, refined with B97-3c single points  "
             "\u00b7  Reagent A \u2192 Product A (C592 R, C595 S)  \u00b7  27 Nov 2026",
         size=8.6, color=RGBColor(0x9F, 0xB4, 0xCC), first=True, space_after=0)

    s.shapes.add_picture(str(HERE / "reaction.png"), Inches(0.35), Inches(1.12),
                         width=Inches(12.63), height=Inches(1.82))

    # --- column 1 -------------------------------------------------------
    x1 = 0.35
    heading(s, x1, 3.02, 4.1, "1 \u00b7 Mechanism and validation")
    tf = textbox(s, x1, 3.38, 4.05, 3.45)
    bullets(tf, [
        "Concerted suprafacial 6\u03c0 IMDA: the (Z)-diene adds to the tethered imine; "
        "two new bonds C592-N671 and C595-C679.",
        "Closes a 6-membered ring fused to the 5-ring plus a 9-membered tether ring; "
        "all 7 original stereocentres retained.",
        "5 transition states located (XTB2 OptTS); each has exactly one imaginary "
        "mode, -375 to -382 cm\u207b\u00b9.",
        "Imaginary mode is the concerted C-N / C-C formation (C592 0.44, C679 0.41, "
        "N671 0.34, C595 0.26).",
        "IRC (30 steps each way) connects the folded reactant to the product basin: "
        "C1=C2 1.33, C=N 1.46 \u00c5.",
    ], first=True)

    s.shapes.add_picture(str(HERE / "ts_small.png"), Inches(x1 + 0.05), Inches(5.3),
                         width=Inches(3.95))

    # --- column 2 -------------------------------------------------------
    x2 = 4.62
    heading(s, x2, 3.02, 4.1, "2 \u00b7 Activation energies (kcal mol\u207b\u00b9)")
    rows = [("", "GFN2-xTB", "B97-3c"),
            ("Ea from global minimum", "16.2 \u2013 19.3", "24.7"),
            ("Ea from folded conformer", "10.8", "17.4"),
            ("\u0394E of reaction", "-47.9", "-19.9")]
    shape = s.shapes.add_table(len(rows), 3, Inches(x2), Inches(3.36),
                               Inches(4.05), Inches(1.32))
    tbl = shape.table
    tbl.columns[0].width = Inches(2.15)
    tbl.columns[1].width = Inches(0.95)
    tbl.columns[2].width = Inches(0.95)
    for i, row in enumerate(rows):
        tbl.rows[i].height = Inches(0.33)
        for j, val in enumerate(row):
            cell = tbl.cell(i, j)
            cell.text = ""
            cell.margin_left = Inches(0.07)
            cell.margin_right = Inches(0.05)
            cell.margin_top = Inches(0.02)
            cell.margin_bottom = Inches(0.02)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.fill.solid()
            if i == 0:
                cell.fill.fore_color.rgb = ACCENT
            else:
                cell.fill.fore_color.rgb = RGBColor(0xFF, 0xFF, 0xFF) if i % 2 else LIGHT
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.CENTER if j else PP_ALIGN.LEFT
            r = p.add_run()
            r.text = val
            r.font.size = Pt(9.8)
            r.font.name = FONT
            r.font.bold = (i == 0) or (j == 2 and i > 0)
            r.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF) if i == 0 else INK

    s.shapes.add_picture(str(HERE / "profile.png"), Inches(x2 + 0.22), Inches(4.76),
                         width=Inches(3.6))

    tf = textbox(s, x2, 6.36, 4.05, 0.5)
    bullets(tf, [
        "\u0394G\u2021(298) = 18.6 \u2013 20.7 kcal mol\u207b\u00b9 (XTB2); B97-3c TS relaxed "
        "with both forming bonds fixed; five pathways within 1.5 kcal mol\u207b\u00b9.",
    ], size=9.2, first=True, space_after=0)

    # --- column 3 -------------------------------------------------------
    x3 = 8.89
    heading(s, x3, 3.02, 4.1, "3 \u00b7 Face selectivity", color=ORANGE)
    tf = textbox(s, x3, 3.38, 4.05, 1.75)
    bullets(tf, [
        "Face B (opposite side of the diene) is repulsive: +36 (XTB2) / +42 (B97-3c) "
        "kcal mol\u207b\u00b9 at 3.0 \u00c5, rising as the bonds shorten; OptTS finds no saddle.",
        "Every reactive fold is face A (245 GFN2 + 3107 ETKDG conformers); (S,S) and "
        "(R,R) starts collapse onto the drawn TS.",
        "\u0394\u0394E\u2021 \u2265 17.5 \u2013 20 kcal mol\u207b\u00b9  \u2192  K \u2248 10\u207b\u00b9\u00b3 at 298 K  \u2192  "
        "de > 99.9999 %.",
    ], first=True, space_after=3)

    s.shapes.add_picture(str(HERE / "face.png"), Inches(x3 + 0.1), Inches(5.2),
                         width=Inches(3.82))

    # --- footer ---------------------------------------------------------
    band(s, 0.35, 6.95, 12.63, 0.42, LIGHT, line=RGBColor(0xC9, 0xD6, 0xE4))
    tf = textbox(s, 0.5, 6.95, 12.3, 0.42, anchor=MSO_ANCHOR.MIDDLE)
    p = para(tf, "", size=11.5, first=True, space_after=0, align=PP_ALIGN.CENTER)
    r = p.runs[0]
    r.text = "Outcome: "
    r.font.bold = True
    r.font.size = Pt(11.5)
    r.font.color.rgb = NAVY
    r.font.name = FONT
    r2 = p.add_run()
    r2.text = ("one DFT-validated IMDA channel (Ea \u2248 25 kcal mol\u207b\u00b9, "
               "\u0394E \u2248 -20 kcal mol\u207b\u00b9) and complete diastereocontrol \u2014 "
               "reaching the other diene face costs at least 17.5 kcal mol\u207b\u00b9 more.")
    r2.font.size = Pt(11.5)
    r2.font.color.rgb = INK
    r2.font.name = FONT

    out = HERE.parent / "IMDA_summary_slide.pptx"
    prs.save(str(out))
    print("saved", out, out.stat().st_size)


if __name__ == "__main__":
    main()

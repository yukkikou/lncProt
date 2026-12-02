#!/usr/bin/env python
"""Compose raster plates and preserve vector exports of individual panels.

Panels are authored at their intended plate widths. Raster plates are 600 dpi;
standalone panel PDFs preserve vector graphics and selectable text.
"""
import os
import shutil
import subprocess
import hashlib
import json
from datetime import datetime

from PIL import Image, ImageDraw, ImageFont

ROOT = os.environ.get("LNCPROT_DIR",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PAN = os.path.join(ROOT, "figure_build", "work", "panels_v9")
OUT = os.path.join(ROOT, "manuscript_package", "figures", "plates")
SINGLE = os.path.join(ROOT, "manuscript_package", "figures", "panels")
TMP = os.path.join(ROOT, "figure_build", "work", "plate_render")
DPI = 600
MM = DPI / 25.4
FONT = "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"
BAND_MM = 4.5      # letter band above every row
GAP_MM = 2.5       # between rows

for d in (OUT, SINGLE, TMP):
    os.makedirs(d, exist_ok=True)


def render(pdf):
    base = os.path.splitext(os.path.basename(pdf))[0]
    png = os.path.join(TMP, base + ".png")
    subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=png16m",
                    f"-r{DPI}", "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                    f"-sOutputFile={png}", pdf], check=True)
    return Image.open(png).convert("RGB")


def mm(px):
    return int(round(px * MM))


def export_panel(name):
    """Copy the vector panel and add 600 dpi PNG and TIF derivatives."""
    src = os.path.join(PAN, name + ".pdf")
    dst_dir = SINGLE
    shutil.copyfile(src, os.path.join(dst_dir, name + ".pdf"))
    im = render(src)
    im.save(os.path.join(dst_dir, name + ".png"), dpi=(DPI, DPI))
    im.save(os.path.join(dst_dir, name + ".tif"), dpi=(DPI, DPI),
            compression="tiff_lzw")
    return im


def _compose_vector_experiment(rows, out_name, title=None):
    """Experimental EPS compositor; not used for final exports."""
    width_pt = 183 * 72 / 25.4
    band_pt = BAND_MM * 72 / 25.4
    gap_pt = GAP_MM * 72 / 25.4
    row_heights = []
    for row in rows:
        row_heights.append(max(
            pdf_page_size(os.path.join(PAN, name + ".pdf"))[1] * wmm /
            pdf_page_size(os.path.join(PAN, name + ".pdf"))[0]
            for name, wmm in row))
    total_h_pt = sum(row_heights) + band_pt * len(rows) + gap_pt * (len(rows) - 1)
    ps_path = os.path.join(TMP, out_name + "_vector.ps")
    pdf_path = os.path.join(OUT, out_name + ".pdf")
    with open(ps_path, "w", encoding="ascii") as ps:
        ps.write("%!PS-Adobe-3.0\n")
        ps.write("/_plate_showpage /showpage load def /showpage {} def\n")
        ps.write(f"%%BoundingBox: 0 0 {int(width_pt + 1)} {int(total_h_pt + 1)}\n")
        ps.write("/LiberationSans-Bold findfont\n")
        ps.write("dup length dict begin {1 index /FID ne {def} {pop pop} ifelse} forall\n")
        ps.write("/Encoding ISOLatin1Encoding def currentdict end\n")
        ps.write("/PlateBold exch definefont pop\n")
        ps.write(f"<< /PageSize [{width_pt:.3f} {total_h_pt:.3f}] >> setpagedevice\n")
        letter = ord("A")
        y = total_h_pt
        for ri, (row, rh) in enumerate(zip(rows, row_heights)):
            y -= band_pt
            x = 0.0
            for name, wmm in row:
                src = os.path.join(PAN, name + ".eps")
                panel_w_pt = wmm * 72 / 25.4
                pw, ph = pdf_page_size(os.path.join(PAN, name + ".pdf"))
                scale = panel_w_pt / pw
                ps.write("gsave\n")
                ps.write(f"{x:.3f} {y - rh:.3f} translate {scale:.8f} dup scale\n")
                ps.write(f"({ps_string(src)}) run\n")
                ps.write("grestore\n")
                ps.write(f"/PlateBold findfont 8 scalefont setfont {x:.3f} {y + 2:.3f} moveto ({chr(letter)}) show\n")
                x += panel_w_pt
                letter += 1
            y -= rh
            if ri < len(rows) - 1:
                y -= gap_pt
        ps.write("showpage\n")
    panel_reads = [os.path.join(PAN, name + ".eps")
                   for row in rows for name, _ in row]
    subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dEPSCrop",
                    *[f"--permit-file-read={path}" for path in panel_reads],
                    "-sDEVICE=pdfwrite", "-dEmbedAllFonts=true",
                    f"-sOutputFile={pdf_path}", ps_path], check=True)
    print(f"{out_name}: vector PDF {width_pt / 72 * 25.4:.1f} mm wide")
    return pdf_path


def pdf_page_size(path):
    info = subprocess.run(["pdfinfo", path], check=True, capture_output=True,
                          text=True).stdout
    line = next(x for x in info.splitlines() if x.startswith("Page size:"))
    return tuple(float(v) for v in line.split(":", 1)[1].replace("pts", "").split("x"))


def ps_string(path):
    return path.replace("\\\\", "\\\\\\\\").replace("(", "\\\\(").replace(")", "\\\\)")


def compose_raster(rows, out_name, title=None):
    """rows: list of lists of (panel_name, width_mm)."""
    band = mm(BAND_MM)
    gap = mm(GAP_MM)
    width = int(round(183 * MM))

    rendered = {}
    provenance = []
    for row in rows:
        for name, _ in row:
            if name not in rendered:
                rendered[name] = export_panel(name)

    row_heights = []
    for row in rows:
        h = 0
        for name, wmm in row:
            im = rendered[name]
            h = max(h, int(round(im.height * (wmm * MM) / im.width)))
        row_heights.append(h)

    total_h = sum(row_heights) + band * len(rows) + gap * (len(rows) - 1)
    canvas = Image.new("RGB", (width, total_h), "white")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype(FONT, int(8 * DPI / 72))
    letter = ord("A")
    y = 0
    for row, rh in zip(rows, row_heights):
        x = 0
        for name, wmm in row:
            im = rendered[name]
            w = int(round(wmm * MM))
            # Permit only pixel-rounding tolerance, not silent panel rescaling.
            if abs(im.width - w) > 2:
                raise ValueError(f'{name} authored width {im.width}px differs from allocated {w}px')
            if im.width != w:
                im = im.resize((w, int(round(im.height * w / im.width))),Image.LANCZOS)
            canvas.paste(im, (x, y + band))
            src = os.path.join(PAN, name + '.pdf')
            provenance.append(dict(panel=name, letter=chr(letter), width_mm=wmm,
                source_pdf_sha256=hashlib.sha256(open(src,'rb').read()).hexdigest(),
                rendered_rgb_sha256=hashlib.sha256(im.tobytes()).hexdigest(),
                box=[x,y+band,x+im.width,y+band+im.height]))
            draw.text((x, y + band - mm(1.2)), chr(letter), font=font,
                      fill="black", anchor="ls")
            letter += 1
            x += w
        y += band + rh + gap

    base = os.path.join(OUT, out_name)
    canvas.save(base + ".png", dpi=(DPI, DPI))
    canvas.save(base + ".pdf", "PDF", resolution=DPI)
    canvas.save(base + ".tif", dpi=(DPI, DPI), compression="tiff_lzw")
    evidence_dir = os.environ.get('LNCPROT_ASSEMBLY_DIR', os.path.join(ROOT,'figure_build','work','revision_v47'))
    os.makedirs(evidence_dir,exist_ok=True)
    record=dict(figure=out_name,generated=datetime.now().isoformat(),panels=provenance,
        plate_png_sha256=hashlib.sha256(open(base+'.png','rb').read()).hexdigest(),
        dimensions_px=list(canvas.size),dpi=DPI,alignment='top')
    with open(os.path.join(evidence_dir,out_name+'_assembly.json'),'w') as fh:
        json.dump(record,fh,indent=2)
    print(f"{out_name}: {canvas.width/MM:.1f} x {canvas.height/MM:.1f} mm, "
          f"{letter-ord('A')} panels")
    return canvas


FIG1 = [[('F1A_schematic',70),('F1B_counts',55),('F1C_species',58)],
        [('F1D_gradient',183)],
        [('F1E_gc',61),('F1F_cpgoe',61),('F1G_tata',61)]]
FIG2 = [[('F2A_motifs',61),('F2B_cage_fraction',61),('F2C_output',61)],
        [('F2D_pair_rho',61),('F2E_nascent',61),('F2F_conservation',61)]]
FIG3 = [[('F3A_te_coverage',60),('F3B_te_tss',60),('F3C_te_age',63)],
        [('F3D_perturb',60),('F3E_chromhmm',60),('F3F_tf_ltr',63)]]
FIG4 = [[('F4A_age',70),('F4B_phylop',55),('F4C_substitutions',58)],
        [('F4D_coloc',85),('F4E_prom_body',98)]]
FIG5 = [[('F5A_gtex_share',80),('F5B_tcga_up',50),('F5C_ltr_derep',53)],
        [('F5D_specificity',90),('F5E_pair_programme',93)]]
FIG6 = [[('F6A_confusion',91),('F6B_roc',92)],
        [('F6C_validation',91),('F6D_liftover',92)]]
SF1 = [[('S4A_refined_subset',82),('S4B_trait_order',101)]]
SF2 = [[('S2A_spacing',55),('S2B_within100',75),('S2C_mouse_active',53)]]
SF3 = [[('S1A_decayed',91),('S1B_erna',92)],[('S1C_methylation',183)]]
SF4 = [[('S3A_ltr_tissue',115),('S3B_rank',68)],
       [('S3C_tau_concordance',91),('S3D_ltr_score',92)]]
SF5 = [[('S5A_func_tiers',91),('S5B_cancer_share',92)],
       [('S5C_matched_OR',105),('S5D_mechanism',78)]]

SPECS = {"Figure1": FIG1, "Figure2": FIG2, "Figure3": FIG3, "Figure4": FIG4,
         "Figure5": FIG5, "Figure6": FIG6,
         "SupplementaryFigure1": SF1, "SupplementaryFigure2": SF2,
         "SupplementaryFigure3": SF3, "SupplementaryFigure4": SF4,
         "SupplementaryFigure5": SF5}


def compose(rows, out_name, title=None):
    """Build raster plate derivatives while retaining separate vector panel PDFs."""
    canvas = compose_raster(rows, out_name, title)
    return canvas

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Build selected v9 figure plates")
    parser.add_argument("figures", nargs="+", choices=list(SPECS))
    args = parser.parse_args()
    for name in args.figures:
        compose(SPECS[name], name)

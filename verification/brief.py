# verification/brief.py
"""Two printable pages for lab review, using the original vector figure and the audited results."""
from pathlib import Path
import hashlib
import pymupdf as pdf
from matplotlib.font_manager import FontProperties, findfont

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUT = ROOT / "Review.pdf"
W, H = 612, 792
ink = (.07, .18, .26)
dark = (.13, .23, .30)
muted = (.27, .37, .44)
teal = (.00, .40, .36)
purple = (.40, .22, .59)
line = (.78, .85, .87)
faces = {}
for key, family, weight in [("Text", "DejaVu Sans", "normal"), ("Bold", "DejaVu Sans", "bold"),
                            ("Title", "DejaVu Serif", "bold")]:
    file = findfont(FontProperties(family=family, weight=weight), fallback_to_default=False)
    faces[key] = (str(file), pdf.Font(fontfile=str(file)))


def text(x, y, string, size=10, face="Text", color=dark, limit=574):
    file, font = faces[face]
    assert x + font.text_length(string, fontsize=size) <= limit, string
    assert all(font.has_glyph(ord(s)) for s in string), string
    page.insert_text((x, y), string, fontname=face, fontfile=file, fontsize=size, color=color)


def paragraph(x, y, value, size=10, width=536, leading=14, color=dark):
    words = value.split()
    part = ""
    for word in words:
        more = (part + " " + word).strip()
        if faces["Text"][1].text_length(more, fontsize=size) > width:
            text(x, y, part, size, color=color, limit=x+width)
            part = word
            y += leading
        else:
            part = more
    text(x, y, part, size, color=color, limit=x+width)
    return y


def setup(doc, n, label):
    global page
    page = doc.new_page(width=W, height=H)
    text(38, 35, "FERGUSON LAB     /     " + label, 8.4, "Bold", teal)
    text(436, 35, "19 DEC 2026      ·      " + str(n) + " / 2", 8.3, "Bold", muted)
    page.draw_line((38, 46), (574, 46), color=teal, width=1.4)
    page.draw_line((38, 746), (574, 746), color=line, width=.8)
    text(38, 765, "Private research record    /    Math1-Cre mouse cerebellum", 8.2, "Text", muted)
    text(401, 765, "Full report in Review.html", 8.2, "Bold", teal)


def research(doc):
    setup(doc, 1, "BAP1 AND NEURONAL DEVELOPMENT")
    text(38, 79, "Opposite changes in modified CG after Bap1 loss", 18.9, "Title", ink)
    end = paragraph(38, 102, "In controls, two groups of regions rise from about 31% modified CG at P12 to 64% in adults. "
        "Adult Bap1 mutants reach about 55% where H3K4me3 and RING1B increase together, and 69% where H3K27ac decreases. "
        "Both groups have less 5hmCG than controls. The strand favored by local sequence loses part of its advantage in both groups.", 10.4, leading=14.3)
    assert end < 151, end
    page.draw_rect((38, 162, 574, 219), fill=(.946, .967, .967), width=0)
    text(49, 179, "Modified CG, mutant − control (points)", 9.0, "Bold", ink)
    text(382, 179, "H3K4me3 + RING1B ↑", 8.1, "Bold", purple)
    text(492, 179, "H3K27ac ↓", 8.1, "Bold", teal)
    for y, name, kr, ac in [(195, "Matched on normal DNA and genomic features", "−8.76", "+4.46"),
                            (209, "Also requiring comparable positive H2AK119ub read changes", "−7.46", "+7.36")]:
        text(49, y, name, 9.0)
        text(404, y, kr, 9.0, "Bold", purple)
        text(492, y, ac, 9.0, "Bold", teal)
    paragraph(38, 235, "The table uses 500 bp windows. The figure uses sampled CpGs covered on both strands in both assays, "
        "representing 63–66% of the original matched weight.", size=9.1, color=muted, leading=12)
    with pdf.open(HERE / "same_sites.pdf") as fig:
        assert len(fig) == 1 and fig[0].get_text().count("H3K4me3") == 1
        page.show_pdf_page(pdf.Rect(16, 260, 596, 640), fig, 0)
    page.draw_line((38, 638), (574, 638), color=line, width=.8)
    text(38, 655, "What the comparison establishes", 11, "Bold", ink)
    end = paragraph(38, 672, "The size of the measured H2AK119ub gain alone does not determine the DNA response. These are "
        "selected regions in bulk tissue. Matching on additional mutant chromatin responses reduces the gap from 13.22 to "
        "4.73 points and leaves both means negative. The strand results agree on average but weakly at individual CpGs. "
        "An independent granule-lineage cohort could test both observations at the same fixed positions.", 9.8, leading=13)
    assert end <= 716, end
    text(38, 734, "Evidence    /    FINDINGS.md    ·    verification/README.md    ·    verification/regions/", 8.2, "Bold", teal)


def corrections(doc):
    setup(doc, 2, "MANUSCRIPT AND ANALYSIS REVIEW")
    text(38, 79, "Corrections before reusing the figures", 20.2, "Title", ink)
    paragraph(38, 103, "The original laboratory files are intact. The correction register links the replacement figures, "
        "counts, scripts, version fingerprints and unresolved issues. Each path below is relative to the research folder.", 10.1)
    entries = [
        ("Histone draft 4M and S1G", "Check the artwork against the archived runs",
         "The randomizer in the runs matching the Methods sampled outside the intended regions. The legends suggest other "
         "versions. Hold those stars and z-scores until the submitted panels are identified. At full developmental peaks, adult "
         "H2AK119ub losses recur at 4,078/12,963 normal losses vs 5,559/27,307 others. That excess vanishes at 401 bp summits.",
         "reviews/histone_overlap/versions.md    ·    reviews/final/histone/README.md"),
        ("Hi-C 1C, 2E and 4G", "Replace the first two overlap backgrounds",
         "After correcting the tested population and masking bins before merging, A overlaps 12,582/16,415 H2AK119ub gains "
         "and 20,017/24,233 other tested peaks. The log₂ odds ratio changes from +0.41 to −0.53. The latest 4G labels are correct. "
         "Choosing loop coordinates by prior differential FDR also favors larger effects.",
         "reviews/audit_contacts/panels.md    ·    reviews/audit_contacts/loops/README.md"),
        ("MeCP2-GST and DNA", "Retire the §74 odds ratio of 5.16",
         "A GST table restricted to 5mCG hits entered a wider gene comparison. With measured assignments, "
         "the nearest-peak odds ratio is 1.79. Requiring a gain within the gene and testing DNA pools gives 298/574 joint calls "
         "vs 4,397/13,989 for higher 5mCG and lower 5hmCG, odds ratio 2.36 [1.93, 2.88]. GST does not measure endogenous binding.",
         "reviews/final/gst.md    ·    reviews/audit_methylation/impact.md"),
        ("Gene and peak DNA", "Use restored coordinates and pool-level models",
         "At full adult H2AK119ub gains, 4,967/16,471 have a supported 5mCG increase vs 2,243/19,085 below the H2AK119ub "
         "cutoff. Another 1,291 of those 16,471 have a supported decrease. Correcting the missing base at the boundary "
         "changes eleven test calls across all four gene and peak collections.",
         "reviews/final/coordinates/README.md    ·    reviews/final/coordinates/changed_calls.tsv"),
        ("RNA and TET", "Remove the claim of a general adult Tet RNA decrease",
         "The adult workbook log₂ estimates for Tet1, Tet2 and Tet3 are +0.146, +0.053 and +0.005. No adjusted P value "
         "is below .05. Hold the historical TET knockout comparison too. A threshold converted positive knockout signals "
         "to zero. Enzyme activity remains unresolved.",
         "investigations/rna/REPORT.md    ·    reviews/tet_legacy/README.md"),
        ("Developmental RNA", "Separate the magnitude of change from the hit count",
         "With five pairs at each stage, 20/21 adult subsets have more discoveries at q < .05 plus a 1.5-fold cutoff. "
         "At q < .05 alone, none do under the standard adjusted test. Recurring expression changes still tend to be larger "
         "in adults. Among 398 genes with an age interaction, 119 have a larger early estimate.",
         "reviews/final/rna/README.md    ·    reviews/final/rna/rna_comparison.pdf"),
    ]
    for i, (subject, action, body, path) in enumerate(entries):
        y = 147 + i * 98
        page.draw_line((38, y-13), (574, y-13), color=line, width=.7)
        text(38, y, subject, 9.5, "Bold", teal, limit=201)
        text(205, y, action, 9.65, "Bold", ink)
        end = paragraph(38, y+16, body, 9.55, leading=12.25)
        assert end <= y+56, (subject, end-y)
        text(38, y+71, path, 8.1, "Text", muted)
    text(38, 733, "Correction register    /    reviews/final/README.md", 8.4, "Bold", teal)


if __name__ == "__main__":
    with pdf.open() as doc:
        research(doc)
        corrections(doc)
        doc.set_metadata({"title": "BAP1 and the developing cerebellar genome", "author": "Astra, Ferguson Lab review"})
        doc.set_toc([[1, "DNA and the two strands of a CpG", 1], [1, "Manuscript corrections", 2]])
        doc.subset_fonts()
        data = doc.tobytes(garbage=4, deflate=True)
    with pdf.open(stream=data, filetype="pdf") as result:
        assert len(result) == 2
        for n, p in enumerate(result):
            words = p.get_text("words")
            assert len(words) > 155 and all(0 < w[0] < w[2] < W and 0 < w[1] < w[3] < H for w in words)
            print("Page", n+1, "words inside page", len(words))
        assert "−9.29" in result[0].get_text() and "4,967" in result[1].get_text()
    OUTPUT.write_bytes(data)
    print(OUTPUT.name, len(data), hashlib.sha256(data).hexdigest())

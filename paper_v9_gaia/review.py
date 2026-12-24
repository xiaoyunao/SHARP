from pathlib import Path
from PIL import Image, ImageDraw
import pymupdf as pdf, sys, re, csv

o = Path("private/original")
m = Path("manuscript")
docs = [pdf.open(p / "manuscript.pdf") for p in [o, m]]
for name in [
    "sections/06_transient_sources.tex",
    "sections/appendix_supernova.tex",
    "figures/fig09_flow_chart.png",
    "figures/fig10_cutouts.png",
    "figures/fig02_workflow.pdf",
    "figures/annual/fig04_activity_and_cadence.pdf",
    "annual_numbers.tex",
    "references.bib",
    "software.tex",
]:
    assert (o / name).read_bytes() == (m / name).read_bytes(), name
a, b = docs
print(len(a), len(b))
for p in [o, m]:
    doc = pdf.open(p / "figures/fig01_exposure.pdf")
    hashes = [i["digest"] for i in doc[0].get_image_info(hashes=True)]
    if p == o:
        original_hashes = hashes
    else:
        assert hashes == original_hashes
    print("fig1", len(hashes), len(doc[0].get_drawings()))
for j in range(0, max(map(len, docs)), 9):
    canvas = Image.new("RGB", (6 * 205, 3 * 275), "#b5b5b5")
    for i in range(9):
        for k, doc in enumerate(docs):
            if j + i >= len(doc):
                continue
            page = doc[i + j]
            pm = page.get_pixmap(matrix=pdf.Matrix(0.325, 0.325))
            im = Image.frombytes("RGB", (pm.width, pm.height), pm.samples)
            canvas.paste(im, (205 * (2 * (i % 3) + k), 275 * (i // 3)))
    canvas.save(f"private/check{j}.png")
text = "\n".join(p.get_text() for p in b)
Path("private/paper.txt").write_text(text)
print(
    [
        w
        for w in [
            "??",
            "797,887",
            "80,591",
            "749,575",
            "45,960",
            "9,666",
            "20,549",
            "855 asteroids",
            "86 photometric",
            "Brown values",
            "The two discrepancies",
            "77,238",
        ]
        if re.search(r"(?<![0-9])" + re.escape(w), text)
    ]
)
assert "??" not in text
for f in sorted((m / "figures/annual").glob("*.pdf")):
    q = pdf.open(f)
    names = [s[3].split("+")[-1] for s in q[0].get_fonts()]
    print(f.name, sorted(set(names)))
    if "08" not in f.name and "04" not in f.name:
        g = pdf.open(o / "figures/annual" / f.name)
        assert max(abs(k - l) for k, l in zip(g[0].rect, q[0].rect)) < 0.5
        assert not any("Liberation" in s for s in names)
if "--verified" in sys.argv:
    assert "REVIEW ONLY" not in text and "Staged Gaia" not in text
    checks = [
        "777,266",
        "66,831",
        "44,569",
        "732,948",
        "6,618",
        "20,491",
        "9,631",
        "1,605",
        "3.04713",
        "6.09504",
        "Fig",
        "6.984",
        "9.12",
        "10.92",
        "10.4257",
    ]
    print("missing", [s for s in checks if s not in text])
    assert all(s in text for s in checks)
    assert all(
        r["verified"] == "yes" and r["evidence"] and r["post_gaia_tex"]
        for r in csv.DictReader(open(m / "review_inventory.csv"))
    )

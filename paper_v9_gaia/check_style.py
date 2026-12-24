from pathlib import Path
import pymupdf as pdf, numpy as np

for f in sorted(Path("private/baseline/figures/annual").glob("*.pdf")):
    a, b = [
        pdf.open(r / f.name)
        for r in [f.parent, Path("private/original/figures/annual")]
    ]
    z, w = [np.frombuffer(x[0].get_pixmap().samples, "uint8") for x in [a, b]]
    print(
        f.name,
        a[0].rect,
        b[0].rect,
        len(z) == len(w) and (z != w).mean(),
        [t[3] for t in b[0].get_fonts()][:4],
    )

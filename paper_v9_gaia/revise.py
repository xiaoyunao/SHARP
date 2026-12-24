"""Apply only the reviewed textual changes to an extracted v9 source tree."""

from pathlib import Path
import shutil, sys, subprocess, csv

o = Path("private/original")
m = Path("manuscript")
stage = Path("private/stage")
stage.mkdir(exist_ok=True)
for f in ["rebuild_values.py", "sample_values.tex"]:
    shutil.copy2(o / f, stage / f)
shutil.copy2("tables/inventory.csv", stage / "review_inventory.csv")
shutil.copy2("tables/inventory.csv", m / "review_inventory.csv")
subprocess.run([sys.executable, str(stage / "rebuild_values.py")], check=True)
values = (stage / "sample_values_verified.tex").read_text()
if "--verified" in sys.argv:
    prefix = r"\expandafter\def\csname SHARPvalue@"
    lines = [x for x in values.splitlines() if x.startswith(prefix)]
    assert len(lines) == 126
    values = (
        r"""\usepackage{xcolor}
\DeclareRobustCommand{\sv}[1]{{\csname SHARPvalue@#1\endcsname}}
"""
        + "\n".join(lines)
        + "\n"
    )
(m / "sample_values.tex").write_text(values)


def change(name, items):
    path = next(o.glob(name))
    text = path.read_text()
    for initial, final in items:
        assert text.count(initial) == 1, initial
        text = text.replace(initial, final)
    (m / path.relative_to(o)).write_text(text)


change(
    "frontmatter.tex",
    [
        (
            r"For five asteroids without periods in the catalogs searched, we find brightness cycles of \sv{pmin}--\sv{pmax}~hr, with competing daily aliases for two objects.",
            r"Four asteroids without periods in the catalogs searched show brightness cycles of \sv{pmin}--\sv{pmax}~hr. Similar successive maxima leave their rotation periods ambiguous.",
        )
    ],
)
change(
    "sections/03*.tex",
    [
        (
            r"a Gaia DR3 source \citep{GaiaDR3}.",
            r"a source in the Gaia DR3 astrometric catalog \citep{GaiaDR3}. We propagate positions from J2016.0 to mid-exposure using both proper-motion components when available. Otherwise we use the catalog position. We impose no magnitude cut on Gaia sources and do not substitute a second detection.",
        ),
        (
            r"We fit the full track and subsets of linked pairs, requiring at least three positions and two linked pairs. The rms angular residual must not exceed $5\asec$ and no individual residual may exceed $8\asec$. Acceptable solutions have topocentric distances greater than 0.02~au at both ends and a final heliocentric speed below $35~{\rm km~s}^{-1}$.",
            r"We test the full track and subsets of linked pairs. Trial arcs must have topocentric distances greater than 0.02~au at both ends. The speed limit is $140~{\rm km~s}^{-1}$ for the initial trials and $35~{\rm km~s}^{-1}$ for the final heliocentric solution. We require at least two linked pairs and three retained positions. The radial residuals of the retained positions must have an rms of at most $5\asec$ and a maximum of at most $8\asec$. A separate linear fit to all positions in the tangent plane must have an rms residual of at most $10\asec$.",
        ),
    ],
)
change(
    "sections/05*.tex",
    [
        (
            r"For \sv{later} of the \sv{accepted} objects with measured periods, the telescope returned to the same field in a later observing block on at least one night.",
            r"For \sv{later} of the \sv{accepted} objects with measured periods, at least one night included more than three measurements in a single field spanning multiple scheduled observing blocks.",
        ),
        (
            r"The two discrepancies, (1514) Ricouxa and (1557) Roehla, have the frequency spacing of daily aliases",
            r"The sole discrepancy, (1557) Roehla, has the frequency spacing of a daily alias",
        ),
        (
            r"For the five objects in Table~\ref{tab:five} we found no period in these catalogs or in the Minor Planet Physical Properties Catalogue.",
            r"Four accepted signals have no counterpart in the period catalogs searched. Table~\ref{tab:five} also lists (104179) as an example of a peak sensitive to the omission of one night. We found no period for any of the five in the catalogs above or in the Minor Planet Physical Properties Catalogue.",
        ),
        (
            r"Their photometric periods range from",
            r"The four accepted photometric periods range from",
        ),
        (
            r"\caption{Photometric Periods of Five Asteroids without Reference Periods}",
            r"\caption{Four Photometric Periods and One Tentative Signal without Reference Periods}",
        ),
        (
            r"The sample was selected using the survey magnitudes.",
            r"We applied the selection criteria to the survey magnitudes.",
        ),
        (
            r"After correction the preferred peak of (104179) remains the same, but its separation from the competing alias falls below the selection threshold",
            r"We exclude (104179) from the accepted sample because its frequency fails the omitted-night test. The corrected fit also fails the peak-separation criterion",
        ),
        (
            r"A compact optical ghost in three exposures of the same field. Each panel shows the same detector region. The arrows show the displacements of the ghost and a field star relative to the middle exposure. The two features move in opposite directions on the detector.",
            r"A compact optical ghost on 2026 September~2. The panels show the same $109\times109$ pixels at the indicated exposure midpoints. For display we subtracted the median sky in each cutout, applied a Gaussian of $\sigma=1.05$ pixels, and used a common intensity scale. Arrows show the detector shifts of the ghost (orange) and a star (blue) relative to the middle exposure, magnified by a factor of three.",
        ),
        (
            r"Of \sv{ctrlTriples} overlapping triples,",
            r"Of \sv{ctrlTriples} overlapping triples with the same asteroid identity and two linked pairs,",
        ),
    ],
)
change(
    "sections/appendix_periods.tex",
    [
        (
            r"The trial correction reduces the BIC separation from \sv{bicBefore} to \sv{bicAfter}, below the threshold of 10 in Table~\ref{tab:selection}. The longer solution lies outside the plotted window and is slightly favored in a separate fit with a 10-pixel diameter aperture. The aperture test compares shapes at fixed frequency.",
            r"Omitting September~3 favors a 6.984~hr period outside the plotted window. Only eight of nine omissions recover the original frequency or a harmonic, below the 90\% requirement in Table~\ref{tab:selection}. The trial correction also reduces the BIC separation from \sv{bicBefore} to \sv{bicAfter}, below the threshold of 10.",
        ),
        (
            r"For (1514) Ricouxa, the \sv{ricP}~hr signal is $\sv{ricAlias}$~d$^{-1}$ above the frequency of the published 10.4247~hr rotation. Omitting 2026 March~8 favors another alias at \sv{ricOmit}~hr.",
            r"For (1514) Ricouxa, the \sv{ricP}~hr peak fails the selection criteria. Omitting 2026 May~8 favors a period of \sv{ricOmit}~hr, close to the published 10.4247~hr rotation.",
        ),
        (
            r"Light curves after the trial spatial correction.",
            r"Light curves after the trial spatial correction. The second row shows the tentative signal of (104179).",
        ),
    ],
)
change(
    "sections/07*.tex",
    [
        (
            r"For the five asteroids without catalog periods, the preferred frequencies were unchanged, although the relative strengths of competing peaks changed.",
            r"For all five examples in Table~\ref{tab:five}, the preferred peaks remained in the same frequency intervals. Their separation from competing peaks changed, especially for (104179).",
        )
    ],
)
change(
    "sections/04*.tex",
    [
        (
            "Of 54,398 unfiltered 30~s exposures,",
            "Of 54,398 unfiltered exposures with a nominal duration of 30~s,",
        ),
        (
            r"We tested a spatial correction derived from the stellar residuals across the detector. In an independent set of 474 pairs of overlapping exposures taken on the same night,",
            r"We tested a spatial correction derived from stellar residuals across the detector. In 474 pairs of overlapping exposures taken on the same night, measurements of independent stars showed that",
        ),
    ],
)

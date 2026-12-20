"""Read curves back from the vector figures of the SI and of an early draft.

Much of the original data was lost, but the paper's plots survive as vector
graphics, so their points can be recovered exactly rather than traced by eye:

- SI Fig. S1 (published SI, page S12): Mb and IFABP S(q).
- Draft Figs. 3-5 (``data/raw/draft-manuscript``): I(q)/C_P and the apparent form
  factor of all three proteins, and CGSB S(q), including BPTI at ε = 0.005 kT.

Regenerate both CSVs in ``data/raw/digitized`` with::

    uv run --group figure python -m hsy_saxs.digitize path/to/jp505809v_si_001.pdf

The published SI PDF is not redistributed; see https://doi.org/10.1021/jp505809v.
"""

import csv
import itertools
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

STRUCTURE_FACTORS = "structure_factors.csv"
INTENSITIES = "intensities.csv"
S_COLUMNS = ("source", "protein", "c_mM", "series", "q_per_nm", "S")
I_COLUMNS = ("source", "protein", "c_mM", "series", "panel", "q_per_nm", "I_per_mM")

_RED, _GREEN, _BLUE, _BLACK = "red", "green", "blue", "black"
_COLOURS = {(1.0, 0.0, 0.0): _RED, (0.0, 0.5, 0.0): _GREEN, (0.0, 0.0, 1.0): _BLUE}
_COLOURS[(0.0, 0.0, 0.0)] = _BLACK


@dataclass(frozen=True)
class _Panel:
    """One plot frame and what its marks mean.

    Frames are in PDF points, read from the axis lines and tick marks. ``y`` is
    the axis value at the bottom and top edges: log10 of it for a log axis.
    """

    frame: tuple[float, float, float, float]  # left, right, top, bottom
    q: tuple[float, float]  # nm⁻¹ at left and right edges
    y: tuple[float, float]
    curves: dict  # (colour, mark) -> (protein, c_mM or None, series)
    log: bool = False
    name: str = "main"
    # Points just outside a frame are real data the plot did not clip. Inset
    # curves overshoot further; main curves keep >12 pt clear of the insets.
    margin: float = 2.0


@dataclass(frozen=True)
class _Figure:
    source: str
    page: int  # zero-based
    quantity: str  # "S" or "I"
    panels: list = field(default_factory=list)  # insets before the panels around them


def _by_colour(protein, concentrations, marks):
    colours = (_RED, _GREEN, _BLUE) if len(concentrations) == 3 else (_RED, _BLUE)
    return {
        (colour, mark): (protein, c, series)
        for colour, c in zip(colours, concentrations, strict=True)
        for mark, series in marks.items()
    }


_BPTI, _MB, _IFABP = [1.50, 6.12, 15.5], [0.480, 1.65], [1.00, 2.00, 4.00]
_LEFT, _RIGHT = 236.79, 406.86  # Figs. S1 and 4 share the frame width

# Mark kinds: "solid", a dash pattern, "dot" (filled) or "circle" (stroked).
_S1 = {"solid": "experiment", "dot": "cgsb", "[ 6 6 ] 0": "hsy"}
_FIG4 = {"solid": "experiment", "[ 4 4 ] 0": "cgsb", "[ 1 4 ] 0": "hard_sphere"}


def _fig3():
    # Inset q-axes start at 0 on their left edge; scales from the tick spacing.
    # Inset y spans 10⁻² up to 2, 3 or 3.30 decades (IFABP: 13.74 pt per decade).
    left, right, inset_left, inset_right = 237.79, 407.87, 333.23, 401.26
    samples = [("BPTI", _BPTI, 165.09, 278.47, 0.6), ("Mb", _MB, 306.82, 420.21, 4)]
    samples.append(("IFABP", _IFABP, 448.55, 561.94, 4))
    insets = {
        "BPTI": (182.49, 227.84, 18.64, 0.0),
        "Mb": (324.22, 369.57, 17.903, 1.0),
        "IFABP": (465.95, 511.3, 14.79, -2 + 45.35 / 13.74),
    }
    panels = []
    for protein, concentrations, top, bottom, y_max in samples:
        curves = _by_colour(protein, concentrations, {"solid": "experiment"})
        for dashes in ("[ 3 3 ] 0", "[ 4 4 ] 0"):
            curves[(_BLACK, dashes)] = (protein, None, "aff")
        in_top, in_bottom, per_nm, decades = insets[protein]
        q_max = (inset_right - inset_left) / per_nm
        frame = (inset_left, inset_right, in_top, in_bottom)
        inset = _Panel(frame, (0, q_max), (-2, decades), curves, True, "inset", 8.0)
        panels.append(inset)
        panels.append(_Panel((left, right, top, bottom), (0, 3), (0, y_max), curves))
    return panels


_FIGURES = {
    "si": [
        _Figure(
            "SI Fig. S1",
            11,
            "S",
            [
                _Panel(
                    (_LEFT, _RIGHT, 228.25, 341.64),
                    (0, 3),
                    (0.5, 1.25),
                    _by_colour("Mb", _MB, _S1),
                ),
                _Panel(
                    (_LEFT, _RIGHT, 369.98, 483.37),
                    (0, 3),
                    (0.5, 1.25),
                    _by_colour("IFABP", _IFABP, _S1),
                ),
            ],
        )
    ],
    "draft": [
        _Figure("draft Fig. 3", 12, "I", _fig3()),
        _Figure(
            "draft Fig. 4",
            13,
            "S",
            [
                _Panel(
                    (_LEFT, _RIGHT, 151.54, 264.93),
                    (0, 3),
                    (0, 1.25),
                    _by_colour("BPTI", _BPTI, _FIG4),
                ),
                _Panel(
                    (_LEFT, _RIGHT, 293.28, 406.66),
                    (0, 3),
                    (0.5, 1.25),
                    _by_colour("Mb", _MB, _FIG4),
                ),
                _Panel(
                    (_LEFT, _RIGHT, 435.01, 548.39),
                    (0, 3),
                    (0.5, 1.25),
                    _by_colour("IFABP", _IFABP, _FIG4),
                ),
            ],
        ),
        _Figure(
            "draft Fig. 5",
            15,
            "S",
            [
                _Panel(
                    (232.28, 402.36, 72.86, 186.25),
                    (0, 3),
                    (0, 1.25),
                    {
                        **{
                            (colour, mark): (protein, c, series)
                            for colour, protein, c in [
                                (_RED, "BPTI", 15.5),
                                (_GREEN, "Mb", 1.65),
                                (_BLUE, "IFABP", 4.00),
                            ]
                            for mark, series in [
                                ("solid", "cgsb"),
                                ("[ 4 4 ] 0", "cgsb_eps0.05"),
                            ]
                        },
                        (_RED, "circle"): ("BPTI", 15.5, "cgsb_fixed_charge"),
                    },
                )
            ],
        ),
    ],
}


def extract(si=None, draft=None):
    """Read every curve from the given PDFs.

    Parameters
    ----------
    si
        Path to the published SI PDF, or None to skip SI Fig. S1.
    draft
        Path to the draft manuscript PDF, or None to skip draft Figs. 3-5.

    Returns
    -------
    list of dict
        One row per point, with keys `S_COLUMNS` for structure factors and
        `I_COLUMNS` for intensities, sorted by source, sample, series and q.
    """
    import pymupdf  # optional: only needed to regenerate the CSVs

    rows = []
    for key, pdf in (("si", si), ("draft", draft)):
        if pdf is None:
            continue
        with pymupdf.open(pdf) as doc:
            for figure in _FIGURES[key]:
                rows += _read(figure, doc[figure.page].get_drawings())
    return rows


def write_csvs(rows, directory):
    """Write `extract` output, rounded to the plots' precision (~1e-4 in S)."""
    directory = Path(directory)
    structure = [r for r in rows if "S" in r]
    intensity = [r for r in rows if "I_per_mM" in r]
    with (directory / STRUCTURE_FACTORS).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(S_COLUMNS)
        for r in structure:
            writer.writerow((*_sample(r), f"{r['q_per_nm']:.4f}", f"{r['S']:.4f}"))
    with (directory / INTENSITIES).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(I_COLUMNS)
        for r in intensity:
            writer.writerow(
                (
                    *_sample(r),
                    r["panel"],
                    f"{r['q_per_nm']:.4f}",
                    f"{r['I_per_mM']:.5g}",
                )
            )


def _sample(row):
    c = "" if row["c_mM"] is None else f"{row['c_mM']:g}"
    return row["source"], row["protein"], c, row["series"]


def _read(figure, drawings):
    points = {}
    for drawing in drawings:
        for colour, mark, x, y in _marks(drawing):
            panel = _panel(figure, x, y)
            if panel is None or (colour, mark) not in panel.curves:
                continue
            key = (panel.name, *panel.curves[(colour, mark)])
            points.setdefault(key, set()).add(_to_data(panel, x, y))
    value = "S" if figure.quantity == "S" else "I_per_mM"
    rows = []
    for key in sorted(points, key=lambda k: (k[1], k[2] or 0, k[3], k[0])):
        name, protein, c, series = key
        for q, v in sorted(points[key]):
            row = {
                "source": figure.source,
                "protein": protein,
                "c_mM": c,
                "series": series,
            }
            if figure.quantity == "I":
                row["panel"] = name
            rows.append(row | {"q_per_nm": q, value: v})
    return rows


def _marks(drawing):
    """(colour, mark kind, x, y) for each data point a PDF path draws."""
    if drawing["fill"] is not None:
        colour = _colour(drawing["fill"])
        rect = drawing["rect"]  # a filled dot: its centre is the data point
        return [(colour, "dot", (rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2)]
    colour = _colour(drawing["color"])
    items = drawing["items"]
    if items and all(item[0] == "c" for item in items):
        # Stroked circles, several to a path: a new one starts where the
        # outline jumps instead of continuing.
        circles = [[items[0]]]
        for previous, item in itertools.pairwise(items):
            if abs(item[1] - previous[4]) > 1e-3:
                circles.append([])
            circles[-1].append(item)
        return [
            (colour, "circle", *_centre([item[1] for item in outline]))
            for outline in circles
        ]
    dashes = drawing["dashes"] or ""
    mark = dashes if dashes.startswith("[ ") else "solid"
    ends = [p for item in items if item[0] == "l" for p in (item[1], item[2])]
    return [(colour, mark, p.x, p.y) for p in ends]


def _centre(points):
    return sum(p.x for p in points) / len(points), sum(p.y for p in points) / len(
        points
    )


def _colour(rgb):
    return _COLOURS.get(tuple(round(c, 1) for c in rgb)) if rgb else None


def _panel(figure, x, y):
    for panel in figure.panels:
        left, right, top, bottom = panel.frame
        m = panel.margin
        if left - 1 <= x <= right + 1 and top - m <= y <= bottom + m:
            return panel
    return None


def _to_data(panel, x, y):
    left, right, top, bottom = panel.frame
    q = panel.q[0] + (panel.q[1] - panel.q[0]) * (x - left) / (right - left)
    v = panel.y[0] + (panel.y[1] - panel.y[0]) * (bottom - y) / (bottom - top)
    if panel.log:
        v = math.pow(10, v)
    return round(q, 6), round(v, 7)


if __name__ == "__main__":
    from hsy_saxs.io import DIGITIZED, DRAFT_PDF

    write_csvs(extract(si=sys.argv[1], draft=DRAFT_PDF), DIGITIZED)

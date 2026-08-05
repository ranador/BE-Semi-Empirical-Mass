"""Altair chart builders and the visual tokens they reference.

Tokens are defined once here and referenced by role; no chart body carries a raw
hex value (CODE-21). Both themes are selected sets, not an automatic flip, and the
series/polarity hues were validated for colour-vision deficiency against each
mode's own surface.
"""

from __future__ import annotations

from dataclasses import dataclass

import altair as alt
import pandas as pd

import semf
from elements import nuclide_label


@dataclass(frozen=True)
class Tokens:
    """Chart chrome and data colours for one theme."""

    surface: str
    ink: str
    ink_secondary: str
    muted: str
    grid: str
    baseline: str
    series: str  # single-series / positive polarity
    negative: str  # negative polarity (diverging partner of `series`)


LIGHT = Tokens(
    surface="#fcfcfb",
    ink="#0b0b0b",
    ink_secondary="#52514e",
    muted="#898781",
    grid="#e1e0d9",
    baseline="#c3c2b7",
    series="#2a78d6",
    negative="#e34948",
)

DARK = Tokens(
    surface="#1a1a19",
    ink="#ffffff",
    ink_secondary="#c3c2b7",
    muted="#898781",
    grid="#2c2c2a",
    baseline="#383835",
    series="#3987e5",
    negative="#e66767",
)

# Mark specs: thin marks, rounded data ends, recessive chrome.
_LINE_WIDTH = 2
_CORNER_RADIUS = 4
_MARKER_SIZE = 130
_LABEL_SIZE = 12
_AXIS_TITLE_SIZE = 12

_TERM_ORDER = ["Volume", "Surface", "Coulomb", "Asymmetry", "Pairing"]

# Lowest A the stability curve plots by default — see stability_curve_chart.
_CURVE_START = 10

TERM_MEANING = {
    "Volume": "Each nucleon binds to its neighbours — scales with A",
    "Surface": "Nucleons at the surface have fewer neighbours — costs A^(2/3)",
    "Coulomb": "Protons repel every other proton — costs Z(Z-1)/A^(1/3)",
    "Asymmetry": "Unequal N and Z fills higher energy levels — costs (A-2Z)^2/A",
    "Pairing": "Like nucleons pair up: bonus if even-even, penalty if odd-odd",
}


def _chrome(chart: alt.Chart, tokens: Tokens) -> alt.Chart:
    """Apply the recessive grid/axis/legend treatment shared by every chart."""
    return (
        chart.configure_view(stroke=None)
        .configure_axis(
            labelColor=tokens.muted,
            titleColor=tokens.ink_secondary,
            titleFontSize=_AXIS_TITLE_SIZE,
            titleFontWeight="normal",
            gridColor=tokens.grid,
            domainColor=tokens.baseline,
            tickColor=tokens.baseline,
            labelFontSize=11,
        )
        .configure_legend(
            labelColor=tokens.ink_secondary,
            titleColor=tokens.ink_secondary,
            labelFontSize=11,
            titleFontSize=11,
        )
        .properties(background="transparent")
    )


def term_contributions_chart(
    energy: semf.BindingEnergy, tokens: Tokens
) -> alt.LayerChart:
    """Signed bar chart of the five term contributions to BE.

    Polarity, not identity: the diverging blue/red pair marks energy added vs.
    energy taken away. Every bar is directly labelled with its signed value, so
    the sign never rests on colour alone.
    """
    frame = pd.DataFrame(
        [
            {
                "term": name,
                "value": value,
                "label": f"{value:+,.1f}",
                "meaning": TERM_MEANING[name],
            }
            for name, value in energy.terms
        ]
    )

    # Pad the domain so the outside value labels have room; without it the widest
    # negative bar's label collides with the axis labels.
    values = [value for _, value in energy.terms] + [0.0]
    span = max(values) - min(values) or 1.0
    domain = [min(values) - 0.20 * span, max(values) + 0.12 * span]

    base = alt.Chart(frame).encode(
        y=alt.Y("term:N", sort=_TERM_ORDER, title=None),
        x=alt.X(
            "value:Q",
            title="Contribution to BE (MeV)",
            scale=alt.Scale(domain=domain, nice=False),
        ),
    )

    bars = base.mark_bar(
        cornerRadiusEnd=_CORNER_RADIUS, size=18
    ).encode(
        color=alt.condition(
            alt.datum.value >= 0,
            alt.value(tokens.series),
            alt.value(tokens.negative),
        ),
        tooltip=[
            alt.Tooltip("term:N", title="Term"),
            alt.Tooltip("value:Q", title="MeV", format="+,.2f"),
            alt.Tooltip("meaning:N", title="What it is"),
        ],
    )

    # Two label layers so a value never sits on top of its own bar.
    positive_labels = (
        base.transform_filter(alt.datum.value >= 0)
        .mark_text(align="left", dx=6, fontSize=_LABEL_SIZE, color=tokens.ink_secondary)
        .encode(text="label:N")
    )
    negative_labels = (
        base.transform_filter(alt.datum.value < 0)
        .mark_text(align="right", dx=-6, fontSize=_LABEL_SIZE, color=tokens.ink_secondary)
        .encode(text="label:N")
    )

    zero_rule = (
        alt.Chart(pd.DataFrame({"x": [0]}))
        .mark_rule(color=tokens.baseline, strokeWidth=1)
        .encode(x="x:Q")
    )

    layered = alt.layer(
        zero_rule, bars, positive_labels, negative_labels
    ).properties(height=210)

    return _chrome(layered, tokens)


def stability_curve_chart(
    curve: list[tuple[int, int, float]],
    selected: semf.BindingEnergy,
    tokens: Tokens,
) -> alt.LayerChart:
    """BE/A along the valley of stability, with the chosen nuclide marked.

    One series, so no legend box — the axis title names it and the single
    highlighted point is directly labelled.

    The plot starts at A = 10 rather than 2: below that the SEMF returns values
    down to about -2 MeV/nucleon (it predicts an *unbound* deuteron), which would
    spend 40% of the vertical range on a region the model cannot describe. Nothing
    is clipped — the axis always autoscales over what is drawn, and if the chosen
    nuclide is lighter than A = 10 the plot extends down to include it.
    """
    frame = pd.DataFrame(curve, columns=["mass_number", "atomic_number", "per_nucleon"])
    frame = frame[frame.mass_number >= min(_CURVE_START, selected.mass_number)]
    frame["nuclide"] = [
        nuclide_label(a, z) for a, z in zip(frame.mass_number, frame.atomic_number)
    ]

    hover = alt.selection_point(
        on="pointermove", nearest=True, fields=["mass_number"], empty=False
    )

    line = (
        alt.Chart(frame)
        .mark_line(strokeWidth=_LINE_WIDTH, color=tokens.series)
        .encode(
            x=alt.X("mass_number:Q", title="Mass number A", scale=alt.Scale(nice=False)),
            y=alt.Y(
                "per_nucleon:Q",
                title="Binding energy per nucleon BE/A (MeV)",
                scale=alt.Scale(zero=False, nice=True),
            ),
        )
    )

    # Invisible wide hit targets, so hovering does not demand pixel accuracy.
    hit_targets = (
        alt.Chart(frame)
        .mark_rule(opacity=0)
        .encode(
            x="mass_number:Q",
            tooltip=[
                alt.Tooltip("nuclide:N", title="Most stable"),
                alt.Tooltip("mass_number:Q", title="A"),
                alt.Tooltip("atomic_number:Q", title="Z"),
                alt.Tooltip("per_nucleon:Q", title="BE/A (MeV)", format=",.3f"),
            ],
        )
        .add_params(hover)
    )

    crosshair = (
        alt.Chart(frame)
        .mark_rule(color=tokens.baseline, strokeWidth=1)
        .encode(x="mass_number:Q")
        .transform_filter(hover)
    )

    marked = pd.DataFrame(
        [
            {
                "mass_number": selected.mass_number,
                "per_nucleon": selected.per_nucleon,
                "label": (
                    f"{nuclide_label(selected.mass_number, selected.atomic_number)}"
                    f"  {selected.per_nucleon:,.2f} MeV/nucleon"
                ),
            }
        ]
    )

    # Ink, not a second series hue: this is an annotation of the same curve. The
    # surface-coloured ring keeps it legible where it overlaps the line.
    marker = (
        alt.Chart(marked)
        .mark_point(
            filled=True,
            size=_MARKER_SIZE,
            color=tokens.ink,
            stroke=tokens.surface,
            strokeWidth=_LINE_WIDTH,
        )
        .encode(x="mass_number:Q", y="per_nucleon:Q")
    )

    # Flip the label inward near the right edge so it cannot run off the plot.
    near_right_edge = selected.mass_number > 0.7 * frame.mass_number.max()
    marker_label = (
        alt.Chart(marked)
        .mark_text(
            align="right" if near_right_edge else "left",
            dx=-12 if near_right_edge else 12,
            dy=-10,
            fontSize=_LABEL_SIZE,
            fontWeight="bold",
            color=tokens.ink,
        )
        .encode(x="mass_number:Q", y="per_nucleon:Q", text="label:N")
    )

    layered = alt.layer(
        line, crosshair, hit_targets, marker, marker_label
    ).properties(height=320)

    return _chrome(layered, tokens)

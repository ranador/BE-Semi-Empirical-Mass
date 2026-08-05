"""Streamlit front end for the Bethe-Weizsaecker semi-empirical mass formula.

Take a mass number A and a proton number Z, work out the binding energy BE. This
module is presentation only — every number comes from `semf`, which holds the
physics (CODE-13).

Run:  .venv\\Scripts\\streamlit run app.py
"""

from __future__ import annotations

import pandas as pd
import streamlit as st

import charts
import semf
from elements import nuclide_label

MAX_MASS_NUMBER = 300
CURVE_MAX_MASS_NUMBER = 260

st.set_page_config(
    page_title="Binding Energy — Bethe-Weizsäcker SEMF",
    page_icon="⚛️",
    layout="wide",
)


def active_tokens() -> charts.Tokens:
    """Chart tokens for the viewer's current theme."""
    theme = getattr(st.context, "theme", None)
    return charts.DARK if getattr(theme, "type", "light") == "dark" else charts.LIGHT


@st.cache_data(show_spinner=False)
def cached_stability_curve(
    coefficients: semf.Coefficients, max_mass_number: int
) -> list[tuple[int, int, float]]:
    return semf.stability_curve(max_mass_number, coefficients)


def choose_coefficients() -> semf.Coefficients:
    """Sidebar control for which published fit (or custom values) to use."""
    st.sidebar.header("Coefficients")
    names = list(semf.COEFFICIENT_SETS)
    choice = st.sidebar.selectbox(
        "Fitted parameter set",
        names + ["Custom…"],
        index=names.index(semf.DEFAULT_COEFFICIENTS.name),
        help="Published least-squares fits differ by a few percent, and they "
        "disagree about the pairing exponent. Each set keeps its own.",
    )

    if choice != "Custom…":
        chosen = semf.COEFFICIENT_SETS[choice]
        st.sidebar.caption(chosen.source)
        st.sidebar.dataframe(
            pd.DataFrame(
                {
                    "MeV": [
                        chosen.volume,
                        chosen.surface,
                        chosen.coulomb,
                        chosen.asymmetry,
                        chosen.pairing,
                    ]
                },
                index=["aᵥ volume", "aₛ surface", "a_c Coulomb", "a_a asymmetry", "a_p pairing"],
            ),
            width="stretch",
        )
        st.sidebar.caption(f"Pairing term δ = ±a_p / A^{chosen.pairing_exponent:g}")
        return chosen

    seed = semf.DEFAULT_COEFFICIENTS
    st.sidebar.caption("Values in MeV. Start from Rohlf (1994) and adjust.")
    return semf.Coefficients(
        name="Custom",
        volume=st.sidebar.number_input("aᵥ — volume", 0.0, 30.0, seed.volume, 0.01),
        surface=st.sidebar.number_input("aₛ — surface", 0.0, 40.0, seed.surface, 0.01),
        coulomb=st.sidebar.number_input("a_c — Coulomb", 0.0, 5.0, seed.coulomb, 0.001, format="%.3f"),
        asymmetry=st.sidebar.number_input("a_a — asymmetry", 0.0, 60.0, seed.asymmetry, 0.01),
        pairing=st.sidebar.number_input("a_p — pairing", 0.0, 60.0, seed.pairing, 0.01),
        pairing_exponent=st.sidebar.select_slider(
            "Pairing exponent p in δ = ±a_p/Aᵖ", options=[0.5, 0.75], value=seed.pairing_exponent
        ),
        source="User-supplied coefficients.",
    )


def _slider_to_input() -> None:
    st.session_state.mass_input = st.session_state.mass_slider


def _input_to_slider() -> None:
    st.session_state.mass_slider = st.session_state.mass_input


def choose_nuclide() -> tuple[int, int | None]:
    """The A / Z input row. Z is required — it comes back None until entered."""
    st.session_state.setdefault("mass_input", 56)
    st.session_state.setdefault("mass_slider", 56)

    left, right = st.columns([1, 1], gap="large")

    with left:
        # Two widgets over one value: each writes the other's state on change, so
        # typing and dragging stay in step.
        mass_number = int(
            st.number_input(
                "Mass number A (total nucleons)",
                min_value=1,
                max_value=MAX_MASS_NUMBER,
                step=1,
                key="mass_input",
                on_change=_input_to_slider,
            )
        )
        st.slider(
            "A",
            1,
            MAX_MASS_NUMBER,
            key="mass_slider",
            on_change=_slider_to_input,
            label_visibility="collapsed",
        )

    with right:
        # No default: BE depends on Z as well as A, so the student supplies it.
        # Deliberately not capped at A — Z > A is caught by semf.validate and
        # explained, rather than being made unreachable. Capping here would also
        # invalidate a stored Z whenever A was lowered.
        atomic_number = st.number_input(
            "Proton number Z (required)",
            min_value=0,
            max_value=MAX_MASS_NUMBER,
            step=1,
            value=None,
            placeholder="Enter the number of protons",
            key="proton_input",
            help="BE depends on Z as well as A. A nucleus with A nucleons and "
            "Z protons has N = A − Z neutrons.",
        )

    return mass_number, None if atomic_number is None else int(atomic_number)


def show_headline(energy: semf.BindingEnergy) -> None:
    columns = st.columns(3)
    columns[0].metric(
        "Total binding energy BE", f"{energy.total:,.2f} MeV", border=True
    )
    columns[1].metric(
        "Per nucleon BE/A", f"{energy.per_nucleon:,.3f} MeV", border=True
    )
    columns[2].metric(
        "Nuclide",
        nuclide_label(energy.mass_number, energy.atomic_number),
        help=f"Z = {energy.atomic_number} protons, N = {energy.neutron_number} neutrons",
        border=True,
    )


def show_caveats(energy: semf.BindingEnergy) -> None:
    """Surface the places the model is known to be wrong, rather than hiding them."""
    if energy.mass_number < semf.LIGHT_NUCLEUS_LIMIT:
        st.warning(
            f"**A = {energy.mass_number} is below the liquid-drop model's useful range.** "
            "The SEMF treats the nucleus as a uniform charged drop, so it has no "
            "shell closures or cluster structure — for light nuclei it can be off by "
            "20% or more (it underbinds ⁴He badly). The number below is what the "
            "formula says, not what the nucleus does.",
            icon="⚠️",
        )
    if energy.total <= 0:
        st.error(
            f"**This nuclide is unbound in the model:** BE = {energy.total:,.1f} MeV ≤ 0. "
            "The Coulomb and asymmetry penalties exceed the volume term, so the "
            "formula predicts no bound nucleus at this A and Z.",
            icon="🚫",
        )


def main() -> None:
    tokens = active_tokens()

    st.title("Nuclear binding energy")
    st.caption(
        "Bethe–Weizsäcker semi-empirical mass formula — a liquid-drop model of the "
        "nucleus, fitted to measured masses."
    )
    st.latex(
        r"\mathrm{BE}(A,Z) = a_v A \;-\; a_s A^{2/3} \;-\; a_c \frac{Z(Z-1)}{A^{1/3}}"
        r"\;-\; a_a \frac{(A-2Z)^2}{A} \;+\; \delta(A,Z)"
    )

    coefficients = choose_coefficients()
    st.divider()

    mass_number, atomic_number = choose_nuclide()
    if atomic_number is None:
        st.info(
            "**Enter a proton number Z to calculate BE.** The formula needs both A "
            "and Z — the same A with a different Z is a different nuclide with a "
            "different binding energy.",
            icon="⬆️",
        )
        st.stop()

    try:
        energy = semf.binding_energy(mass_number, atomic_number, coefficients)
    except ValueError as error:
        # Fail visible: say what is wrong instead of rendering a plausible number.
        st.error(f"**Cannot evaluate the formula.** {error}", icon="🚫")
        st.stop()

    st.divider()
    show_caveats(energy)
    show_headline(energy)

    left, right = st.columns([2, 3], gap="large")

    with left:
        st.subheader("Where the energy comes from")
        st.caption(
            "Blue adds binding energy, red takes it away. The five terms sum to BE."
        )
        st.altair_chart(
            charts.term_contributions_chart(energy, tokens),
            width="stretch",
            theme=None,
        )

    with right:
        st.subheader("BE/A along the valley of stability")
        st.caption(
            "Each point on the curve uses the most tightly bound Z for that A. "
            f"{nuclide_label(mass_number, atomic_number)} is marked — it sits off "
            "the curve unless the Z you chose is the most stable one."
        )
        st.altair_chart(
            charts.stability_curve_chart(
                cached_stability_curve(coefficients, CURVE_MAX_MASS_NUMBER),
                energy,
                tokens,
            ),
            width="stretch",
            theme=None,
        )

    with st.expander("Term-by-term numbers"):
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Term": name,
                        "Contribution (MeV)": value,
                        "Share of |total| (%)": 100 * abs(value) / sum(
                            abs(v) for _, v in energy.terms
                        ),
                        "What it is": charts.TERM_MEANING[name],
                    }
                    for name, value in energy.terms
                ]
            ),
            hide_index=True,
            width="stretch",
            column_config={
                "Contribution (MeV)": st.column_config.NumberColumn(format="%+.3f"),
                "Share of |total| (%)": st.column_config.NumberColumn(format="%.1f"),
            },
        )
        st.markdown(
            f"**Total BE = {energy.total:,.3f} MeV**  ·  "
            f"BE/A = {energy.per_nucleon:,.3f} MeV/nucleon  ·  "
            f"Z/A = {energy.atomic_number / energy.mass_number:.3f}  ·  "
            f"pairing: {'even-even' if energy.pairing > 0 else 'odd-odd' if energy.pairing < 0 else 'odd A'}"
        )

    with st.expander("Stability-curve data"):
        curve = cached_stability_curve(coefficients, CURVE_MAX_MASS_NUMBER)
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "A": a,
                        "Most stable Z": z,
                        "Nuclide": nuclide_label(a, z),
                        "BE/A (MeV)": per_nucleon,
                    }
                    for a, z, per_nucleon in curve
                ]
            ),
            hide_index=True,
            width="stretch",
            height=300,
            column_config={
                "BE/A (MeV)": st.column_config.NumberColumn(format="%.3f")
            },
        )
        peak = max(curve, key=lambda row: row[2])
        st.caption(
            f"Model maximum: {nuclide_label(peak[0], peak[1])} at "
            f"{peak[2]:.3f} MeV/nucleon. The measured maximum is ⁶²Ni at "
            "8.795 MeV/nucleon — the SEMF gets the region right without the "
            "shell effects that pick the exact winner."
        )


if __name__ == "__main__":
    main()

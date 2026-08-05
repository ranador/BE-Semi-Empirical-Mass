# Binding energy (BE) — Bethe–Weizsäcker SEMF

A Streamlit app: enter a mass number **A** and a proton number **Z**, get the nuclear
binding energy **BE** from the Bethe–Weizsäcker semi-empirical mass formula.

```
BE(A,Z) = a_v·A − a_s·A^(2/3) − a_c·Z(Z−1)/A^(1/3) − a_a·(A−2Z)²/A + δ(A,Z)
```

## Run

```powershell
.\.venv\Scripts\streamlit run app.py
```

Then open http://localhost:8501. To install into the venv from scratch:

```powershell
.\.venv\Scripts\python -m pip install -r requirements.txt
```

## Tests

```powershell
.\.venv\Scripts\python -m pytest -q
```

75 tests: the physics (`test_semf.py`) and the app end-to-end via Streamlit's
`AppTest` harness (`test_app.py`).

## What it does

- **Both A and Z are required inputs.** BE depends on both — the same A with a different Z is a
  different nuclide with a different binding energy — so nothing is calculated until you enter
  Z. It is not pre-filled.
- **Term breakdown.** How much each of the five terms adds to or subtracts from BE.
- **BE/A curve** along the valley of stability, with your nuclide marked. The peak lands near
  A ≈ 58, close to the measured ⁶²Ni maximum. Your nuclide sits off the curve unless the Z you
  chose happens to be the most tightly bound one for that A.
- **Coefficients** are switchable between three published fits (Rohlf 1994, Wapstra 1971,
  Krane 1988) or set by hand. Each set keeps its own pairing exponent, since the fits disagree
  about whether δ scales as A^(−1/2) or A^(−3/4).

## Accuracy, honestly

Against measured binding energies the formula lands within about 1% for A ≥ 40 (⁵⁶Fe: 495.4
MeV predicted vs 492.3 measured). It is a liquid-drop model with no shell structure, so it
misses magic numbers and is badly wrong for light nuclei — it underbinds ⁴He by ~19% and
predicts an unbound deuteron. The app warns on screen when A is in that range rather than
presenting the number as if it were reliable.

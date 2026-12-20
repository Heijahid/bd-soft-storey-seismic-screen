# 🏢 BD Soft-Storey Seismic Screen

**Live demo:** https://heijahid.github.io/bd-soft-storey-seismic-screen/

Screen a reinforced-concrete building in Bangladesh for the classic
**soft-storey** configuration — open ground floor for parking or shops,
brick-infilled flats above — using storey-stiffness mechanics, the
BNBC 2020 irregularity definition, a shear-building drift simulation,
Monte Carlo uncertainty, and portfolio ranking for screening many
buildings at once.

## The problem

Across Dhaka and other Bangladeshi cities, mid-rise RC frame buildings
commonly have an open or lightly walled ground storey (parking, shops)
with fully brick-infilled residential floors above. The infill makes the
upper storeys much stiffer than the ground storey, so earthquake drift
concentrates in the ground-storey columns — the configuration behind
many soft-storey collapses worldwide. Owners, students and field teams
usually have no quick, transparent way to ask: *how soft is this ground
storey, how sure are we, and which buildings should be assessed first?*
Full structural modelling (ETABS etc.) answers a different, later
question and needs drawings most existing buildings do not have handy.

This tool is the triage step before that: sidewalk-level inputs
(storey heights, column count/size, infill wall length), code-based
classification, and honest uncertainty.

## Method

**Storey stiffness** (per direction, per storey), columns + infill:

- Columns, fixed–fixed: `k = n · 12 · E_c · (0.7·I) / h³`, `I = b·d³/12`,
  `E_c = 4700·√f′c` MPa (ACI 318 relation; f′c = 25 MPa default,
  overridable). The 0.7 factor is an ACI-style cracked-section reduction.
- Masonry infill as a shear panel: `k = eff · G_m · (L·t) / h`,
  `G_m = E_m / (2(1+ν))`, ν = 0.25. Defaults `E_m = 3 GPa` and
  effectiveness `eff = 0.3` are **explicit assumptions** (openings,
  cracking, frame contact), exposed as inputs and varied in the
  uncertainty analysis — they are not code values.

**Classification** — BNBC 2020 (same thresholds as ASCE 7 Table 12.3-2):
a storey is a *soft storey* if its lateral stiffness is < 70% of the
storey above or < 80% of the average of the three storeys above;
*extreme soft storey* at < 60% / < 70%.

**Columns-only cross-check** — many design models ignore infill, so the
tool also reports the classification with infill removed. If a building
is extreme both ways, the verdict does not depend on the infill debate.

**Drift simulation** — shear-building model under a triangular lateral
load pattern (`F_i ∝ m_i·H_i`), scaled to base shear `Z·W` with the
BNBC 2020 zone coefficient (Zone 1: 0.12, Zone 2/Dhaka: 0.20,
Zone 3: 0.28, Zone 4/Sylhet: 0.36). Outputs per-storey drift ratios,
ground-storey drift concentration vs the typical upper storey, and a
Rayleigh period estimate. `Z·W` is a *screening comparison load*, not a
design base shear (no spectrum, R, importance or site factors).

**Monte Carlo uncertainty** — 4,000 seeded samples: E_concrete lognormal
(CV 15%), E_masonry lognormal (CV 40%), infill effectiveness normal
(sd 0.15, clipped). Reports P(soft or extreme), P(extreme) and the
ground-ratio distribution, so a borderline building reads as borderline.

**Sensitivity (tornado)** — one-at-a-time changes (ground infill, column
depth, ground height, masonry E, effectiveness, upper infill) ranked by
effect on the ground ratio: which measurement or retrofit lever matters.

**Portfolio ranking** — a CSV of buildings is ranked by a transparent
0–100 triage heuristic defined in the code (stiffness deficit 40, drift
concentration 25, zone hazard 20, height exposure 15). It is a sorting
aid for assessment priority, not a code quantity or a risk probability.

The framing follows the rapid-visual-screening idea of FEMA P-154
(triage first, detailed evaluation for flagged buildings), but the
scoring here is mechanics-based and defined entirely in this repo.

## Results on the bundled example

Synthetic 6-storey Dhaka frame (Zone 2), 3.6 m open ground floor,
3.0 m infilled floors above, 12 columns of 300×450 mm
(`examples/dhaka_open_ground_floor_synthetic.json`):

```
storey 1: k = 115,664 kN/m (columns 115,664 + infill 0),       ratio 0.21, extreme soft storey, drift ratio 0.0051
storey 2: k = 559,868 kN/m (columns 199,868 + infill 360,000), ratio 1.00, regular,            drift ratio 0.0012
...
columns-only cross-check: ground ratio 0.58, extreme soft storey
ground drift concentration x5.74, Rayleigh period 0.70 s, priority 74.8/100
Monte Carlo (n=4000, seed=42): P(soft or extreme) = 100.0%, P(extreme) = 100.0%,
  ground ratio median 0.22 (p10 0.12, p90 0.37)
Sensitivity: adding 5 m of ground infill moves the ratio 0.21 -> 0.32;
  +50 mm ground column depth -> 0.28; masonry/infill uncertainty moves it
  the other way by up to -0.06.
```

Two findings worth noting: the verdict is **robust** — even the p90
Monte Carlo ratio (0.37) is far inside extreme-soft territory, and the
building is extreme even with infill ignored, because the taller open
storey alone gives a columns-only ratio of 0.58. And the cheapest
screening-level lever is ground-storey wall length, ahead of column
enlargement — exactly the quantity a field survey should measure first.

The synthetic 8-building portfolio (`examples/portfolio_synthetic.csv`)
ranks an open-ground Sylhet (Zone 4) building first (priority 84.5) and
fully infilled regular buildings last (16–23), showing how zone hazard
and configuration combine in triage.

## Validation

14 unit tests (`tests/test_soft_storey.py`), including:

- Column stiffness against a hand calculation (one 300×450 column,
  h = 3 m → 16,656 kN/m).
- BNBC/ASCE threshold logic, including the average-of-three rule.
- Uniform building → regular, ratio exactly 1, drift decreasing upward.
- Rayleigh period within 5% of the analytic fundamental period of an
  equal-mass, equal-stiffness shear chain,
  `ω₁ = 2√(k/m)·sin(π/(4n+2))`.
- Monte Carlo reproducibility (fixed seed), probability ordering, and
  a regular building staying regular under shared parameter draws.
- Sensitivity signs (stiffer ground helps, stiffer above hurts).

## Usage

Browser: open the live demo, adjust the inputs, read the verdict,
stiffness chart, drift table and Monte Carlo probabilities.

Python (no dependencies, Python 3.10+):

```bash
python3 soft_storey.py examples/dhaka_open_ground_floor_synthetic.json
python3 soft_storey.py examples/portfolio_synthetic.csv
python3 -m pytest tests/
```

Or import it:

```python
from soft_storey import Building, Storey, analyse, monte_carlo
b = Building(zone=2, storeys=[
    Storey(height_m=3.6, columns=12, col_b_m=0.30, col_d_m=0.45,
           infill_length_m=0, mass_t=180),
    *[Storey(height_m=3.0, columns=12, col_b_m=0.30, col_d_m=0.45,
             infill_length_m=24, mass_t=180) for _ in range(5)]])
print(analyse(b)["classification"][0])   # ground-storey verdict
print(monte_carlo(b)["p_extreme"])       # uncertainty-aware probability
```

## Data honesty

- Both bundled examples are **synthetic** and labelled as such; they
  describe no real building. No field dataset is bundled or claimed.
- Published constants used: BNBC 2020 zone coefficients Z
  (0.12/0.20/0.28/0.36) and soft-storey thresholds (70/80%, extreme
  60/70%, as in BNBC 2020 and ASCE 7); ACI 318 `E_c = 4700√f′c`.
- Everything else (masonry E, infill effectiveness, Monte Carlo spreads,
  priority weights) is a stated assumption of this tool, exposed in the
  code and varied in the sensitivity analysis.

## Limitations

- One direction at a time; no torsion, plan irregularity, setbacks,
  short columns, pounding, soil–structure interaction or liquefaction.
- Infill is a shear panel, not an equivalent-strut model with openings
  modelled panel by panel; columns are fixed–fixed with no beam
  flexibility, joint deformation or foundation rotation.
- Linear stiffness only — no strength, ductility, detailing or
  capacity check. A stiff-but-brittle building can screen "regular"
  and still perform badly; a soft verdict flags priority, not collapse.
- Drift uses the screening load `Z·W`, so drift ratios compare
  configurations; they are not code drift checks.

## Disclaimer

Educational screening tool. **It does not certify any building as safe
or unsafe.** A soft/extreme verdict means "prioritise a detailed
assessment by a licensed structural engineer"; a regular verdict is
not a safety guarantee.

## References

- BNBC 2020, Bangladesh National Building Code, Part 6 (seismic zones,
  zone coefficients, vertical irregularity definitions).
- ASCE/SEI 7, Table 12.3-2 (soft / extreme soft story definitions).
- FEMA P-154, *Rapid Visual Screening of Buildings for Potential
  Seismic Hazards* (triage concept).
- ACI 318 (concrete modulus relation, cracked-section stiffness factors).

## License

MIT — see `LICENSE`.

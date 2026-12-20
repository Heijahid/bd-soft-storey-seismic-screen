"""Soft-storey seismic screening for RC buildings in Bangladesh.

Screening model (transparent, hand-checkable, no dependencies):

* Storey lateral stiffness = columns + masonry infill, per storey.
    - Column (fixed-fixed):  k = n * 12 * E_c * I_eff / h^3,
      I = b*d^3/12, I_eff = cracked_factor * I.
      E_c from the ACI 318 relation E_c = 4700*sqrt(f'c) MPa unless given.
    - Infill as a shear panel: k = effectiveness * G_m * (L*t) / h,
      G_m = E_m / (2*(1+nu)), nu = 0.25 assumed.
      `effectiveness` (0-1) lumps openings, cracking and frame contact;
      it is an explicit user assumption, not a code value.
* Irregularity classification follows the BNBC 2020 / ASCE 7 definition:
  soft storey if k_i < 70% of the storey above or < 80% of the average
  of the three storeys above; extreme soft storey at 60% / 70%.
* Drift profile from a shear-building model under a triangular lateral
  load pattern (F_i proportional to m_i * H_i), scaled to a base shear
  of Z * W where Z is the BNBC 2020 seismic zone coefficient
  (Zone 1: 0.12, Zone 2: 0.20, Zone 3: 0.28, Zone 4: 0.36).
  This is a *comparison* load for screening, NOT a design base shear
  (no response spectrum, R, importance or site factors are applied).
* Monte Carlo propagation of the main input uncertainties, and a
  one-at-a-time sensitivity (tornado) analysis of the stiffness ratio.

Educational screening tool only. It does not replace structural
analysis or assessment by a licensed engineer.
"""

from __future__ import annotations

import csv
import json
import math
import random
import statistics
import sys
from dataclasses import dataclass, field

BNBC_ZONE_Z = {1: 0.12, 2: 0.20, 3: 0.28, 4: 0.36}
G = 9.81


@dataclass
class Storey:
    height_m: float
    columns: int
    col_b_m: float          # width (perpendicular to direction considered)
    col_d_m: float          # depth in the direction considered
    infill_length_m: float = 0.0    # total infill wall length in direction
    infill_thickness_m: float = 0.125
    mass_t: float = 100.0


@dataclass
class Building:
    name: str = "building"
    zone: int = 2
    storeys: list = field(default_factory=list)   # bottom -> top
    fc_mpa: float = 25.0
    e_concrete_gpa: float | None = None           # override ACI relation
    e_masonry_gpa: float = 3.0                    # assumption, user-set
    infill_effectiveness: float = 0.3             # assumption, user-set
    cracked_factor: float = 0.7                   # ACI-style effective I

    def validate(self):
        if self.zone not in BNBC_ZONE_Z:
            raise ValueError(f"zone must be 1-4, got {self.zone}")
        if len(self.storeys) < 2:
            raise ValueError("need at least 2 storeys to screen irregularity")
        for i, s in enumerate(self.storeys):
            if s.height_m <= 0 or s.columns < 1 or s.col_b_m <= 0 or s.col_d_m <= 0:
                raise ValueError(f"storey {i + 1}: height/columns/column size must be positive")
            if s.infill_length_m < 0 or s.infill_thickness_m <= 0 or s.mass_t <= 0:
                raise ValueError(f"storey {i + 1}: infill/mass values invalid")
        if not 0.0 <= self.infill_effectiveness <= 1.0:
            raise ValueError("infill_effectiveness must be in [0, 1]")
        if not 0.0 < self.cracked_factor <= 1.0:
            raise ValueError("cracked_factor must be in (0, 1]")

    @property
    def e_concrete_pa(self) -> float:
        if self.e_concrete_gpa:
            return self.e_concrete_gpa * 1e9
        return 4700.0 * math.sqrt(self.fc_mpa) * 1e6  # ACI 318, MPa -> Pa


def storey_stiffness_kn_m(b: Building, s: Storey,
                          e_concrete_pa=None, e_masonry_pa=None,
                          effectiveness=None) -> dict:
    """Lateral stiffness of one storey, split into column and infill parts."""
    ec = e_concrete_pa if e_concrete_pa is not None else b.e_concrete_pa
    em = e_masonry_pa if e_masonry_pa is not None else b.e_masonry_gpa * 1e9
    eff = b.infill_effectiveness if effectiveness is None else effectiveness
    inertia = s.col_b_m * s.col_d_m ** 3 / 12.0
    k_col = s.columns * 12.0 * ec * b.cracked_factor * inertia / s.height_m ** 3
    g_masonry = em / (2.0 * (1.0 + 0.25))
    k_inf = eff * g_masonry * (s.infill_length_m * s.infill_thickness_m) / s.height_m
    return {"columns": k_col / 1000.0, "infill": k_inf / 1000.0,
            "total": (k_col + k_inf) / 1000.0}   # kN/m


def classify(k: list) -> list:
    """BNBC 2020 / ASCE 7 soft-storey classification for each storey.

    Returns one dict per storey (bottom -> top). The top storey has no
    storey above and is reported as 'n/a (top)'.
    """
    out = []
    for i, ki in enumerate(k):
        above = k[i + 1:i + 4]
        if not above:
            out.append({"storey": i + 1, "k_kn_m": ki, "ratio_above": None,
                        "ratio_avg3": None, "class": "n/a (top)"})
            continue
        r_above = ki / above[0]
        r_avg = ki / (sum(above) / len(above))
        if r_above < 0.60 or r_avg < 0.70:
            cls = "extreme soft storey"
        elif r_above < 0.70 or r_avg < 0.80:
            cls = "soft storey"
        else:
            cls = "regular"
        out.append({"storey": i + 1, "k_kn_m": ki, "ratio_above": r_above,
                    "ratio_avg3": r_avg, "class": cls})
    return out


def drift_profile(b: Building, k_kn_m: list) -> dict:
    """Shear-building drift under triangular load, base shear = Z * W."""
    z = BNBC_ZONE_Z[b.zone]
    heights, cum = [], 0.0
    for s in b.storeys:
        cum += s.height_m
        heights.append(cum)
    weight_kn = sum(s.mass_t for s in b.storeys) * G
    base_shear = z * weight_kn
    mh = [s.mass_t * h for s, h in zip(b.storeys, heights)]
    forces = [base_shear * x / sum(mh) for x in mh]       # kN, bottom->top
    shears, running = [], 0.0
    for f in reversed(forces):
        running += f
        shears.append(running)
    shears.reverse()
    drifts = [v / k for v, k in zip(shears, k_kn_m)]      # m
    drift_ratios = [d / s.height_m for d, s in zip(drifts, b.storeys)]
    upper = drift_ratios[1:]
    concentration = drift_ratios[0] / statistics.median(upper) if upper else None
    # Rayleigh period from the static displaced shape
    disp, running = [], 0.0
    for d in drifts:
        running += d
        disp.append(running)
    num = sum(s.mass_t * 1000.0 * u * u for s, u in zip(b.storeys, disp))
    den = sum(f * 1000.0 * u for f, u in zip(forces, disp))
    period = 2.0 * math.pi * math.sqrt(num / den) if den > 0 else None
    return {"zone_z": z, "weight_kn": weight_kn, "base_shear_kn": base_shear,
            "forces_kn": forces, "shears_kn": shears, "drifts_m": drifts,
            "drift_ratios": drift_ratios,
            "ground_drift_concentration": concentration,
            "rayleigh_period_s": period}


def priority_score(b: Building, cls: list, drift: dict) -> dict:
    """Transparent 0-100 triage heuristic defined by this tool (not a code
    value): stiffness deficit 40, drift concentration 25, zone hazard 20,
    height exposure 15. Higher = screen/assess sooner."""
    ground = cls[0]
    r = min(ground["ratio_above"], ground["ratio_avg3"])
    deficit = max(0.0, min(1.0, (0.80 - r) / 0.80)) * 40.0
    conc = drift["ground_drift_concentration"] or 1.0
    drift_part = max(0.0, min(1.0, (conc - 1.0) / 3.0)) * 25.0
    zone_part = (BNBC_ZONE_Z[b.zone] / 0.36) * 20.0
    height_part = min(1.0, len(b.storeys) / 10.0) * 15.0
    total = deficit + drift_part + zone_part + height_part
    return {"total": round(total, 1),
            "components": {"stiffness_deficit": round(deficit, 1),
                           "drift_concentration": round(drift_part, 1),
                           "zone_hazard": round(zone_part, 1),
                           "height_exposure": round(height_part, 1)}}


def analyse(b: Building) -> dict:
    b.validate()
    parts = [storey_stiffness_kn_m(b, s) for s in b.storeys]
    k = [p["total"] for p in parts]
    cls = classify(k)
    # Cross-check: many design models ignore infill. Report the
    # columns-only classification alongside the physical (with-infill) one
    # so the reader can see how much of the verdict is infill-driven.
    cls_columns_only = classify([p["columns"] for p in parts])
    drift = drift_profile(b, k)
    return {"name": b.name, "zone": b.zone, "zone_z": BNBC_ZONE_Z[b.zone],
            "stiffness_parts_kn_m": parts, "classification": cls,
            "classification_columns_only": cls_columns_only,
            "drift": drift, "priority": priority_score(b, cls, drift)}


def monte_carlo(b: Building, n: int = 4000, seed: int = 42) -> dict:
    """Propagate input uncertainty to the ground-storey classification.

    E_concrete lognormal CV 15%, E_masonry lognormal CV 40%,
    infill effectiveness normal(sd 0.15) clipped to [0.05, 1].
    These spreads are stated assumptions for screening, not measured data.
    """
    b.validate()
    rng = random.Random(seed)
    ratios, concentrations = [], []
    soft = extreme = 0
    for _ in range(n):
        ec = b.e_concrete_pa * math.exp(rng.gauss(0.0, 0.15))
        em = b.e_masonry_gpa * 1e9 * math.exp(rng.gauss(0.0, 0.40))
        eff = min(1.0, max(0.05, rng.gauss(b.infill_effectiveness, 0.15)))
        k = [storey_stiffness_kn_m(b, s, ec, em, eff)["total"] for s in b.storeys]
        ground = classify(k)[0]
        ratios.append(min(ground["ratio_above"], ground["ratio_avg3"]))
        if ground["class"] == "extreme soft storey":
            extreme += 1
            soft += 1
        elif ground["class"] == "soft storey":
            soft += 1
        concentrations.append(drift_profile(b, k)["ground_drift_concentration"])
    ratios.sort()
    concentrations.sort()

    def pct(xs, q):
        return xs[min(len(xs) - 1, max(0, int(q * len(xs))))]

    return {"n": n, "seed": seed,
            "p_soft_or_extreme": soft / n, "p_extreme": extreme / n,
            "ground_ratio_median": statistics.median(ratios),
            "ground_ratio_p10": pct(ratios, 0.10),
            "ground_ratio_p90": pct(ratios, 0.90),
            "concentration_median": statistics.median(concentrations),
            "concentration_p90": pct(concentrations, 0.90)}


def sensitivity(b: Building) -> list:
    """One-at-a-time effect on the ground-storey stiffness ratio (tornado)."""
    def ground_ratio(building):
        k = [storey_stiffness_kn_m(building, s)["total"] for s in building.storeys]
        g = classify(k)[0]
        return min(g["ratio_above"], g["ratio_avg3"])

    import copy
    base = ground_ratio(b)
    trials = []

    def trial(label, mutate):
        bb = copy.deepcopy(b)
        mutate(bb)
        trials.append({"factor": label, "ratio": ground_ratio(bb),
                       "delta": ground_ratio(bb) - base})

    trial("upper infill length +25%",
          lambda bb: [setattr(s, "infill_length_m", s.infill_length_m * 1.25)
                      for s in bb.storeys[1:]])
    trial("ground infill length +25% (or +5 m if open)",
          lambda bb: setattr(bb.storeys[0], "infill_length_m",
                             bb.storeys[0].infill_length_m * 1.25
                             if bb.storeys[0].infill_length_m > 0 else 5.0))
    trial("ground column depth +50 mm",
          lambda bb: setattr(bb.storeys[0], "col_d_m", bb.storeys[0].col_d_m + 0.05))
    trial("ground storey height -0.3 m",
          lambda bb: setattr(bb.storeys[0], "height_m", bb.storeys[0].height_m - 0.3))
    trial("masonry E x1.5",
          lambda bb: setattr(bb, "e_masonry_gpa", bb.e_masonry_gpa * 1.5))
    trial("infill effectiveness +0.2",
          lambda bb: setattr(bb, "infill_effectiveness",
                             min(1.0, bb.infill_effectiveness + 0.2)))
    trials.sort(key=lambda t: abs(t["delta"]), reverse=True)
    return {"base_ratio": base, "trials": trials}


def building_from_dict(d: dict) -> Building:
    storeys = [Storey(**s) for s in d.pop("storeys")]
    return Building(storeys=storeys, **d)


def portfolio_from_csv(path: str) -> list:
    """Rank many buildings from a simplified CSV (typical upper storeys
    repeated). Columns: name,zone,storeys,ground_height_m,typical_height_m,
    columns,col_b_m,col_d_m,ground_infill_m,upper_infill_m,
    infill_thickness_m,mass_per_storey_t"""
    results = []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            n = int(row["storeys"])
            common = dict(columns=int(row["columns"]),
                          col_b_m=float(row["col_b_m"]),
                          col_d_m=float(row["col_d_m"]),
                          infill_thickness_m=float(row["infill_thickness_m"]),
                          mass_t=float(row["mass_per_storey_t"]))
            storeys = [Storey(height_m=float(row["ground_height_m"]),
                              infill_length_m=float(row["ground_infill_m"]), **common)]
            storeys += [Storey(height_m=float(row["typical_height_m"]),
                               infill_length_m=float(row["upper_infill_m"]), **common)
                        for _ in range(n - 1)]
            b = Building(name=row["name"], zone=int(row["zone"]), storeys=storeys)
            r = analyse(b)
            results.append({"name": b.name, "zone": b.zone,
                            "ground_class": r["classification"][0]["class"],
                            "ground_ratio": round(min(
                                r["classification"][0]["ratio_above"],
                                r["classification"][0]["ratio_avg3"]), 3),
                            "drift_concentration": round(
                                r["drift"]["ground_drift_concentration"], 2),
                            "priority": r["priority"]["total"]})
    results.sort(key=lambda x: x["priority"], reverse=True)
    return results


def main(argv):
    if len(argv) != 2:
        print("usage: python3 soft_storey.py <building.json | portfolio.csv>")
        return 2
    path = argv[1]
    if path.endswith(".csv"):
        for rank, r in enumerate(portfolio_from_csv(path), 1):
            print(f"{rank}. {r['name']} (Zone {r['zone']}): {r['ground_class']}, "
                  f"ground ratio {r['ground_ratio']}, drift concentration "
                  f"x{r['drift_concentration']}, priority {r['priority']}/100")
        return 0
    with open(path, encoding="utf-8") as fh:
        b = building_from_dict(json.load(fh))
    r = analyse(b)
    print(f"{r['name']} — BNBC Zone {r['zone']} (Z = {r['zone_z']})")
    for c, p, dr in zip(r["classification"], r["stiffness_parts_kn_m"],
                        r["drift"]["drift_ratios"]):
        ratio = ("-" if c["ratio_above"] is None
                 else f"{c['ratio_above']:.2f} / avg3 {c['ratio_avg3']:.2f}")
        print(f"  storey {c['storey']}: k = {c['k_kn_m']:,.0f} kN/m "
              f"(columns {p['columns']:,.0f} + infill {p['infill']:,.0f}), "
              f"ratio {ratio}, {c['class']}, drift ratio {dr:.4f}")
    co = r["classification_columns_only"][0]
    print(f"  columns-only cross-check (infill ignored, as in many design "
          f"models): ground ratio {co['ratio_above']:.2f}, {co['class']}")
    print(f"  ground drift concentration x{r['drift']['ground_drift_concentration']:.2f}, "
          f"Rayleigh period {r['drift']['rayleigh_period_s']:.2f} s, "
          f"priority {r['priority']['total']}/100 {r['priority']['components']}")
    mc = monte_carlo(b)
    print(f"  Monte Carlo (n={mc['n']}, seed={mc['seed']}): "
          f"P(soft or extreme) = {mc['p_soft_or_extreme']:.1%}, "
          f"P(extreme) = {mc['p_extreme']:.1%}, ground ratio median "
          f"{mc['ground_ratio_median']:.2f} (p10 {mc['ground_ratio_p10']:.2f}, "
          f"p90 {mc['ground_ratio_p90']:.2f})")
    sens = sensitivity(b)
    print(f"  Sensitivity of ground ratio (base {sens['base_ratio']:.2f}):")
    for t in sens["trials"]:
        print(f"    {t['factor']}: ratio {t['ratio']:.2f} ({t['delta']:+.2f})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

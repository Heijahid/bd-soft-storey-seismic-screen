import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from soft_storey import (BNBC_ZONE_Z, Building, Storey, analyse, classify,
                         monte_carlo, portfolio_from_csv, sensitivity,
                         storey_stiffness_kn_m)

ROOT = os.path.join(os.path.dirname(__file__), "..")


def uniform(n=6, infill=24.0, height=3.0):
    return Building(zone=2, storeys=[
        Storey(height_m=height, columns=12, col_b_m=0.30, col_d_m=0.45,
               infill_length_m=infill, mass_t=180.0) for _ in range(n)])


def open_ground():
    b = uniform()
    b.storeys[0].height_m = 3.6
    b.storeys[0].infill_length_m = 0.0
    return b


def test_bnbc_zone_coefficients():
    assert BNBC_ZONE_Z == {1: 0.12, 2: 0.20, 3: 0.28, 4: 0.36}


def test_column_stiffness_hand_calculation():
    # One 300x450 column, h=3 m, f'c=25 MPa, cracked factor 0.7, no infill.
    # E = 4700*sqrt(25) = 23,500 MPa; I = 0.3*0.45^3/12 = 0.002278 m^4
    # k = 12*E*0.7*I/h^3 = 16,656 kN/m (hand value)
    b = Building(storeys=[Storey(3.0, 1, 0.30, 0.45, 0.0),
                          Storey(3.0, 1, 0.30, 0.45, 0.0)])
    k = storey_stiffness_kn_m(b, b.storeys[0])
    assert abs(k["columns"] - 16656) < 5
    assert k["infill"] == 0.0


def test_uniform_building_is_regular():
    r = analyse(uniform())
    assert all(c["class"] in ("regular", "n/a (top)")
               for c in r["classification"])
    assert abs(r["classification"][0]["ratio_above"] - 1.0) < 1e-9


def test_open_ground_floor_is_extreme_soft_storey():
    r = analyse(open_ground())
    g = r["classification"][0]
    assert g["class"] == "extreme soft storey"
    assert g["ratio_above"] < 0.60
    # even ignoring infill entirely, the taller open storey is extreme
    assert r["classification_columns_only"][0]["class"] == "extreme soft storey"
    assert r["drift"]["ground_drift_concentration"] > 3.0


def test_classification_thresholds():
    # ratio 0.65 vs above -> soft; 0.55 -> extreme; 0.75 vs above but
    # 0.75 vs avg3 (<0.80) -> soft by the average-of-three rule
    assert classify([65, 100, 80, 80])[0]["class"] == "soft storey"
    assert classify([55, 100, 100, 100])[0]["class"] == "extreme soft storey"
    assert classify([75, 100, 100, 100])[0]["class"] == "soft storey"
    assert classify([85, 100, 100, 100])[0]["class"] == "regular"
    assert classify([100, 100])[-1]["class"] == "n/a (top)"


def test_drift_decreases_upward_for_uniform_building():
    r = analyse(uniform())
    dr = r["drift"]["drift_ratios"]
    assert all(a >= b for a, b in zip(dr, dr[1:]))


def test_rayleigh_period_near_analytic_uniform_chain():
    # Equal m, k shear chain: omega1 = 2*sqrt(k/m)*sin(pi/(4n+2))
    n = 6
    b = uniform(n=n, infill=0.0)
    r = analyse(b)
    k = r["stiffness_parts_kn_m"][0]["total"] * 1000.0   # N/m
    m = 180_000.0
    t_exact = 2 * math.pi / (2 * math.sqrt(k / m) * math.sin(math.pi / (4 * n + 2)))
    assert abs(r["drift"]["rayleigh_period_s"] / t_exact - 1.0) < 0.05


def test_higher_zone_means_larger_drift_same_building():
    low, high = uniform(), uniform()
    low.zone, high.zone = 1, 4
    assert (analyse(high)["drift"]["drift_ratios"][0]
            > analyse(low)["drift"]["drift_ratios"][0])


def test_monte_carlo_reproducible_and_ordered():
    mc1 = monte_carlo(open_ground(), n=500, seed=7)
    mc2 = monte_carlo(open_ground(), n=500, seed=7)
    assert mc1 == mc2
    assert 0.0 <= mc1["p_extreme"] <= mc1["p_soft_or_extreme"] <= 1.0
    assert mc1["p_extreme"] > 0.9          # open ground verdict is robust
    assert mc1["ground_ratio_p10"] <= mc1["ground_ratio_median"] \
        <= mc1["ground_ratio_p90"]


def test_monte_carlo_regular_building_stays_regular():
    mc = monte_carlo(uniform(), n=500, seed=7)
    assert mc["p_soft_or_extreme"] == 0.0   # identical storeys, shared draws


def test_sensitivity_signs():
    s = sensitivity(open_ground())
    by = {t["factor"]: t["delta"] for t in s["trials"]}
    assert by["ground column depth +50 mm"] > 0      # stiffer ground helps
    assert by["upper infill length +25%"] < 0         # stiffer above hurts
    assert by["masonry E x1.5"] < 0
    deltas = [abs(t["delta"]) for t in s["trials"]]
    assert deltas == sorted(deltas, reverse=True)     # tornado order


def test_priority_ranks_open_ground_above_regular():
    assert analyse(open_ground())["priority"]["total"] \
        > analyse(uniform())["priority"]["total"]


def test_portfolio_example_ranking():
    rows = portfolio_from_csv(os.path.join(ROOT, "examples",
                                           "portfolio_synthetic.csv"))
    assert len(rows) == 8
    assert rows[0]["priority"] >= rows[-1]["priority"]
    assert rows[-1]["ground_class"] == "regular"
    assert any(r["ground_class"] == "extreme soft storey" for r in rows)


def test_validation_rejects_bad_input():
    for bad in (Building(zone=5, storeys=uniform().storeys),
                Building(storeys=[Storey(3.0, 4, 0.3, 0.4)]),
                Building(storeys=[Storey(-3.0, 4, 0.3, 0.4),
                                  Storey(3.0, 4, 0.3, 0.4)])):
        try:
            analyse(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("expected ValueError")

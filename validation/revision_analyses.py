"""Revision (Dec 2026), analyses requested by the reviewers that need no new simulations.
 1. Henry coefficient of each gas from three routes: Widom insertion, virial extrapolation of the isotherm
    (adsorpqc.calculate_henry_constant) and the zero-pressure slope of the fitted isotherm model (Reviewer 1, minor 13).
 2. IAST against the multi-component Langmuir model, which is the exact solution for pure Langmuir isotherms of equal
    saturation capacity (Reviewer 2): check of iast_binary and of the full fit-then-IAST route.
Usage: python revision_analyses.py   (from validation/)"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from adsorpqc.core.energetics import calculate_henry_constant          # noqa: E402
from adsorpqc.core.iast import calculate_iast_selectivity, iast_binary  # noqa: E402
from adsorpqc.core.isotherms import fit_all_isotherm_models            # noqa: E402

R = os.path.join(HERE, "results")


def henry_routes():
    iso = pd.read_csv(os.path.join(R, "pure_isotherms.csv"))
    ws = pd.read_csv(os.path.join(R, "henry_summary.csv")).set_index("gas")
    rows = []
    for gas, g in iso.groupby("component"):
        g = g.sort_values("p_pa")
        p, q = g.p_pa.to_numpy(), g.q_mol_kg.to_numpy()
        vir = calculate_henry_constant(p, q)
        fits = fit_all_isotherm_models(p, q)
        best = fits["best_model"]
        h = 1e-9 * p.max()
        kfit = float(best.fitted_function(h) / h)
        w, we = ws.loc[gas, "widom"], ws.loc[gas, "widom_err"]
        rows.append(dict(gas=gas, widom=w, widom_err=we, virial=vir["henry_constant"], virial_points=vir["n_points_used"],
                         fit_model=best.model_name, fit_zero_slope=kfit,
                         virial_rel_dev_pct=100 * (vir["henry_constant"] / w - 1),
                         fit_rel_dev_pct=100 * (kfit / w - 1),
                         line_origin_v100=ws.loc[gas, "old"], v100_rel_dev_pct=100 * (ws.loc[gas, "old"] / w - 1)))
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(R, "revision_henry_routes.csv"), index=False)
    return d


def iast_vs_mixed_langmuir():
    # pure Langmuir isotherms with the same saturation capacity: IAST == multi-component Langmuir (exact)
    N = 4.0
    rows = []
    for KA, KB in [(5.0, 0.5), (1.0, 0.2), (20.0, 2.0)]:
        fa = lambda p, K=KA: N * K * p / (1 + K * p)
        fb = lambda p, K=KB: N * K * p / (1 + K * p)
        for yA in (0.1, 0.5, 0.9):
            for P in (0.01, 0.1, 1.0, 10.0):
                s = iast_binary(fa, fb, yA, P)
                pa, pb = P * yA, P * (1 - yA)
                qa = N * KA * pa / (1 + KA * pa + KB * pb)
                qb = N * KB * pb / (1 + KA * pa + KB * pb)
                rows.append(dict(KA=KA, KB=KB, yA=yA, P_bar=P, qA_iast=s["q1_mix"], qA_mixed_langmuir=qa,
                                 qB_iast=s["q2_mix"], qB_mixed_langmuir=qb,
                                 rel_diff=max(abs(s["q1_mix"] / qa - 1), abs(s["q2_mix"] / qb - 1))))
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(R, "revision_iast_vs_mixed_langmuir.csv"), index=False)
    # full route: noisy pure-component data (7 points, 1 % noise) -> fits -> IAST -> compare with the exact mixed-Langmuir selectivity
    rng = np.random.default_rng(2026)
    P = np.logspace(-2, 1, 7)
    KA, KB = 5.0, 0.5
    sel_true = KA / KB
    dev = []
    for _ in range(100):
        qa = N * KA * P / (1 + KA * P) * (1 + 0.01 * rng.standard_normal(7))
        qb = N * KB * P / (1 + KB * P) * (1 + 0.01 * rng.standard_normal(7))
        r = calculate_iast_selectivity(P, qa, P, qb, 0.5, 0.5, 1.0, n_bootstrap=20, model="Langmuir")
        dev.append(r["selectivity_a_b"] / sel_true - 1)
    return d, np.array(dev)


if __name__ == "__main__":
    pd.set_option("display.width", 220)
    print(henry_routes().round(6).to_string(index=False))
    d, dev = iast_vs_mixed_langmuir()
    print("max rel diff IAST vs mixed Langmuir (exact isotherms):", d.rel_diff.max())
    print("full fit route, selectivity deviation from exact: mean %.4f, sd %.4f, max abs %.4f" % (dev.mean(), dev.std(), np.abs(dev).max()))

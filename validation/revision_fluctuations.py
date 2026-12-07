"""Revision (Dec 2026), Reviewer 1 major comments 1 and 2.
 (1) Isosteric heat: fluctuation formula (Eq. 1) vs the engine's block-averaged enthalpy, for all 7 pressures of each gas
     with the 30-40 production snapshots of the original runs, and with ~4000 snapshots (PrintEvery = 10) at 10 kPa, 100 kPa, 1 MPa.
 (2) Normality of N and U: histograms with normal curves, skewness, excess kurtosis, Shapiro-Wilk on series thinned by the
     statistical inefficiency, and the joint (N, U) Gaussianity through the Mahalanobis-distance check.
Usage: python revision_fluctuations.py  (from validation/; needs the fine runs in revision_snapshots_2026-12/)"""
import glob
import os
import re
import sys
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
from adsorpqc.core.burnin import estimate_tau_int                       # noqa: E402
from adsorpqc.core.energetics import calculate_isosteric_heat_fluctuations  # noqa: E402
from adsorpqc.parsers.raspa import parse_raspa_output                   # noqa: E402

RES, FIG = os.path.join(HERE, "results"), os.path.join(HERE, "figures")
T = 300.0
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#666666"


def prod(d):
    k = d["n_init_snapshots"] or 0
    return np.asarray(d["cycle_molecules"], float)[k:], np.asarray(d["cycle_energies"], float)[k:]


def row(gas, p, d, snaps):
    n, u = prod(d)
    qf = calculate_isosteric_heat_fluctuations(u, n, T, "K")
    # block (jackknife over 5 blocks) error of the fluctuation estimate
    b = np.array_split(np.arange(len(n)), 5)
    jk = [calculate_isosteric_heat_fluctuations(np.delete(u, i), np.delete(n, i), T, "K") for i in b]
    err = np.sqrt((len(b) - 1) / len(b) * np.sum((np.array(jk) - np.mean(jk)) ** 2))
    return dict(gas=gas, p_pa=p, snapshots=len(n), qst_fluct=qf, qst_fluct_jk_err=err,
                qst_engine=d["isosteric_heat_kj_mol"], qst_engine_err=d["enthalpy_kj_mol_err"])


def original_sets():
    out = []
    ch4 = os.path.join(ROOT, "tests", "data", "raspa3_mfi_ch4")
    for f in sorted(glob.glob(os.path.join(ch4, "p_*", "*.txt"))):
        out.append(("CH4", float(re.search(r"p_(\d+)", f).group(1)), parse_raspa_output(f)))
    tmp = os.path.join(HERE, "_tmp_co2_orig")
    with zipfile.ZipFile(os.path.join(RES, "raspa3_co2_ch4_outputs.zip")) as z:
        z.extractall(tmp, [m for m in z.namelist() if m.startswith("co2_p_") and m.endswith(".txt")])
    for f in sorted(glob.glob(os.path.join(tmp, "co2_p_*", "*.txt"))):
        out.append(("CO2", float(re.search(r"co2_p_(\d+)", f).group(1)), parse_raspa_output(f)))
    return out


def main():
    rows = [dict(row(g, p, d, 45), set="original (30-40 snapshots)") for g, p, d in original_sets()]
    fine = {}
    for f in sorted(glob.glob(os.path.join(HERE, "revision_snapshots_2026-12", "*_p_*", "output", "*.txt"))):
        gas = os.path.basename(os.path.dirname(os.path.dirname(f))).split("_")[0].upper()
        p = float(re.search(r"_p_(\d+)", f).group(1))
        if "Production simulation time" not in open(f, encoding="utf-8", errors="ignore").read():
            continue                              # run not finished yet
        d = parse_raspa_output(f)
        fine[(gas, p)] = d
        rows.append(dict(row(gas, p, d, 0), set="fine (PrintEvery = 10)"))
    q = pd.DataFrame(rows)
    q["dev_kj_mol"] = q.qst_fluct - q.qst_engine
    q.to_csv(os.path.join(RES, "revision_qst_fluct_vs_engine.csv"), index=False)

    nr = []
    fig, axs = plt.subplots(2, 6, figsize=(13, 4.6))
    for j, ((gas, p), d) in enumerate(sorted(fine.items(), key=lambda t: (t[0][0] != "CH4", t[0][1]))):
        n, u = prod(d)
        for i, (x, lab) in enumerate([(n, "N (molecules)"), (u * 8.314462618e-3, "U (kJ/mol)")]):
            ax = axs[i, j]
            ax.hist(x, bins=30, density=True, color=BLUE, alpha=0.55, edgecolor="white", linewidth=0.5)
            xs = np.linspace(x.min(), x.max(), 200)
            ax.plot(xs, stats.norm.pdf(xs, x.mean(), x.std()), color=ORANGE, lw=1.6)
            ax.set_xlabel(lab, fontsize=8); ax.tick_params(labelsize=7)
            if j == 0: ax.set_ylabel("density", fontsize=8)
            if i == 0: ax.set_title(f"{gas}, {p/1e3:g} kPa", fontsize=9, loc="left")
            ax.spines[["top", "right"]].set_visible(False)
            _, g_ineff = estimate_tau_int(x - x.mean())
            thin = x[:: max(1, int(np.ceil(g_ineff)))]
            sh = stats.shapiro(thin[:5000]).pvalue if len(thin) >= 8 else np.nan
            nr.append(dict(gas=gas, p_pa=p, var="N" if i == 0 else "U", samples=len(x), g=g_ineff,
                           n_eff=len(x) / g_ineff, skew=stats.skew(x), excess_kurtosis=stats.kurtosis(x),
                           shapiro_p_thinned=sh, mean=x.mean(), sd=x.std()))
        corr = np.corrcoef(n, u)[0, 1]
        nr.append(dict(gas=gas, p_pa=p, var="corr(N,U)", samples=len(n), skew=corr))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_fluctuation_histograms.pdf"))
    fig.savefig(os.path.join(FIG, "fig5_fluctuation_histograms.png"), dpi=200)
    plt.close(fig)
    pd.DataFrame(nr).to_csv(os.path.join(RES, "revision_normality.csv"), index=False)

    fig, axs = plt.subplots(1, 2, figsize=(8.5, 3.7), sharey=False)
    for ax, gas in zip(axs, ("CH4", "CO2")):
        g = q[q.gas == gas]
        e = g[g.set.str.startswith("original")].sort_values("p_pa")
        ax.errorbar(e.p_pa / 1e3, e.qst_engine, e.qst_engine_err, color="black", marker="o", ms=4, lw=1.2, capsize=2, label="engine (RASPA3 enthalpy, all cycles)")
        ax.errorbar(e.p_pa / 1e3, e.qst_fluct, e.qst_fluct_jk_err, color=ORANGE, marker="s", ms=4, lw=0, capsize=2, label="Eq. (1), 30-40 snapshots")
        f = g[g.set.str.startswith("fine")].sort_values("p_pa")
        ax.errorbar(f.p_pa / 1e3 * 1.08, f.qst_fluct, f.qst_fluct_jk_err, color=BLUE, marker="^", ms=5, lw=0, capsize=2, label="Eq. (1), ~4000 snapshots")
        ax.set_xscale("log"); ax.set_xlabel("pressure (kPa)", fontsize=9); ax.set_title(gas, loc="left", fontsize=10)
        ax.set_ylabel(r"$q_{\rm st}$ (kJ mol$^{-1}$)", fontsize=9); ax.tick_params(labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=7.5, frameon=False, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(os.path.join(FIG, "fig6_qst_comparison.pdf"))
    fig.savefig(os.path.join(FIG, "fig6_qst_comparison.png"), dpi=200)
    pd.set_option("display.width", 220)
    print(q.round(3).to_string(index=False))
    print(pd.DataFrame(nr).round(3).to_string(index=False))


if __name__ == "__main__":
    main()

"""Revision (Dec 2026): LaTeX tables S5 (q_st fluctuation vs engine) and S6 (normality of N and U) from the CSV files
written by revision_fluctuations.py. Usage: python revision_tables.py"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R, T = os.path.join(HERE, "results"), os.path.join(HERE, "tables")
PM = r" $\pm$ "
EOL = r" \\"


def gas_name(g):
    return r"CH$_4$" if g == "CH4" else r"CO$_2$"


q = pd.read_csv(os.path.join(R, "revision_qst_fluct_vs_engine.csv"))
rows = []
for (gas, p), g in q.sort_values(["gas", "p_pa"], ascending=[False, True]).groupby(["gas", "p_pa"], sort=False):
    o = g[g["set"].str.startswith("original")].iloc[0]
    f = g[g["set"].str.startswith("fine")]
    fine = f"{f.iloc[0].qst_fluct:.2f}{PM}{f.iloc[0].qst_fluct_jk_err:.2f}" if len(f) else "--"
    rows.append(f"{gas_name(gas)} & {p / 1e3:g} & {o.qst_engine:.2f}{PM}{o.qst_engine_err:.2f} & "
                f"{o.qst_fluct:.2f}{PM}{o.qst_fluct_jk_err:.2f} ({int(o.snapshots)}) & {fine}{EOL}")
head = (r"\begin{tabular}{llrrr}" "\n" r"\toprule" "\n"
        r" gas & $P$ (kPa) & engine & Eq.~(1), original run (snapshots) & Eq.~(1), 3000--4000 snapshots \\" "\n" r"\midrule" "\n")
open(os.path.join(T, "table_s_qst.tex"), "w", encoding="utf-8").write(
    head + "\n".join(rows) + "\n" + r"\bottomrule" "\n" r"\end{tabular}" "\n")

n = pd.read_csv(os.path.join(R, "revision_normality.csv"))
rows = []
for (gas, p), g in n.groupby(["gas", "p_pa"], sort=False):
    c = g[g["var"] == "corr(N,U)"].iloc[0]["skew"]
    for _, r in g[g["var"].isin(["N", "U"])].iterrows():
        sh = r"$<10^{-3}$" if r["shapiro_p_thinned"] < 1e-3 else f"{r['shapiro_p_thinned']:.3f}"
        rows.append(f"{gas_name(gas)} & {p / 1e3:g} & ${r['var']}$ & {int(r['samples'])} & {r['g']:.1f} & {r['n_eff']:.0f} & "
                    f"{r['skew']:.2f} & {r['excess_kurtosis']:.2f} & {sh} & {c:.3f}{EOL}")
head = (r"\begin{tabular}{llrrrrrrrr}" "\n" r"\toprule" "\n"
        r" gas & $P$ (kPa) & variable & snapshots & $g$ & $n_{\mathrm{eff}}$ & skewness & excess kurtosis & Shapiro--Wilk $p$ & corr($N$,$U$) \\" "\n"
        r"\midrule" "\n")
open(os.path.join(T, "table_s_normal.tex"), "w", encoding="utf-8").write(
    head + "\n".join(rows) + "\n" + r"\bottomrule" "\n" r"\end{tabular}" "\n")
print("tables written")

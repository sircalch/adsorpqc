"""Revision (Dec 2026): re-run selected RASPA3 points of the AdsorpQC validation with PrintEvery = 10, so that the
fluctuation analysis (isosteric heat, normality of N and U) uses thousands of snapshots instead of 40-45.
Same force field, framework, cycles and seed as raspa3_co2_ch4_mfi.py. Usage: python revision_snapshots.py OUT_DIR [--workers 6]"""
import argparse
import os
from concurrent.futures import ThreadPoolExecutor

import raspa3_co2_ch4_mfi as base

POINTS = [("CH4", p, 40000) for p in (1e4, 1e5, 1e6)] + [("CO2", p, 30000) for p in (1e4, 1e5, 1e6)]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    base.keep_awake()
    ff = base.force_field()
    dirs = []
    for gas, p, prod in POINTS:
        sim = base.simulation([base.component(gas)], p, 5000, prod)
        sim["PrintEvery"] = 10
        dirs.append(base.setup(a.out, f"{gas.lower()}_p_{int(p)}", sim, ff))
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for name, rc in ex.map(base.run, dirs):
            print(name, "exit", rc, flush=True)

#!/usr/bin/env python3
# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
"""Summarise the run_site_tests.sh experiments (Tests A-D) and plot them.

usage: analyse_site_tests.py <run-dir> [--plot out.png]
"""
import argparse
import os

import numpy as np
import netCDF4

POOLS = ["LLFL", "LWFL", "DFFL", "DWFL"]
CO2_TO_DM = 12.011 / 44.009 / 0.5   # kg CO2 -> kg C -> kg dry matter at 50% C (=0.546)
CO2_TO_DM_CODE = 0.5                # what FUEL_MOD applies


def read(path, names):
    with netCDF4.Dataset(path) as nc:
        t = nc.variables["time"]
        time = netCDF4.num2date(t[:], t.units, only_use_cftime_datetimes=False,
                                only_use_python_datetimes=True)
        return np.array(time), {n: np.asarray(nc.variables[n][:], dtype=np.float64).reshape(len(time), -1)[:, 0]
                                for n in names}


def init_values(path):
    with netCDF4.Dataset(path) as nc:
        return {p: (float(np.ravel(nc.variables[p][:])[0]) if p in nc.variables else None) for p in POOLS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rundir")
    ap.add_argument("--plot")
    a = ap.parse_args()
    R = a.rundir
    out = {}
    for c in ["const", "field", "part1", "part2"]:
        f = os.path.join(R, c, "o_fire.nc")
        if os.path.exists(f):
            out[c] = read(f, POOLS + ["DFMC_1", "DFMC_10", "DFMC_100", "DFMC_1000", "LFMC_L", "LFMC_H"])
    tco2, co2 = read(os.path.join(R, "field", "o_co2.nc"), ["CO2flux"])

    # o_fire.nc record 0 is the initial state (written before the first step);
    # o_co2.nc starts one output interval later. Record i>=1 of o_fire matches
    # record i-1 of o_co2.
    print("== Test A: initial state (o_fire record 0) and after the first day (record 1)")
    for c, init in [("const", None), ("field", os.path.join(R, "surfinit_fuel.nc"))]:
        iv = init_values(init) if init else {"LLFL": 10.0, "LWFL": 0.0, "DFFL": 0.0, "DWFL": 0.0}
        t, v = out[c]
        day1 = {p: v[p][1] for p in POOLS}
        print(f"  {c:6s} init : " + "  ".join(f"{p}={iv[p]:.3f}" for p in POOLS) +
              f"  TOTAL={sum(iv.values()):.3f}")
        print(f"  {c:6s} day 1: " + "  ".join(f"{p}={day1[p]:.3f}" for p in POOLS) +
              f"  TOTAL={sum(day1.values()):.3f}")

    print("== Test B: restart reproducibility (part2 vs continuous 'field' over the same dates)")
    t2, v2 = out["part2"]
    tf, vf = out["field"]
    idx = {d: i for i, d in enumerate(tf)}
    common = [i for i, d in enumerate(t2) if d in idx]
    worst = 0.0
    for p in POOLS + ["DFMC_1", "DFMC_10", "DFMC_100", "DFMC_1000", "LFMC_L", "LFMC_H"]:
        # skip part2's record 0: its diagnostics (LFMC) are not restart fields
        # and are written as 0 before the first step of the restarted run
        c1 = [i for i in common if i > 0]
        d = np.abs(v2[p][c1] - vf[p][[idx[t2[i]] for i in c1]])
        worst = max(worst, d.max())
        print(f"  {p:9s} max|diff| over {len(common)} days = {d.max():.3e}")
    for f in ["restartout.nc"]:
        with netCDF4.Dataset(os.path.join(R, "part2", f)) as n2, netCDF4.Dataset(os.path.join(R, "field", f)) as nf:
            for p in POOLS:
                d = float(np.max(np.abs(np.asarray(n2.variables[p][:]) - np.asarray(nf.variables[p][:]))))
                print(f"  final {f}:{p} max|diff| = {d:.3e}")

    print("== Test C/D: fuel evolution in the 'field' run")
    t, v = out["field"]
    tot = sum(v[p] for p in POOLS)
    years = np.array([d.year for d in t])
    dt_out = 86400.0
    # o_co2 CO2flux is the mean over each output interval (kg CO2 m-2 s-1, +ve to atmosphere)
    cum_nee_dm_code = np.concatenate([[0.0], np.cumsum(co2["CO2flux"]) * dt_out * CO2_TO_DM_CODE])
    print(f"  total fuel: start(day1)={tot[0]:.3f}  end={tot[-1]:.3f}  min={tot.min():.3f}  max={tot.max():.3f} kg m-2")
    for y in np.unique(years):
        m = years == y
        nee = co2["CO2flux"][np.array([d.year for d in tco2]) == y].sum() * dt_out  # ~year (1-day shift)
        print(f"  {y}: mean TOTAL={tot[m].mean():7.3f}  end-of-year TOTAL={tot[m][-1]:7.3f}  "
              f"annual NEE={nee:+.3f} kgCO2/m2 -> code dTOTAL={-nee*CO2_TO_DM_CODE:+.3f} "
              f"(0.546 factor: {-nee*CO2_TO_DM:+.3f})  "
              f"seasonal LWFL range={v['LWFL'][m].min():.2f}-{v['LWFL'][m].max():.2f}")
    k = np.polyfit(np.arange(len(tot)) / 365.25, tot, 1)[0]
    print(f"  linear trend of TOTAL: {k:+.3f} kg m-2 per year")
    print(f"  TOTAL(end)-TOTAL(init) = {tot[-1]-tot[0]:+.4f};  -0.5*cumNEE = {-cum_nee_dm_code[-1]:+.4f} kg m-2")
    print(f"  max |TOTAL - (TOTAL(init) - 0.5*cumNEE)| = {np.max(np.abs(tot - (tot[0]-cum_nee_dm_code))):.2e}")
    jumps = {p: np.max(np.abs(np.diff(v[p][1:]))) for p in POOLS}  # excl. the step-1 re-partition
    print("  largest day-to-day change per pool: " + "  ".join(f"{p}={jumps[p]:.3f}" for p in POOLS) +
          f"  TOTAL={np.max(np.abs(np.diff(tot[1:]))):.3f}")
    print(f"  DFMC_1 range {v['DFMC_1'].min():.3f}-{v['DFMC_1'].max():.3f}, DFMC_1000 range "
          f"{v['DFMC_1000'].min():.3f}-{v['DFMC_1000'].max():.3f}, LFMC_H range "
          f"{v['LFMC_H'].min():.3f}-{v['LFMC_H'].max():.3f}")
    tc, vc = out["const"]
    totc = sum(vc[p] for p in POOLS)
    print(f"  const run TOTAL: day1={totc[0]:.3f} end={totc[-1]:.3f};  field-const difference: "
          f"day1={tot[0]-totc[0]:+.3f} end={tot[-1]-totc[-1]:+.3f} (constant offset => only total matters)")

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(3, 1, figsize=(11, 10), sharex=True)
        ax[0].plot(t, tot, color="#1f5fa8", label="field init: total")
        ax[0].plot(tc, totc, color="#999999", label="constant init (LLFL=10): total")
        ax[0].plot(t, tot[0] - cum_nee_dm_code, ":", color="#c0392b",
                   label="day1 total − 0.5·cumulative NEE")
        ax[0].set_ylabel("kg m$^{-2}$"); ax[0].legend(frameon=False); ax[0].set_title("Total fuel load")
        for p, col in zip(POOLS, ["#2e8b57", "#8b5a2b", "#d4a017", "#5d4037"]):
            ax[1].plot(t, v[p], color=col, label=p)
        ax[1].set_ylabel("kg m$^{-2}$"); ax[1].legend(frameon=False, ncol=4); ax[1].set_title("Fuel pools (field init)")
        for p, col in zip(["DFMC_1", "DFMC_100", "DFMC_1000"], ["#9ecae1", "#4292c6", "#08306b"]):
            ax[2].plot(t[1:], v[p][1:], color=col, label=p, lw=0.8)
        ax[2].set_ylabel("dead fuel moisture (kg kg$^{-1}$)"); ax[2].legend(frameon=False, ncol=3, loc="upper left")
        ax2 = ax[2].twinx()
        ax2.plot(t[1:], v["LFMC_H"][1:], color="#2e8b57", lw=0.8, label="LFMC_H")
        ax2.set_ylabel("live fuel moisture LFMC_H (%)", color="#2e8b57")
        ax[2].set_title("Fuel moisture (record 0 = pre-step diagnostics omitted)")
        fig.tight_layout(); fig.savefig(a.plot, dpi=110)
        print(f"plot: {a.plot}")


if __name__ == "__main__":
    main()

# Sparky fuel initialisation in ecLand: status, tests and drift assessment

Branch `sparky-fuel-init`, made from `origin/develop` f026d3d (gpbalsamo/ecland), 2026-12-01.
How to use the initialisation is described in `tools/sparky_fuel_init/README.md`.

## 1. Status audit (before this change)

- `LEFIRE` (NAMPARSOIL) runs `LFMC` → `DFMC` → `FUEL` from `cpg1s.F90`. The
  `GP1` slots are written there directly, so the state survives the end-of-step
  `GP0=GP1` commit.
- Prognostic fields, which are read and written in `soilinit`, `restartin.nc`
  and `restartout.nc`:
  - DFMC 1, 10, 100 and 1000 h
  - LLFL, LWFL, DFFL, DWFL
  - PPR
- LFMC_L and LFMC_H are diagnostic.
- `LWRFIRE` (NAM1S) writes `o_fire.nc`.
- Cold starts (`soilinit`) and restarts (`restartin.nc`) both read state
  through `SUGP1S` → `RDSUPR`.
- A fuel load missing from the input silently became `LLFL=10`, `LWFL=DFFL=DWFL=0` kg m-2.
- No ecLand input file carried fuel loads, so every LEFIRE run so far started
  from that constant. This includes `/perm/pad/liaise_fire_test`.

## 2. Input discovery

| What | Where | Notes |
|---|---|---|
| IFS Sparky cold-start file, every IFS grid (O63–O7999, TL/TCo, full) | `/ec/vol/centaur/pajm/SPARKY_CLIM/GRB/<grid>/SPARKY_INIT` | GRIB2. Fuel loads llfl, lwfl, dlfl, dwfl (paramId 232007–232010, kg m-2); dead fuel moisture fdlmc, ddlmc, fdwmc, ddwmc (232012–232015, kg kg-1). Each grid is a `cdo remapbil` onto the `climate.v021/<grid>/lsm` grid. |
| How IFS reads it | `/perm/pajm/git/ifs-scripts/pajm_CY49R1.M_SPARKY_TO_MASTER.IFS-3900/gen/getini_sparky` and `gen/dcfc` | Copied in as `INISPARKY` and read as `vs_llfl` … `vs_dfmc1000`. Experiments that used it: ilzx and imnh (1279_4), iqi8 (255_4), iqji (399_4), all `dcfc`. |
| Source of those GRIB files | `/ec/vol/centaur/pajm/SPARKY_CLIM/CFUEL_MAP_2019_05_timestep1.nc` | N1280 Gaussian latitudes × 5136 longitudes; llfl, lwfl, dlfl, dwfl in "Kg m-2"; NaN off land. A single day, 2019-05-01; the GRIB files label it 20190801. |
| Daily series 2003–2021 and climatologies | `/perm/pajm/DATA/CFUEL_MAP_YYYY_MM.nc`, `/perm/pajm/DATA/CLIMATOLOGIES/C_FUEL_MM*.nc` | Same grid. Variables Live_Leaf, Live_Wood, Dead_Foliage, Dead_Wood. |
| Newer ML (XGBoost) reconstruction, 1950–2024, 0.25° | `/ec/vol/centaur/pajm/SPARKY_DATASET/FUEL/` | Not used here. No units, and the mapping to the four pools is undocumented. |

Notes on the data:
- The variable mapping `llfl/lwfl/dlfl/dwfl → LLFL/LWFL/DFFL/DWFL` follows the
  IFS reader (`dlfl` is read as `vs_dffl`).
- At US-Ha1 the tool gives 0.146, 8.19, 1.39 and 1.69 kg m-2. The IFS O400 file
  gives 0.126, 7.84, 1.53 and 1.86 kg m-2 at the nearest grid point, 16 km away.
- Units are labelled only "kg m-2". The upstream chain starts from ESA-CCI
  above-ground biomass (dry matter) and evolves it with CAMS NEE, so the most
  plausible basis is kg dry matter m-2. **This needs confirmation from Joe.**
- The DFMC fields in the IFS file are scaled by 3/8 by a script
  (`REMOVE_NANS.py`), and the fine and dense classes are identical copies. They
  are **not** used here. Dead fuel moisture keeps its constant cold-start
  values, which adjust within days; the 1000 h class takes about 6 weeks.

## 3. Implementation (small, uses existing infrastructure)

- **No new reader.** Fuel loads are ordinary variables of `soilinit`, which
  `RDSUPR` already reads. They are added offline by
  `tools/sparky_fuel_init/ecland_sparky_fuel_init.py`. The tool:
  - reads the N1280 source directly, so there is no double interpolation
  - uses the nearest cell for sites and a box mean for grids
  - widens the search near coasts
  - masks to 0 where there is no land or no vegetation, as FUEL_MOD does
  - records provenance in the variable attributes
- **`RDSUPR`:**
  - When LEFIRE is on, it logs whether the fuel loads were read or fell back to
    the constant.
  - It sets NaN, negative or >1e4 values in the read loads to 0 and logs the
    count. Without this, a 1e20 `_FillValue` would enter the total and never
    leave it.
  - It never overwrites a field it has read, so restarts keep their state.
- **New switch `NAMPARSOIL:LEFUELINIT`** (default `.FALSE.`). It turns a missing
  fuel load into an abort. It is wired through `yos_soil`, `yos_nampars1`,
  `rdnml_params`, `sussurf_params` and `namparsoil.h`.
- With LEFIRE off, nothing changes (Test E).

## 4. Tests

All runs used the Intel 2023.2 `arch/ecmwf/hpc2020/default` build on `srun -q nf`.
Run directories: `/perm/pad/ecland-sparky-runs/{US-Ha1,EU-001}`.

| Test | Result |
|---|---|
| **A: initialisation** (EU-001, 0.25°, 10,362 model points) | Constant start: 10.00 kg m-2 at every vegetated point. Field start: total 0.001–26.5 kg m-2, mean 6.59. 78% of vegetated points are below 10. High in the forested Alps, Carpathians and central Europe; low in Iberia and North Africa. Unvegetated land is 0. Plot: `EU-001/fuel_init_EU-001.png`. |
| **B: restart** (US-Ha1, 3 years + 3 years against 6 years continuous) | Fuel loads, DFMC and LFMC are **bit-identical** on all 1097 overlapping days, and so are the final `restartout`. The one exception is the restarted run's first output record, which shows LFMC = 0 (see §6). |
| **C: site run with LEFIRE and LWRFIRE** (US-Ha1 1991–1996) | `o_fire.nc` is written. DFMC_1 ranges 0.07–0.30 and DFMC_1000 0.10–0.20; LFMC_H is 110–131 %. With `LEFUELINIT`, a `soilinit` without fuel loads aborts as intended. |
| **D: drift** (US-Ha1, 6 years) | See §5. Plot: `US-Ha1/fuel_US-Ha1.png`; numbers: `US-Ha1/analysis.txt`. |
| **E: regression** | **DP:** `ctest -R ^ecland_` passes 9/9 (1 disabled upstream), the same as the unmodified baseline. With LEFIRE off, every variable of `o_gg`, `o_fix` and `restartout` in both CI tests is bit-identical to the baseline build. **SP build** (with `--with-single-precision`, which builds both SP and DP): 18/18 pass (2 disabled upstream). |

## 5. Drift assessment: what initialisation fixes, and what it cannot

1. **Only the total fuel load is a real initial condition.**
   - `FUEL_MOD` recomputes the four-way split at every step from the total, the
     vegetation type/cover tables and the current LAI.
   - The dataset's live/dead partition is therefore replaced at step 1. At
     US-Ha1: DFFL 1.39 → 3.76, DWFL 1.69 → 0.42, LWFL 8.19 → 7.12, with the
     total unchanged.
2. **The total is a pure integrator of NEE, with no restoring term.**
   - TOTAL(t) = TOTAL(0) − 0.5·∫NEE dt, verified to 5e-7 kg m-2 over 6 years.
     The only limit is the floor at 0.
   - There is therefore no spin-up that converges. An initial error never
     decays: the constant-start run stays exactly 1.424 kg m-2 below the
     field-start run for the whole 6 years.
   - So a good initial state matters permanently, but it cannot stop drift.
3. **The drift is ½ × annual NEE.**
   - At US-Ha1, CTESSEL's annual NEE is +1.1 to +2.4 kg CO2 m-2 yr-1, a net
     source.
   - The total therefore falls about 1.08 kg m-2 per year, from 11.4 to
     5.3 kg m-2 (−53%) in 6 years.
   - Harvard Forest is an observed net carbon *sink* (of order −0.7 to
     −0.9 kg CO2 m-2 yr-1 in the literature). The sign of the drift here comes
     from CTESSEL's carbon balance, not from the initial state. CTESSEL's
     ecosystem respiration follows a Q10 temperature law and is not limited by
     any carbon pool, so nothing forces annual NEE towards zero.
4. **Units and sign of the NEE term.**
   - Sign: `PCO2FLUX` is kg CO2 m-2 s-1, positive to the atmosphere, and it is
     subtracted. This is correct.
   - Conversion: kg CO2 → kg dry matter at 50% carbon is
     12.011/44.009/0.5 = 0.546. The code uses 0.5, which is 8% low. This is
     correct only if the fuel is dry matter.
   - The original IFS Sparky *added* CAMS NEE ("PSNEE"). If that product is in
     kg C rather than kg CO2, its factor would also differ. **Joe should check.**
5. **NEE is not an above-ground biomass increment.**
   - NEE also includes heterotrophic (soil and litter) respiration and root
     growth.
   - Using NEE in this way books soil respiration as a loss of above-ground fuel.
6. **The LAI-driven repartition is reversible and non-physical.**
   - Live wood depends on LAI^1.667 and on the total.
   - At US-Ha1, LWFL swings by about 40% each year (6.9–11.2 kg m-2 in 1991)
     while the total changes by less than 0.02 kg m-2 per day. Live wood becomes
     dead foliage in autumn and becomes live again in spring.
   - With the smooth LAI climatology used here (`LELAIV`) these are seasonal
     swings rather than one-step jumps: the largest daily change in LWFL is
     0.19 kg m-2. LAI updated in steps (for example monthly fields or
     assimilated LAI) would show the same flow as jumps.

**Conclusion.** Field-based initialisation removes an arbitrary,
geographically uniform start, and it matters permanently because nothing
relaxes the total. Drift is unbounded and equal to ½·∫NEE, and the live/dead
split is diagnostic. Both are carbon-allocation problems, and changing them was
outside this task.

Candidate next steps, all needing scientific review:
- (a) Use 0.546 once the mass basis is confirmed.
- (b) Drive the total with an above-ground NPP allocation instead of NEE, or tie
  it to CTESSEL's own biomass (`PBIOM`, `PBIOMSTR`) when vegetation is interactive.
- (c) Make the live→dead→decay flows prognostic with turnover times. This is
  where the LSCE/ORCHIDEE vegetation and litter pools would connect.
- (d) As an interim, relax the total towards the 2003–2021 fuel climatology.
  The timescale for this is a scientific choice.

## 6. Pre-existing issues found (not changed)

- **`LWRGGD=.TRUE.` at site configuration** aborts in `SUDCDF` with "NetCDF: Not
  a valid ID". It does so with the unmodified baseline binary too.
- **Login-node runs** hit a floating-point exception in `CPTAVE` during setup
  (`__libm_log`), with the baseline binary too. Running through `srun -q nf`,
  as CI does, avoids it.
- **LFMC after a restart:** LFMC is diagnostic and not in the restart, so the
  first `o_fire` record of a restarted run shows 0.

## 7. Not done (needs agreement or input)

- No global or multi-resolution ecLand runs. Only the 0.25° EU domain and one site.
- Not done: reading the IFS GRIB `SPARKY_INIT` directly. The NetCDF route covers
  ecLand offline.
- The Confluence page (753670154) was not accessible from the HPC and was not read.
- Still to decide: whether to start from a date-matched or climatological fuel
  field instead of the 2019-05-01 snapshot.
- Still to check: whether `/ec/vol/centaur/pajm` is a durable place to reference.

# Sparky in ecLand: field-based fuel initialisation (handover, 2026-12-01)

**For:** Joe McNorton, Anna Agustí-Panareda, LSCE (P. Peylin's team), G. Balsamo
**Branch:** `sparky-fuel-init` (local; not pushed), from gpbalsamo/ecland `develop` f026d3d
**Details:** `SPARKY_FUEL_INIT_NOTES.md`; usage: `tools/sparky_fuel_init/README.md`

## What changed

- **New initial state.** LEFIRE cold starts can now use Joe's Sparky fuel map,
  the same N1280 source the IFS `INISPARKY` files are remapped from, instead of
  the constant `LLFL=10 kg m-2`.
- **No new reader.** A small offline tool writes LLFL/LWFL/DFFL/DWFL into
  `soilinit`, and ecLand reads them with its existing reader.
- **New switch.** `NAMPARSOIL:LEFUELINIT=.TRUE.` makes a missing fuel field an
  error instead of a silent fallback.
- **Clean inputs.** Invalid values (NaN, negative or fill) are set to 0 and logged.
- **No other effect.** Restarts keep their state. With LEFIRE off, outputs are
  bit-identical to `develop`.

## What the tests show

- **EU 0.25° domain:** realistic spatial structure (0–26 kg m-2, mean 6.6),
  against a uniform 10.
- **Restart:** bit-identical to the continuous run (US-Ha1, 3 + 3 years against 6).
- **Regression:** all DP CI tests pass and are bit-identical with LEFIRE off.
  SP: 18/18 pass in the SP build.

## What initialisation cannot fix (carbon-allocation issues)

1. Only the **total** fuel load is carried forward. The live/dead and leaf/wood
   split is recomputed from LAI at every step. The dataset's partition is lost
   at step 1, and live wood swings about 40% per season, dead becoming live
   again each spring.
2. The total is a **pure integrator of −0.5·NEE**, with no relaxation.
   - An initial error never decays.
   - Drift equals half the annual CTESSEL NEE. At Harvard Forest CTESSEL is a
     net source, so fuel falls 53% in 6 years.
   - NEE also includes soil and heterotrophic respiration and root growth.
3. The CO2→dry-matter factor should be 0.546 rather than 0.5, if the fuel is dry
   matter. The original IFS code added CAMS NEE; its units need checking.

## Questions for the team

- **Joe:**
  - Is the fuel map in kg dry matter m-2?
  - What are the CAMS NEE units in the IFS Sparky formula?
  - Should we start from the 2019-05-01 snapshot or from the 2003–2021 daily
    climatology?
  - Is `/ec/vol/centaur/pajm` a stable location?
- **LSCE and Anna:** proposed direction (needs review):
  - replace the NEE driver with above-ground NPP allocation, or tie it to CTESSEL biomass
  - add explicit live→dead→decay turnover pools, which is where the ORCHIDEE
    vegetation and litter pools connect
  - keep one carbon/biomass state shared by Sparky and the CO2 fluxes

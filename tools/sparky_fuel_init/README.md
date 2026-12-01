# Sparky (LEFIRE) fuel-load initialisation

ecLand's Sparky fire-condition chain (`LEFIRE`, see `src/surf/module/yos_soil.F90`)
has four prognostic fuel loads in kg m-2:

| ecLand | meaning |
|---|---|
| `LLFL` | live leaf fuel load |
| `LWFL` | live wood fuel load |
| `DFFL` | dead foliage fuel load |
| `DWFL` | dead wood fuel load |

They are read by `RDSUPR` from the initial-state file `soilinit` on a cold
start, or from `restartin.nc` on a restart. There is no separate fuel input
file: the fuel loads are variables of the init/restart file, like every other
ecLand prognostic.

`ecland_sparky_fuel_init.py` adds geographically varying initial loads to an
existing `soilinit`.

## Input data

The source is the Sparky fuel map used for the IFS Sparky cold start (J. McNorton):

- `/ec/vol/centaur/pajm/SPARKY_CLIM/CFUEL_MAP_2019_05_timestep1.nc` (the default)
  - global, N1280 Gaussian latitudes × 5136 longitudes (~9 km)
  - variables `llfl`, `lwfl`, `dlfl`, `dwfl` in kg m-2; NaN over sea, ice and where there is no data
  - a single daily snapshot, valid 2019-05-01 (the first day of `/perm/pajm/DATA/CFUEL_MAP_2019_05.nc`)
- The IFS reads the same data as GRIB at every IFS resolution, as
  `/ec/vol/centaur/pajm/SPARKY_CLIM/GRB/<grid>/SPARKY_INIT` (paramIds 232007–232010).
  Those GRIB fields are bilinear remaps of this N1280 file onto the
  `climate.v021` grids, so this tool reads the N1280 source directly and does
  not interpolate twice.
- Daily 2003–2021 fields on the same grid are in `/perm/pajm/DATA/CFUEL_MAP_YYYY_MM.nc`
  (variables `Live_Leaf`, `Live_Wood`, `Dead_Foliage`, `Dead_Wood`). Use
  `--source` with a single-time file in the same layout to start from another date.

Variable mapping: `llfl→LLFL`, `lwfl→LWFL`, `dlfl→DFFL`, `dwfl→DWFL`.
No unit conversion is applied. The source labels its values only "kg m-2". The
upstream chain begins from ESA-CCI above-ground biomass, which is dry matter,
so the loads are most plausibly kg dry matter m-2. **This is not yet confirmed
with the data provider.**

## Usage

```bash
python3 -I tools/sparky_fuel_init/ecland_sparky_fuel_init.py \
    -i surfinit_<SITE>.nc -c surfclim_<SITE>.nc -o surfinit_<SITE>_fuel.nc
```

- `-c/--surfclim` (recommended) sets the loads to 0 where `landsea < 0.5` or
  `cvl + cvh <= 0.001`. `FUEL_MOD` would zero these points itself at the first
  timestep.
- `-m nearest|boxmean`:
  - `nearest` (the default for a single point) takes the source cell containing the point.
  - `boxmean` (the default for gridded files) averages all valid source cells
    inside the target cell. The cell size comes from the target's lat/lon spacing.
  - Either way, a point with no valid source value (for example a coastal
    point) widens its search by up to `--max-search` cells. If it still finds
    nothing, the load is 0. The tool prints how often each case happened.
- The input file is never modified. An input that already has fuel loads is
  refused unless `--overwrite` is given.
- Both layouts are supported: `(lat, lon)` axes (sites and regional domains)
  and point lists where `lat`/`lon` have the same dimensions as the fields.

Use the new file as `soilinit`, for example as `surfinit_<SITE>.nc` in the
`INICLMDIR` passed to `ecland-run-model`.

## Namelist

```fortran
&NAMPARSOIL
  LEFIRE=.TRUE.       ! run the fuel-moisture / fuel-load chain
  LEFUELINIT=.TRUE.   ! abort if LLFL/LWFL/DFFL/DWFL are missing from soilinit/restart
/
&NAM1S
  LWRFIRE=.TRUE.      ! write o_fire.nc
/
```

## Cold starts, warm starts and fallbacks

- **Cold start** (`NSTART=0`): the loads come from `soilinit`. If any is
  missing, `RDSUPR` logs a `WARNING` and uses the compatibility fallback
  `LLFL=10`, `LWFL=DFFL=DWFL=0` kg m-2. With `LEFUELINIT=.TRUE.` it aborts instead.
- **Warm start**: the loads come from `restartin.nc`, or from the previous
  `restartout` that `ecland-run-model` links as `soilinit` between spin-up
  loops. Values that are read are never replaced by external data.
  `LEFUELINIT` catches a restart written by a run without `LEFIRE`.
- **Values that are read** but are NaN, negative or larger than 1e4 kg m-2
  (for example a 1e20 `_FillValue`) are set to 0, and the count is logged.
- The log line `RDSUPR: LEFIRE FUEL LOADS LLFL/LWFL/DFFL/DWFL READ FROM INPUT FILE`
  confirms that a field-based start was used.

## Important: only the total is carried forward

`FUEL_MOD` recomputes the four-way split at every timestep from the total of
the four loads. It uses the vegetation type/cover tables and the current LAI.
The split you initialise is therefore replaced at the first timestep. Only the
grid-point total `LLFL+LWFL+DFFL+DWFL` acts as an initial condition. The
dataset's own live/dead partition is not kept. See `SPARKY_FUEL_INIT_NOTES.md`
in the repository root for this and for the drift assessment.

## Reproducibility

- The restart schema already includes the four loads, so continuous and
  restarted runs carry the same state.
- The tool is deterministic. Its output records the source path, valid date,
  sampling method and masking in each variable's attributes and in `history`.

#!/usr/bin/env python3
# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
"""Add field-based initial fuel loads (LLFL, LWFL, DFFL, DWFL) to an ecLand
soilinit file, for LEFIRE cold starts.

The fields are sampled from the Sparky fuel map used by the IFS Sparky
cold start (McNorton, ECMWF): a global N1280 (~9 km) Gaussian-latitude file
with variables llfl/lwfl/dlfl/dwfl in kg m-2. The IFS GRIB INISPARKY files at
/ec/vol/centaur/pajm/SPARKY_CLIM/GRB/<grid>/SPARKY_INIT are bilinear remaps
of the same N1280 snapshot, so reading the N1280 source directly gives the
same data at every ecLand resolution without a second interpolation.

Mapping (source -> ecLand):  llfl->LLFL, lwfl->LWFL, dlfl->DFFL, dwfl->DWFL.
Units are kept as given (kg m-2); no carbon/dry-matter conversion is applied
(see README: the source is most plausibly dry matter, not yet confirmed).

Sampling:
  nearest  -- value of the source cell containing the point (default for a
              single site, or --method nearest).
  boxmean  -- mean of all valid source cells inside the target cell, whose
              half-widths are taken from the target lat/lon axis spacing
              (default for gridded targets).
  If no valid source value is found (NaN: ocean, ice, no data), the search
  is widened by up to --max-search source cells; failing that, 0.

Masking (with --surfclim): points with land fraction < 0.5 or with total
vegetation cover cvl+cvh <= 0.001 are set to 0, which is what FUEL_MOD
itself does at its first timestep.

The input soilinit is never modified: the result goes to --output.
"""
import argparse
import datetime
import os
import sys

import numpy as np
import netCDF4

SRC_DEFAULT = "/ec/vol/centaur/pajm/SPARKY_CLIM/CFUEL_MAP_2019_05_timestep1.nc"
MAPPING = [("llfl", "LLFL", "Live leaf fuel load"),
           ("lwfl", "LWFL", "Live wood fuel load"),
           ("dlfl", "DFFL", "Dead foliage fuel load"),
           ("dwfl", "DWFL", "Dead wood fuel load")]


def read_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--soilinit", required=True, help="input ecLand soilinit (surfinit_*.nc)")
    p.add_argument("-o", "--output", required=True, help="output soilinit with fuel loads added")
    p.add_argument("-s", "--source", default=SRC_DEFAULT, help="fuel map NetCDF (default: %(default)s)")
    p.add_argument("-c", "--surfclim", help="ecLand surfclim for land/vegetation masking (recommended)")
    p.add_argument("-m", "--method", choices=["auto", "nearest", "boxmean"], default="auto")
    p.add_argument("--max-search", type=int, default=3,
                   help="widen search by up to this many source cells if no valid value (default 3)")
    p.add_argument("--overwrite", action="store_true",
                   help="replace LLFL/LWFL/DFFL/DWFL if already present in the input")
    return p.parse_args()


def target_points(nc):
    """Return (lat, lon, shape, dims) of the soilinit's 2D horizontal layout."""
    tmpl = nc.variables["AvgSurfT"]
    dims = tmpl.dimensions
    shape = tmpl.shape
    lat = np.asarray(nc.variables["lat"][:], dtype=np.float64)
    lon = np.asarray(nc.variables["lon"][:], dtype=np.float64)
    if nc.variables["lat"].dimensions == ("lat",) and dims == ("lat", "lon"):
        la2, lo2 = np.meshgrid(lat, lon, indexing="ij")
    elif nc.variables["lat"].dimensions == dims:
        la2, lo2 = lat.reshape(shape), lon.reshape(shape)
    else:
        sys.exit(f"unsupported soilinit layout: AvgSurfT{dims}, lat{nc.variables['lat'].dimensions}")
    return la2, lo2, shape, dims


def axis_halfwidth(v):
    v = np.unique(np.asarray(v, dtype=np.float64).ravel())
    if v.size < 2:
        return None
    return 0.5 * np.median(np.diff(v))


def main():
    a = read_args()
    if os.path.abspath(a.output) == os.path.abspath(a.soilinit):
        sys.exit("--output must differ from --soilinit")

    with netCDF4.Dataset(a.soilinit) as nc:
        la, lo, shape, dims = target_points(nc)
        present = [e for _, e, _ in MAPPING if e in nc.variables]
        hlat = axis_halfwidth(nc.variables["lat"][:])
        hlon = axis_halfwidth(nc.variables["lon"][:])
    if present and not a.overwrite:
        sys.exit(f"{a.soilinit} already has {present}; use --overwrite to replace")

    method = a.method
    if method == "auto":
        method = "boxmean" if (la.size > 1 and hlat and hlon) else "nearest"

    src = netCDF4.Dataset(a.source)
    slat = np.asarray(src.variables["lat"][:], dtype=np.float64)
    slon = np.asarray(src.variables["lon"][:], dtype=np.float64)
    nlon = slon.size
    dlon = 360.0 / nlon
    lon0 = slon[0]
    # lat is a Gaussian (non-uniform) set: nearest by search on the sorted axis
    order = np.argsort(slat)
    slat_sorted = slat[order]

    def ilat(x):
        k = np.clip(np.searchsorted(slat_sorted, x), 1, slat.size - 1)
        k = np.where(np.abs(slat_sorted[k - 1] - x) <= np.abs(slat_sorted[k] - x), k - 1, k)
        return order[k]

    def ilon(x):
        return np.rint(((x - lon0) % 360.0) / dlon).astype(int) % nlon

    lat_f = la.ravel()
    lon_f = lo.ravel()
    npt = lat_f.size

    # index windows per target point
    if method == "nearest":
        win = [(ilat(np.array([y]))[0], ilat(np.array([y]))[0], ilon(np.array([x]))[0], 0)
               for y, x in zip(lat_f, lon_f)]
    else:
        win = []
        for y, x in zip(lat_f, lon_f):
            r = np.where((slat >= y - hlat) & (slat <= y + hlat))[0]
            if r.size == 0:
                r = ilat(np.array([y]))
            nh = max(0, int(np.floor(hlon / dlon)))
            win.append((r.min(), r.max(), ilon(np.array([x]))[0], nh))

    tvar = src.variables["llfl"]
    has_time = tvar.ndim == 3
    out = {}
    stats = {"fallback_search": 0, "no_value": 0}
    for sname, ename, _ in MAPPING:
        v = src.variables[sname]
        data = np.asarray(v[0] if has_time else v[:], dtype=np.float64)
        data = np.where(np.isfinite(data), data, np.nan)
        res = np.zeros(npt)
        for p, (r0, r1, c, nh) in enumerate(win):
            val = np.nan
            for extra in range(0, a.max_search + 1):
                rr = np.arange(max(0, r0 - extra), min(slat.size, r1 + extra + 1))
                cc = np.arange(c - nh - extra, c + nh + extra + 1) % nlon
                blk = data[np.ix_(rr, cc)]
                if np.isfinite(blk).any():
                    val = np.nanmean(blk)
                    if extra > 0 and sname == "llfl":
                        stats["fallback_search"] += 1
                    break
            if not np.isfinite(val):
                if sname == "llfl":
                    stats["no_value"] += 1
                val = 0.0
            res[p] = max(0.0, val)
        out[ename] = res.reshape(shape)
    src_date = ""
    if has_time:
        t = src.variables["time"]
        src_date = str(netCDF4.num2date(t[0], t.units, getattr(t, "calendar", "standard")))
    src.close()

    nmask = 0
    if a.surfclim:
        with netCDF4.Dataset(a.surfclim) as cl:
            def get2d(name):
                return np.asarray(cl.variables[name][:], dtype=np.float64).reshape(shape)
            lsm = get2d("landsea") if "landsea" in cl.variables else np.ones(shape)
            cv = get2d("cvl") + get2d("cvh")
        novg = (lsm < 0.5) | (cv <= 0.001)
        nmask = int(novg.sum())
        for k in out:
            out[k] = np.where(novg, 0.0, out[k])

    # write: copy the input file, then add the four variables
    with netCDF4.Dataset(a.soilinit) as nin, netCDF4.Dataset(a.output, "w", format=nin.data_model) as nout:
        nout.setncatts(nin.__dict__)
        for d, dim in nin.dimensions.items():
            nout.createDimension(d, None if dim.isunlimited() else len(dim))
        for name, var in nin.variables.items():
            if name in out:
                continue
            fill = var.getncattr("_FillValue") if "_FillValue" in var.ncattrs() else None
            o = nout.createVariable(name, var.datatype, var.dimensions, fill_value=fill)
            o.setncatts({k: var.getncattr(k) for k in var.ncattrs() if k != "_FillValue"})
            o[:] = var[:]
        now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
        for sname, ename, lname in MAPPING:
            o = nout.createVariable(ename, "f4", dims)
            o.units = "kg m-2"
            o.long_name = lname + " (LEFIRE initial state)"
            o.source = f"{a.source}:{sname}" + (f" (valid {src_date})" if src_date else "")
            o.method = method + (" ; masked to 0 where landsea<0.5 or cvl+cvh<=0.001" if a.surfclim else "")
            o.mass_basis = "as in source (kg m-2; most plausibly dry matter, unverified)"
            o[:] = out[ename].astype(np.float32)
        hist = getattr(nin, "history", "")
        nout.history = (f"{now}: ecland_sparky_fuel_init.py added LLFL/LWFL/DFFL/DWFL from {a.source}\n" + hist)

    tot = sum(out.values())
    print(f"points={npt} method={method} source_date={src_date or 'n/a'} masked_no_veg={nmask} "
          f"widened_search={stats['fallback_search']} no_value={stats['no_value']}")
    for _, e, _ in MAPPING:
        f = out[e]
        print(f"  {e}: min={f.min():.4g} max={f.max():.4g} mean={f.mean():.4g}")
    print(f"  TOTAL: min={tot.min():.4g} max={tot.max():.4g} mean={tot.mean():.4g}")
    print(f"wrote {a.output}")


if __name__ == "__main__":
    main()

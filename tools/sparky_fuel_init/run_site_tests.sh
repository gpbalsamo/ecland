#!/usr/bin/env bash
# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#
# Sparky fuel-initialisation site experiments (single column, cheap).
#
#   const : LEFIRE, original soilinit -> constant fallback (LLFL=10, others 0)
#   field : LEFIRE + LEFUELINIT, soilinit with dataset fuel loads (full period)
#   part1 : as field, first NSPLIT steps only, writes restartout.nc
#   part2 : as field, restarted from part1's restartout.nc up to NSTOP
#   off   : LEFIRE off (regression reference for "Sparky disabled")
#
# usage: run_site_tests.sh <ecland-master-exe> <input-dir> <site> <out-dir> [NSPLIT]
#   <input-dir> holds met_insituHT_<site>.nc, surfinit_<site>.nc, surfclim_<site>.nc
#   and a base namelist "namelist" (e.g. a CI test's input.namelist).
set -euo pipefail
EXE=$(readlink -f "$1"); IN=$(readlink -f "$2"); SITE=$3; OUT=$4; NSPLIT=${5:-52560}
HERE=$(cd "$(dirname "$0")" && pwd)
# same launch as the CI tests: one task on a shared (fractional) Atos node
LAUNCH=${LAUNCH:-srun -q nf -n 1 -c 1}
mkdir -p "$OUT"; OUT=$(readlink -f "$OUT")

NSTOP=$(sed -n 's/^ *NSTOP *= *\([0-9]*\).*/\1/p' "$IN/namelist" | head -1)

[[ -f $OUT/surfinit_fuel.nc ]] || python3 -I "$HERE/ecland_sparky_fuel_init.py" \
    -i "$IN/surfinit_$SITE.nc" -c "$IN/surfclim_$SITE.nc" -o "$OUT/surfinit_fuel.nc"

# make_namelist <out> <nstart> <nstop> <lnf> <lefire> <lefuelinit>
make_namelist() {
  python3 -I - "$IN/namelist" "$@" <<'EOF'
import re, sys
src, out, nstart, nstop, lnf, lefire, lefuelinit = sys.argv[1:]
s = open(src).read()
s = re.sub(r"(?m)^(\s*)NSTART\s*=\s*\d+", rf"\g<1>NSTART={nstart}", s)
s = re.sub(r"(?m)^(\s*)NSTOP\s*=\s*\d+", rf"\g<1>NSTOP={nstop}", s)
s = re.sub(r"(?m)^(\s*)NFRPOS\s*=\s*\d+", r"\g<1>NFRPOS=48", s)     # daily output
s = re.sub(r"(?m)^(\s*)LNF\s*=\s*\.\w+\.", rf"\g<1>LNF={lnf}", s)
s = re.sub(r"(?m)^(\s*)LWRCO2\s*=\s*\.\w+\.", r"\g<1>LWRCO2=.TRUE.", s)
s = s.replace("&NAM1S\n", "&NAM1S\n    LWRFIRE=" + lefire + "\n", 1)
s = re.sub(r"&NAMPARSOIL\s*\n", f"&NAMPARSOIL\n  LEFIRE={lefire}\n  LEFUELINIT={lefuelinit}\n", s, 1)
open(out, "w").write(s)
EOF
}

# run_case <name> <soilinit> <nstart> <nstop> <lnf> <lefire> <lefuelinit> [restartin]
run_case() {
  local name=$1 init=$2 ns=$3 ne=$4 lnf=$5 lf=$6 lfi=$7 rin=${8:-}
  local d=${OUT:?}/${name:?}; rm -rf -- "${OUT:?}/${name:?}"; mkdir -p "$d"; cd "$d"
  make_namelist input "$ns" "$ne" "$lnf" "$lf" "$lfi"
  ln -s "$IN/met_insituHT_$SITE.nc" forcing
  cp "$init" soilinit; cp "$IN/surfclim_$SITE.nc" surfclim
  [[ -n $rin ]] && cp "$rin" restartin.nc
  echo "+ $name: steps $ns-$ne LEFIRE=$lf LEFUELINIT=$lfi"
  OMP_NUM_THREADS=1 $LAUNCH "$EXE" > run.log 2>&1 || { echo "  FAILED, see $d/run.log"; tail -20 run.log; return 1; }
  grep -h 'RDSUPR: .*FUEL\|RDSUPR: WARNING' run.log | sed 's/^/  /' || true
}

run_case const "$IN/surfinit_$SITE.nc"  0 "$NSTOP"  .TRUE. .TRUE. .FALSE.
run_case field "$OUT/surfinit_fuel.nc"  0 "$NSTOP"  .TRUE. .TRUE. .TRUE.
run_case part1 "$OUT/surfinit_fuel.nc"  0 "$NSPLIT" .TRUE. .TRUE. .TRUE.
run_case part2 "$OUT/surfinit_fuel.nc"  "$NSPLIT" "$NSTOP" .FALSE. .TRUE. .TRUE. "$OUT/part1/restartout.nc"
run_case off   "$IN/surfinit_$SITE.nc"  0 "$NSTOP"  .TRUE. .FALSE. .FALSE.
# LEFUELINIT must abort on a soilinit without fuel loads
if run_case strict "$IN/surfinit_$SITE.nc" 0 48 .TRUE. .TRUE. .TRUE. >/dev/null 2>&1; then
  echo "+ strict: UNEXPECTED SUCCESS (LEFUELINIT did not abort)"; exit 1
else
  echo "+ strict: aborted as expected: $(grep -h 'LEFUELINIT' "$OUT/strict/run.log" | tail -1)"
fi
echo "done: $OUT"

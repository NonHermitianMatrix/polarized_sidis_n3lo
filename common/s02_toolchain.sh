#!/bin/bash
# s02_toolchain: install the project's tools in project space (rules R29) and test them.
#   bash common/s02_toolchain.sh fetch   # login node (network): download pinned sources
#   bash common/s02_toolchain.sh build   # compute node: build, install, run checks
# Outputs: common/s02_result/{toolchain.json, *.log}
set -euo pipefail
ROOT=$HOME/polarized_sidis_n3lo
T=$ROOT/.tools; SRC=$T/src; RES=$ROOT/common/s02_result
mkdir -p "$SRC" "$RES"

# name|url|extra-curl-args   (versions pinned, all released >= 2 weeks before 2026-10-21)
PINS=(
"kira-3.1|https://kira.hepforge.org/downloads?f=binaries/kira-3.1|"
"qgraf-3.6.10.tgz|http://qgraf.tecnico.ulisboa.pt/v3.6/qgraf-3.6.10.tgz|-u anonymous:anonymous"
"form-5.0.2.tar.gz|https://github.com/form-dev/form/releases/download/v5.0.2/form-5.0.2.tar.gz|"
"Ferl7.tar.gz|http://home.bway.net/lewis/fermat64/Ferl7.tar.gz|"
"feyncalc-10.2.1.tar.gz|https://github.com/FeynCalc/feyncalc/archive/refs/tags/Release-10_2_1.tar.gz|"
"SubTropica-1.2.16.paclet|https://github.com/SubTropica/SubTropica/releases/download/v1.2.16/SubTropica-1.2.16.paclet|"
"HyperFLINT-1.2.16.paclet|https://github.com/SubTropica/SubTropica/releases/download/v1.2.16/HyperFLINT-1.2.16.paclet|"
"amflow-2.0.tar.gz|https://gitlab.com/multiloop-pku/amflow/-/archive/2.0/amflow-2.0.tar.gz|"
"plt-e0284d0.tar.gz|https://gitlab.com/pltteam/plt/-/archive/e0284d0cba0299f6d584094a053d3e890d13aebe/plt-e0284d0.tar.gz|"
"feynhelpers-2.0.0.tar.gz|https://github.com/FeynCalc/feynhelpers/archive/refs/tags/Release-2_0_0.tar.gz|"
)

fetch() {
  cd "$SRC"
  for p in "${PINS[@]}"; do
    IFS='|' read -r name url extra <<<"$p"
    [ -s "$name" ] || curl -sfL -m 600 $extra -o "$name" "$url"
    echo "FETCHED $name $(sha256sum "$name" | cut -c1-64)"
  done
  sha256sum * > "$RES/sources.sha256"
}

build() {
  module load gcc/12.5.0 gmp/6.2.1 mpfr/4.1.0 zlib/1.2.11 mathematica 2>/dev/null || true
  cd "$SRC" && sha256sum -c "$RES/sources.sha256" > "$RES/sources_verify.log"
  echo "GATE sources_sha256 PASS"
  B=$(mktemp -d /u/scratch/r/rushil/polarized_sidis_n3lo_work/s02_build.XXXX)
  # FORM
  tar xzf "$SRC/form-5.0.2.tar.gz" -C "$B"
  ( cd "$B"/form-5.0.2 && ./configure --prefix="$T/form" --without-zstd --without-flint > "$RES/form_configure.log" 2>&1 \
      && make -j"${NSLOTS:-4}" > "$RES/form_make.log" 2>&1 && make install >> "$RES/form_make.log" 2>&1 )
  echo "PROGRESS 1/5 form built"
  # QGRAF
  mkdir -p "$B/qgraf" "$T/bin" && tar xzf "$SRC/qgraf-3.6.10.tgz" -C "$B/qgraf"
  F=$(ls "$B"/qgraf/*.f* | head -1)
  gfortran -O2 -o "$T/bin/qgraf" "$F" > "$RES/qgraf_build.log" 2>&1
  echo "PROGRESS 2/5 qgraf built"
  # Kira + Fermat
  install -m 755 "$SRC/kira-3.1" "$T/bin/kira"
  tar xzf "$SRC/Ferl7.tar.gz" -C "$T"
  echo "PROGRESS 3/5 kira+fermat installed"
  # Wolfram packages in a project-private user base
  export MATHEMATICA_USERBASE=$T/wolfram_userbase
  A=$MATHEMATICA_USERBASE/Applications; mkdir -p "$A"
  for pair in "feyncalc-10.2.1.tar.gz:FeynCalc" "amflow-2.0.tar.gz:AMFlow" "plt-e0284d0.tar.gz:PolyLogTools"; do
    tgz=${pair%%:*}; tar xzf "$SRC/$tgz" -C "$B"
  done
  rm -rf "$A/FeynCalc" && cp -r "$B"/feyncalc-Release-10_2_1/FeynCalc "$A/FeynCalc"
  rm -rf "$A/amflow" && cp -r "$B"/amflow-2.0 "$A/amflow"
  tar xzf "$SRC/feynhelpers-2.0.0.tar.gz" -C "$B" && mkdir -p "$A/FeynCalc/AddOns" && rm -rf "$A/FeynCalc/AddOns/FeynHelpers" && cp -r "$B"/feynhelpers-Release-2_0_0 "$A/FeynCalc/AddOns/FeynHelpers"
  rm -rf "$A/PolyLogTools" && cp -r "$B"/plt-*/PolyLogTools "$A/PolyLogTools" 2>/dev/null || cp -r "$B"/plt-* "$A/PolyLogTools"
  echo "PROGRESS 4/5 wolfram packages unpacked"
  # Checks (each tool on its own test problem, FORM vs FeynCalc cross-check)
  export PATH=$T/bin:$T/form/bin:$PATH FERMATPATH=$T/Ferl7/fer64
  : > "$RES/check.log"
  # QGRAF: tree and one-loop gamma* q -> q g in a QCD+QED model
  Q=$B/qtest; mkdir -p "$Q" && cd "$Q"
  printf '%s\n' '[q, qbar, -]' '[g, g, +]' '[A, A, +]' '[gh, ghbar, -]' '[qbar, q, g]' '[qbar, q, A]' '[g, g, g]' '[g, g, g, g]' '[ghbar, gh, g]' > qcdqed.mod
  printf '%s\n' '<prologue>' '<diagram>' '#<diagram_index>' '<epilogue>' '<exit>' > count.sty
  for L in 0 1; do
    printf '%s\n' "output= 'out$L' ;" "style= 'count.sty' ;" "model= 'qcdqed.mod' ;" "in= A, q ;" "out= q, g ;" "loops= $L ;" "loop_momentum= l ;" "options= notadpole, onshell ;" > qgraf.dat
    qgraf > "qgraf$L.log" 2>&1 || true
    n=$(grep -c '^#' "out$L" 2>/dev/null || echo 0)
    echo "TOOL qgraf loops=$L diagrams=$n" >> "$RES/check.log"
    [ "$n" -gt 0 ] && echo "GATE qgraf_L$L PASS" >> "$RES/check.log" || echo "GATE qgraf_L$L FAIL" >> "$RES/check.log"
  done
  cp qgraf0.log "$RES/qgraf_test.log"
  # Kira: massless one-loop bubble family
  K=$B/ktest; mkdir -p "$K/config" && cd "$K"
  printf '%s\n' 'integralfamilies:' '  - name: "bub"' '    loop_momenta: [k]' '    top_level_sectors: [3]' '    propagators:' '      - ["k", 0]' '      - ["k-p", 0]' > config/integralfamilies.yaml
  printf '%s\n' 'kinematics:' '  incoming_momenta: [p]' '  kinematic_invariants:' '    - [s, 2]' '  scalarproduct_rules:' '    - [[p,p], s]' '  symbol_to_replace_by_one: s' > config/kinematics.yaml
  printf '%s\n' 'jobs:' '  - reduce_sectors:' '      reduce:' '        - {sectors: [3], r: 4, s: 1}' '      select_integrals:' '        select_mandatory_recursively:' '          - {sectors: [3], r: 4, s: 1}' '      run_initiate: true' '      run_triangular: true' '      run_back_substitution: true' > jobs.yaml
  if kira jobs.yaml > kira.log 2>&1; then echo "GATE kira_run PASS" >> "$RES/check.log"; else echo "GATE kira_run FAIL" >> "$RES/check.log"; fi
  m=$(find results -name masters -exec cat {} \; 2>/dev/null | grep -c . || true)
  echo "TOOL kira masters_lines=$m version=$(kira --version 2>&1 | head -1)" >> "$RES/check.log"
  cp kira.log "$RES/kira_test.log"
  rm -rf "$B"
  check
}

check() {  # Wolfram-side checks; rerunnable alone: bash common/s02_toolchain.sh check
  module load mathematica 2>/dev/null || true
  export PATH=$T/bin:$T/form/bin:$PATH FERMATPATH=$T/Ferl7/fer64
  export MATHEMATICA_USERBASE=$T/wolfram_userbase S02_TOOLS=$T S02_SRC=$SRC
  cd "$ROOT/common" && math -noprompt -script s02_toolchain_check.wls > "$RES/check_wolfram.log" 2>&1 || true
  cat "$RES/check.log" "$RES/check_wolfram.log" | grep -E "^GATE|^TOOL|^ALLCHECKS" || true
  if cat "$RES/check.log" "$RES/check_wolfram.log" | grep -q "^GATE .* FAIL" || ! grep -q "^ALLCHECKS PASS" "$RES/check_wolfram.log"; then echo "S02 FAILED"; exit 1; fi
  echo "PROGRESS 5/5 checks done"; echo DONE
}

"$1"

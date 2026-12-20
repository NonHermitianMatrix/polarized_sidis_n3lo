#!/bin/bash
# setup_workdir.sh <work directory>
#
# The scripts were written for one working directory on the Hoffman2 cluster
# (/u/scratch/r/rushil/detector_test, with sub-folders nnlo, as3_step0, nlo2).
# This script rebuilds that layout in <work directory>: every file of this repo
# that is listed in file_map.tsv is copied to <work directory>/detector_test/<original folder>/
# (scripts keep their new names, data files get back their original names), and the absolute paths inside the scripts are
# changed to point to <work directory> and to your own installs of the tools.
#
# Set these before running (the defaults are the paths used on the cluster):
#   TOOLS_DIR         folder with Kira, Fermat (Ferl7/fer64) and Ratracer
#   MATHEMATICA_APPS  folder that contains FeynCalc (Mathematica Applications)
#   FORM_BIN          the FORM executable
#   REFERENCE_DIR     polarized_SIDIS/ folder of the O(alpha_s^2) reference repo
#                     (only needed for pipeline_alpha_s2)
set -e
[ -n "$1" ] || { echo "usage: $0 <work directory>"; exit 1; }
REPO=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1"; W=$(cd "$1" && pwd)/detector_test
TOOLS_DIR=${TOOLS_DIR:-/u/home/r/rushil/polarized_sidis_n3lo/.tools}
MATHEMATICA_APPS=${MATHEMATICA_APPS:-/u/home/r/rushil/.Mathematica/Applications}
FORM_BIN=${FORM_BIN:-/u/home/r/rushil/feynfacet/local/tools/form-5.0.1-x86_64-linux/form}
REFERENCE_DIR=${REFERENCE_DIR:-/u/scratch/r/rushil/sidis_full/polarized_SIDIS}

grep -v '^#' "$REPO/file_map.tsv" | while IFS=$'\t' read -r orig new old kind; do
  # scripts keep their new names (they call each other by the new names);
  # data files get back their original names (the scripts read them under those names)
  if [ "$kind" = code ]; then dest="$W/$(dirname "$orig")/$(basename "$new")"; else dest="$W/$orig"; fi
  mkdir -p "$(dirname "$dest")"
  cp "$REPO/$new" "$dest"
  case "$dest" in
    *.wls|*.wl|*.sh|*.py|*.m)
      sed -i -e "s#/u/scratch/r/rushil/detector_test#$W#g" \
             -e "s#/u/home/r/rushil/polarized_sidis_n3lo/.tools#$TOOLS_DIR#g" \
             -e "s#/u/home/r/rushil/.Mathematica/Applications#$MATHEMATICA_APPS#g" \
             -e "s#/u/home/r/rushil/feynfacet/local/tools/form-5.0.1-x86_64-linux/form#$FORM_BIN#g" \
             -e "s#/u/scratch/r/rushil/sidis_full/polarized_SIDIS#$REFERENCE_DIR#g" "$dest" ;;
  esac
done
echo "work directory ready: $W"

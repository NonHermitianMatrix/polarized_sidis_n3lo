#!/bin/bash
# setup_workdir.sh <work directory>
#
# The scripts were written for one working directory with the sub-folders nnlo, as3_step0 and nlo2.
# This script rebuilds that layout in <work directory>/detector_test:
#   1. all original scripts of archive/original_scripts.tar.gz, under their original names;
#   2. every file of this repo that is listed in file_map.tsv (renamed scripts keep their new names,
#      data files get the names under which the scripts read them);
#   3. the placeholders /path/to/... and YOUR_... inside the scripts are replaced by your values.
#
# Set these before running; a value that is not set stays a placeholder:
#   TOOLS_DIR         folder with Kira (bin/kira), Fermat (Ferl7/fer64) and Ratracer
#   MATHEMATICA_APPS  folder that contains FeynCalc (Mathematica Applications)
#   FORM_BIN          the FORM executable
#   REFERENCE_DIR     polarized_SIDIS/ folder of the O(alpha_s^2) reference calculation (only needed for pipeline_alpha_s2)
#   SLURM_ACCOUNT_NAME, SLURM_PARTITION_NAME, SLURM_QOS_NAME
#                     if one of them is not set, the option is removed from all sbatch lines
set -e
[ -n "$1" ] || { echo "usage: $0 <work directory>"; exit 1; }
REPO=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1"; TOP=$(cd "$1" && pwd); W=$TOP/detector_test
[ -e "$W" ] && { echo "$W exists already; choose another folder"; exit 1; }
mkdir -p "$W"; tar xzf "$REPO/archive/original_scripts.tar.gz" -C "$W"

grep -v '^#' "$REPO/file_map.tsv" | while IFS=$'\t' read -r orig new old kind; do
  if [ "$kind" = code ]; then dest="$W/$(dirname "$orig")/$(basename "$new")"; else dest="$W/$orig"; fi
  mkdir -p "$(dirname "$dest")"; rm -f "$dest"; cp "$REPO/$new" "$dest"
done

# folders into which the scripts write
cd "$W/nnlo"
mkdir -p Kfam kf allch_e/logs keyval ctst asm_parts orient cl3 logs_x01/family_lists logs_x01/z/fin \
  logs_x01/{pt3,y01,y12e,y20,y24,y26,y30,y52,y85,y86,y124,y142,y147,y157,y185,gom,ev469,ev493,ev497,ev500,ev507}
[ -e logs_x01/z/rowsets.txt ] || [ ! -e rowsets.txt ] || cp rowsets.txt logs_x01/z/
cd "$REPO"

ED=(-e "s#/path/to/workdir#$TOP#g" -e "s#/path/to/project#$TOP#g")
[ -n "$TOOLS_DIR" ] && ED+=(-e "s#/path/to/tools#$TOOLS_DIR#g")
[ -n "$MATHEMATICA_APPS" ] && ED+=(-e "s#/path/to/MathematicaApplications#$MATHEMATICA_APPS#g")
[ -n "$FORM_BIN" ] && ED+=(-e "s#/path/to/form\b#$FORM_BIN#g")
[ -n "$REFERENCE_DIR" ] && ED+=(-e "s#/path/to/polarized_SIDIS#$REFERENCE_DIR#g")
opt() {  # option letter, long name, placeholder, value
  if [ -n "$4" ]; then ED+=(-e "s/$3/$4/g")
  else ED+=(-e "/^#SBATCH  *\(-$1\|--$2\)[ =]*$3 *$/d" -e "s/\(-$1\|--$2\)[ =]*$3//g"); fi
}
opt A account YOUR_ACCOUNT "$SLURM_ACCOUNT_NAME"
opt p partition YOUR_PARTITION "$SLURM_PARTITION_NAME"
opt q qos YOUR_QOS "$SLURM_QOS_NAME"
find "$W" -type f \( -name '*.wls' -o -name '*.wl' -o -name '*.sh' -o -name '*.py' -o -name '*.m' -o -name '*.c' \) -size -2M -print0 |
  xargs -0 grep -lZ '/path/to/\|YOUR_' | xargs -0 sed -i "${ED[@]}"
echo "work directory ready: $W ($(find "$W" -type f | wc -l) files)"

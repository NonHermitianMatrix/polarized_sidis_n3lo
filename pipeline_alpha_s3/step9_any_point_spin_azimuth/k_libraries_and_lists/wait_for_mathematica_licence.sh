# wait_for_mathematica_licence.sh: Loaded by the other scripts: every Mathematica call waits for a free licence.
# wait_for_mathematica_licence.sh (2026-12-23): source this in the shell that calls sbatch.  The exported function goes into the job environment and makes every
# WolframKernel call of the job wait for a licence (kernel exit 61 within 30 s = the site-wide 1000-process limit) instead of failing.
# WK_WAIT = base waiting time in seconds between tries (default 30; raw workers use 300 so that chain jobs get freed licences first).
WolframKernel() { local rc t0; while :; do t0=$SECONDS; command WolframKernel "$@"; rc=$?; if [ $rc -ne 61 ] || [ $((SECONDS - t0)) -gt 30 ]; then return $rc; fi; sleep $(( ${WK_WAIT:-30} + RANDOM % ${WK_WAIT:-30} )); done; }
export -f WolframKernel

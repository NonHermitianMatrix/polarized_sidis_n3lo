#!/bin/bash
# s05 step A: QGRAF diagrams with propagator momenta for the representative (3,2) RR and RV processes.
T=/u/home/r/rushil/polarized_sidis_n3lo; Q=$T/.tools/bin/qgraf; OUT=$T/common/s05_result
mkdir -p "$OUT"; W=$(mktemp -d /u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_qgraf.XXXX); cd "$W"
cat > m.mod <<'M'
% hadron-side QCD+QED, quark flavours q and Q
[ integer v_functions :: gs, ge ]
[ q, qbar, - ]
[ Q, Qbar, - ]
[ g, g, + ]
[ A, A, + ]
[ gh, ghbar, - ]
[ qbar, q, A ; gs= 0, ge= 1 ]
[ Qbar, Q, A ; gs= 0, ge= 1 ]
[ qbar, q, g ; gs= 1, ge= 0 ]
[ Qbar, Q, g ; gs= 1, ge= 0 ]
[ g, g, g ; gs= 1, ge= 0 ]
[ g, g, g, g ; gs= 2, ge= 0 ]
[ ghbar, gh, g ; gs= 1, ge= 0 ]
M
printf '%s\n' '<prologue>' '<diagram>' 'D <diagram_index>' '<propagator_loop>P <field> <momentum>' '<end>' 'E' '<epilogue>' '<exit>' > p.sty
run() { # name, out-list, loops, gs
  printf '%s\n' "output= '$1.txt' ;" "style= 'p.sty' ;" "model= 'm.mod' ;" "in= A[q], q[p] ;" "out= $2 ;" \
    "loops= $3 ;" "loop_momentum= l ;" "options= onshell, notadpole, nosnail ;" "true= vsum[ gs, $4, $4 ] ;" "true= vsum[ ge, 1, 1 ] ;" > qgraf.dat
  $Q > "$1.log" 2>&1 || { echo "QGRAF FAILED $1"; cat "$1.log"; exit 1; }
  cp "$1.txt" "$OUT/diagrams_$1.txt"; echo "TOOL $1 diagrams=$(grep -c '^D ' $1.txt)"
}
run RR_ggg   "q[k1], g[r1], g[r2], g[r3]"       0 3
run RR_QQg   "q[k1], Q[r1], Qbar[r2], g[r3]"     0 3
run RR_qqg   "q[k1], q[r1], qbar[r2], g[r3]"     0 3
run RV_gg    "q[k1], g[r1], g[r2]"              1 4
run RV_QQ    "q[k1], Q[r1], Qbar[r2]"           1 4
run RV_qq    "q[k1], q[r1], qbar[r2]"           1 4
run T_gg     "q[k1], g[r1], g[r2]"              0 2
run T_QQ     "q[k1], Q[r1], Qbar[r2]"           0 2
run T_qq     "q[k1], q[r1], qbar[r2]"           0 2
cd /; rm -rf "$W"; echo "PROGRESS A done"

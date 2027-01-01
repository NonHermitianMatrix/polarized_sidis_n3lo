(* electroweak_couplings.m: Couplings of photon, Z and W. *)
(* electroweak_couplings.m (2026-12-28): photon, Z and W exchange from the vector-current blocks.  Massless quarks, vertex  v gamma^mu - a gamma^mu gamma5.
   A block B[hp, hk] has hp, hk = 0 (unpolarized) or 1 (helicity) for the incoming and the detected parton; hp + hk even: symmetric photon tensor, list {G, PP, PK, KK};
   odd: antisymmetric tensor, list {EP, EK}.  gamma5 on a quark line = the helicity of that line, so an axial vertex flips the bit of the line it sits on.
   An observable is {hp, hk, tau}, tau = 0 symmetric, 1 antisymmetric tensor.  For a pair of bosons {b1, b2}, pr[x, y] = x1 y2 + x2 y1 (b1 != b2), x y (b1 = b2):
     same line, both currents:   s = pr[v, v] + pr[a, a]  with B[hp, hk],     -i,  i = 2 pr[v, a] (b1 = b2: 2 v a),  with the bit of the line flipped;
     lines p and k, one each:    v v' B[hp, hk] + eta a a' B[hp+1, hk+1] - a v' B[hp+1, hk] - eta v a' B[hp, hk+1];
     closed loop f and line q:   v_f v_q B[hp, hk] - v_f a_q B[line flipped];   a single axial vertex on a closed loop: Sum_f a_f = 0 over complete doublets, left out;
     both on a closed loop:      s_f B[hp, hk] - i_f W[hp, hk], W the vector-axial loop blocks (z8_raw; colour d_abc^2);  zero for gg (charge conjugation).
   eta = -1 for a detected antiquark (its helicity is minus the chirality).  Incoming antiquark: all a -> -a with all partons conjugated.
   p and k on one line (X): only hp + hk matters, X[0] = UU, X[1] = EI; helicity of a detected antiquark: factor -1.  Needs the standard MSbar scheme (anticommuting gamma5).
   Classes: qq = X0 + cm1 X1 + cm2 X2 + (q -> q' at equal flavour), loops weighted (1 + cm1), (1 + cm2), so the open line alone is X0 - X1 - X2.
   W: v = a = 1 per |V|^2, i.e. s = 2, i = 2; one photon on each side of k: flavour changes; both on one side (S): flavour of p kept, sum over the partner flavours. *)
c0[e_] := e /. {cm1 -> 0, cm2 -> 0}; c1[e_] := Coefficient[e, cm1] /. cm2 -> 0; c2[e_] := Coefficient[e, cm2] /. cm1 -> 0;
pk[b_] := c0[b] - c1[b] - c2[b];
bit[n_] := Mod[n, 2];
(* B[ch][{hp, hk}] block lists; W[ch][{hp, hk, tau}] loop blocks; both return lists of the length of tau, or 0 *)
ok[hp_, hk_, tau_] := bit[hp + hk] === tau;
bl[ch_, hp_, hk_, tau_] := If[ok[hp, hk, tau], B[ch][{bit[hp], bit[hk]}], 0];
(* couplings of the pair: cp = <|"v" -> {b1 -> <|f -> v|>, ..}|>: v[b, f], a[b, f] set by the user of the library *)
pr[x_, f_, y_, g_][{b1_, b2_}] := If[b1 === b2, x[b1, f] y[b1, g], x[b1, f] y[b2, g] + x[b2, f] y[b1, g]];
sC[f_][bb_] := pr[vC, f, vC, f][bb] + pr[aC, f, aC, f][bb];
iC[f_][bb_] := pr[vC, f, aC, f][bb] + pr[aC, f, vC, f][bb];
flv = {"u", "d", "s", "c", "b"};
sumf[g_] := Total[g /@ flv];
(* one line X (p and k on it), eta: detected quark 1, antiquark -1 *)
xx[ch_, part_, hp_, hk_, tau_, eta_] := eta^hk part[X[ch][tau]];   (* the bit condition is applied by the caller *)
ewX[ch_, q_, eta_, {hp_, hk_, tau_}, bb_] := With[{od = bit[hp + hk + tau]},
   If[od === 0, sC[q][bb] xx[ch, pk, hp, hk, tau, eta] + sumf[pr[vC, q, vC, #][bb] &] xx[ch, c1, hp, hk, tau, eta] + sumf[sC[#][bb] &] xx[ch, c2, hp, hk, tau, eta],
    -iC[q][bb] xx[ch, pk, hp, hk, tau, eta] - sumf[pr[aC, q, vC, #][bb] &] xx[ch, c1, hp, hk, tau, eta] - eta^hk sumf[iC[#][bb] &] WB[ch, bit[hp + hk], 0, tau]]];
(* two lines, q -> q2 *)
ewP[ch_, q_, q2_, eta_, {hp_, hk_, tau_}, bb_] := (      (* the parentheses keep the four lines one expression *)
   sC[q][bb] c0[bl[ch, hp, hk, tau]] - iC[q][bb] c0[bl[ch, hp + 1, hk, tau]] + sC[q2][bb] c2[bl[ch, hp, hk, tau]] - eta iC[q2][bb] c2[bl[ch, hp, hk + 1, tau]]
    + pr[vC, q, vC, q2][bb] c1[bl[ch, hp, hk, tau]] + eta pr[aC, q, aC, q2][bb] c1[bl[ch, hp + 1, hk + 1, tau]]
    - pr[aC, q, vC, q2][bb] c1[bl[ch, hp + 1, hk, tau]] - eta pr[vC, q, aC, q2][bb] c1[bl[ch, hp, hk + 1, tau]]);
(* one quark line and gluons: lp = {1, 0} (q -> g), {0, 1} (g -> q or qbar) *)
ewG[ch_, q_, lp_, eta_, {hp_, hk_, tau_}, bb_] := With[{b = bl[ch, hp, hk, tau], f = bl[ch, hp + lp[[1]], hk + lp[[2]], tau]},
   sC[q][bb] pk[b] - eta iC[q][bb] pk[f] + sumf[pr[vC, q, vC, #][bb] &] c1[b] - eta sumf[pr[aC, q, vC, #][bb] &] c1[f] + sumf[sC[#][bb] &] c2[b] - If[ok[hp + 1, hk, tau], sumf[iC[#][bb] &] WB[ch, hp, hk, tau], 0]];
ewNC["qq", q_, ob_, bb_] := ewX["qq", q, 1, ob, bb] + ewP["qp", q, q, 1, ob, bb];
ewNC["qqbar", q_, ob_, bb_] := ewX["qqbar", q, -1, ob, bb] + ewP["qpb", q, q, -1, ob, bb];
ewNC["qp", {q_, q2_}, ob_, bb_] := ewP["qp", q, q2, 1, ob, bb];
ewNC["qpb", {q_, q2_}, ob_, bb_] := ewP["qpb", q, q2, -1, ob, bb];
ewNC["qg", q_, ob_, bb_] := ewG["qg", q, {1, 0}, 1, ob, bb];
ewNC["gq", q_, ob_, bb_] := ewG["gq", q, {0, 1}, 1, ob, bb];
ewNC["gqbar", q_, ob_, bb_] := ewG["gq", q, {0, 1}, -1, ob, bb];
(* gg = (1 + cm2) A + (1 + cm1)^2 B: A has both bosons on one closed loop, B one boson on each of two loops: Sum_f v_f per loop; the axial part per loop, Sum_f a_f, vanishes over complete doublets *)
c11[e_] := Coefficient[e, cm1, 2];
prV[{b1_, b2_}] := If[b1 === b2, 1, 2] sumf[vC[b1, #] &] sumf[vC[b2, #] &];
ewNC["gg", ob_, bb_] := With[{b = bl["gg", ob[[1]], ob[[2]], ob[[3]]]}, sumf[sC[#][bb] &] c2[b] + prV[bb] c11[b]];
(* W exchange: up = {u, c}, down = {d, s, b}; ckm2[u, d] = |V|^2.  W2[q, q2]: the two flavours of one line; wt[q] = sum over the partners of q *)
wt[q_] := Total[ckm2[q, #] & /@ If[MemberQ[{"u", "c"}, q], {"d", "s", "b"}, {"u", "c"}]];
wVA[hp_, hk_, tau_] := If[ok[hp, hk, tau], 2, -2];
wAll := Total[wt /@ {"u", "c"}];
(* both W on a closed loop (one loop per pair up, down; the open line keeps its flavour): 2 wAll times the one-flavour loop, vector-axial part with W-blocks; b2 = c2 part of the block *)
wLp[b2_, w_] := 2 wAll (b2 - w);
ewW["qq change", {q_, q2_}, {hp_, hk_, tau_}] := ckm2[q, q2] wVA[hp, hk, tau] (pk[X["qq"][tau]] - S["qqS"][tau]);
ewW["qq same", q_, {hp_, hk_, tau_}] := wt[q] wVA[hp, hk, tau] S["qqS"][tau] + If[ok[hp, hk, tau], wLp[c2[X["qq"][tau]], 0], wLp[0, WB["qq", bit[hp + hk], 0, tau]]];
ewW["qqbar change", {q_, q2_}, {hp_, hk_, tau_}] := (-1)^hk ckm2[q, q2] wVA[hp, hk, tau] (c0[X["qqbar"][tau]] - S["qbS"][tau]);
ewW["qqbar same", q_, {hp_, hk_, tau_}] := (-1)^hk wt[q] wVA[hp, hk, tau] S["qbS"][tau];
ewW["pair on p", ch_, q_, {hp_, hk_, tau_}] := 2 wt[q] c0[bl[ch, hp, hk, tau] - bl[ch, hp + 1, hk, tau]];                    (* any detected flavour *)
ewW["pair on k", ch_, q2_, {hp_, hk_, tau_}] := 2 wt[q2] c2[bl[ch, hp, hk, tau] - If[ch === "qpb", -1, 1] bl[ch, hp, hk + 1, tau]];  (* q2 = detected flavour *)
ewW["qg", q_, {hp_, hk_, tau_}] := 2 wt[q] pk[bl["qg", hp, hk, tau] - bl["qg", hp + 1, hk, tau]] + wLp[c2[bl["qg", hp, hk, tau]], If[ok[hp + 1, hk, tau], WB["qg", hp, hk, tau], 0]];
ewW["gq", q2_, eta_, {hp_, hk_, tau_}] := 2 wt[q2] pk[bl["gq", hp, hk, tau] - eta bl["gq", hp, hk + 1, tau]] + wLp[c2[bl["gq", hp, hk, tau]], If[ok[hp + 1, hk, tau], WB["gq", hp, hk, tau], 0]];
ewW["gg", {hp_, hk_, tau_}] := 2 wAll c2[bl["gg", hp, hk, tau]];   (* one W on each of two loops: not possible, a W changes the flavour *)

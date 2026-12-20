(* library_angular_integrals.wl (2026-12-04): angular library for the O(as^2) double-real integrals at fixed s23, no cut masters.
   P rest frame, k2 = (sqrt(s23)/2)(1, n), k3 = (sqrt(s23)/2)(1, -n), n on S^(2-2eps).  With x = k1^.n, y = p^.n:
     X1 = 1 - x, X2 = 1 + x, Y1 = 1 - y, Y2 = 1 + y,
     a12 = Pk X1, s - s23 - a12 = Pk X2, -u3 = Pp Y2, s23 - t + u3 = Pp Y1,
     d5 = Q^2 + s + u3 - a12 = Q^2 + s23 + Pk X2 - Pp Y2,   d6 = a12 + Q^2 + t - u3 = Q^2 + s23 + Pk X1 - Pp Y1,
   k1^.p^ = cos chi = 1 - 2 zeta.  All integrals are <f> = Int dOmega_(2-2eps) f / Omega_(-2eps). *)
Pk = (s - s23)/2; Pp = (s23 - t)/2; sig = Q^2 + s - s23 + t;
zeta = sig s23/((s - s23) (s23 - t));
AA = Q^2 + (s + t)/2;                                  (* d5 + d6 = 2 AA; AA^2 - Lam^2/4 = Q^2 sig *)
(* d_c = kappa + alpha X_a + beta Y_b *)
rel[c_, a_, b_] := If[c == 5,
   {Q^2 + s23 + If[a == 1, 2 Pk, 0] - If[b == 1, 2 Pp, 0], If[a == 2, Pk, -Pk], If[b == 2, -Pp, Pp]},
   {Q^2 + s23 + If[a == 2, 2 Pk, 0] - If[b == 2, 2 Pp, 0], If[a == 1, Pk, -Pk], If[b == 1, -Pp, Pp]}];
(* partial fractions on exponent vectors {X1, X2, Y1, Y2, d5, d6}: three affine functions of the 2-vector n_par are
   linearly dependent, so every term ends with at most one X, one Y, one d, and at most two of them in the denominator.
   Output: vn[a, p, b, q] = X_a^p Y_b^q;  ms[u, p, c, k] = U_u^p d_c^(-k) (u = 1..4 for X1, X2, Y1, Y2; k >= 1). *)
inc[ex_, pos_, n_ : 1] := ReplacePart[ex, pos -> ex[[pos]] + n];
rd[ex_List] := rd[ex] = Module[{a1, a2, b1, b2, e5, e6, c, xa, yb, k, al, be},
    {a1, a2, b1, b2, e5, e6} = ex;
    Collect[Which[
      a1 < 0 && a2 < 0, (rd[inc[ex, 1]] + rd[inc[ex, 2]])/2,
      b1 < 0 && b2 < 0, (rd[inc[ex, 3]] + rd[inc[ex, 4]])/2,
      e5 < 0 && e6 < 0, (rd[inc[ex, 5]] + rd[inc[ex, 6]])/(2 AA),
      a1 > 0, 2 rd[inc[ex, 1, -1]] - rd[inc[inc[ex, 1, -1], 2]],
      a2 > 0 && a1 < 0, 2 rd[inc[ex, 2, -1]] - rd[inc[inc[ex, 2, -1], 1]],
      b1 > 0, 2 rd[inc[ex, 3, -1]] - rd[inc[inc[ex, 3, -1], 4]],
      b2 > 0 && b1 < 0, 2 rd[inc[ex, 4, -1]] - rd[inc[inc[ex, 4, -1], 3]],
      e5 == 0 && e6 == 0, vn[If[a1 < 0, 1, 2], If[a1 < 0, a1, a2], If[b1 < 0, 1, 2], If[b1 < 0, b1, b2]],
      True, c = If[e5 < 0, 5, 6];
      xa = Which[a1 < 0, 1, a2 < 0, 2, True, 0]; yb = Which[b1 < 0, 1, b2 < 0, 2, True, 0];
      Which[
       xa > 0 && yb > 0, {k, al, be} = rel[c, xa, yb];
       (rd[inc[ex, c]] - al rd[inc[ex, xa]] - be rd[inc[ex, 2 + yb]])/k,
       xa > 0 && b2 > 0, {k, al, be} = rel[c, xa, 2];
       (rd[inc[inc[ex, c], 4, -1]] - k rd[inc[ex, 4, -1]] - al rd[inc[inc[ex, xa], 4, -1]])/be,
       xa > 0, ms[xa, ex[[xa]], c, -ex[[c]]],
       yb > 0 && a2 > 0, {k, al, be} = rel[c, 2, yb];
       (rd[inc[inc[ex, c], 2, -1]] - k rd[inc[ex, 2, -1]] - be rd[inc[inc[ex, 2 + yb], 2, -1]])/al,
       yb > 0, ms[2 + yb, ex[[2 + yb]], c, -ex[[c]]],
       b2 > 0, {k, al, be} = rel[c, 2, 2];
       (rd[inc[inc[ex, c], 4, -1]] - k rd[inc[ex, 4, -1]] - al rd[inc[inc[ex, 2], 4, -1]])/be,
       True, ms[2, a2, c, -ex[[c]]]]], _vn | _ms, Together]];   (* coefficients combined at every level: deep recursions stay small *)
(* monomial a12^a u3^b i1^c1 ... i6^c6 -> prefactor and exponent vector *)
monoRed[m_] := Module[{a, b, c}, {a, b} = Exponent[m, {a12, u3}]; c = Exponent[m, {i1, i2, i3, i4, i5, i6}];
   Pk^(a - c[[1]] - c[[2]]) (-Pp)^b Pp^(-c[[3]] - c[[4]]) rd[{a - c[[1]], -c[[2]], -c[[4]], b - c[[3]], -c[[5]], -c[[6]]}]];
(* massless-massless: van Neerven,  <(1 - u1.n)^-j (1 - u2.n)^-k> = 2 Pi Gamma(1-2eps)/Gamma(1-eps)^2 2^(-j-k) B(1-eps-j, 1-eps-k) 2F1(j, k; 1-eps; z),
   z = (1 + u1.u2)/2.  Same-side pairs (X1,Y1), (X2,Y2): z = 1 - zeta; opposite pairs: z = zeta. *)
gpre[j_, k_] := 2 Pi Gamma[1 - 2 eps]/Gamma[1 - eps]^2 2^(-j - k) Gamma[1 - eps - j] Gamma[1 - eps - k]/Gamma[2 - 2 eps - j - k];
poly[a_, b_, c_, z_, nmax_] := Sum[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!) z^n, {n, 0, nmax}];
(* valid through relative O(eps): for j, k >= 1 the terms n >= max(j,k) of 2F1(1-eps-j, 1-eps-k; 1-eps; z) are O(eps^2) *)
VNord[j_, k_, z_] := gpre[j, k] If[j <= 0 || k <= 0, poly[j, k, 1 - eps, z, Min[Select[{-j, -k}, # >= 0 &]]],
    (1 - z)^(1 - eps - j - k) poly[1 - eps - j, 1 - eps - k, 1 - eps, z, Max[j, k] - 1]];
vnOrd[a_, p_, b_, q_] := VNord[-p, -q, If[a == b, 1 - zeta, zeta]];
(* single-massive: I[j1, j2] = <(1 - u.n)^-j1 (1 - v.n)^-j2>, v11 = 0, v22 = 1 - v^2, v12 = 1 - u.v; angular IBP relations
   (Haug-Wunder eqs. (89), (90) with the third index zero) solved for the masters I00 = I[0,0], I01 = I[0,1], I11 = I[1,1]. *)
gr[x_, j_] := If[j >= 0, 1/Pochhammer[x - j, j], Pochhammer[x, -j]];                (* Gamma(x - j)/Gamma(x) *)
r0[j_] := 2^(-j) gr[1 - eps, j]/gr[2 - 2 eps, j];                                   (* I[j,0]/I[0,0] *)
buildIBP[jmin_, jmax_ : 2, kmax_ : 2] := Module[{d = 4 - 2 eps, II, e1, e2, e3, eqs, unk, sol, tg},
   II[j_, 0] := r0[j] I00; II[0, 1] = I01; II[1, 1] = I11;
   e1[j1_, j2_] := (-d + j1 + j2 + 2) II[j1 - 1, j2] + (d - 2 j1 - j2 - 2) II[j1, j2] + j2 v12 II[j1, j2 + 1] - j2 II[j1 - 1, j2 + 1];
   e2[j1_, j2_] := (-d + j1 + j2 + 2) II[j1, j2 - 1] + (d - 2 j2 - j1 - 2) II[j1, j2] + j1 v12 II[j1 + 1, j2] + j2 v22 II[j1, j2 + 1] - j1 II[j1 + 1, j2 - 1];
   e3[j1_, j2_] := j2 (v22 - 1) II[j1 - 1, j2 + 1] + (j1 - j2) (v12 - 1) II[j1, j2] + j2 (v12 - v22) II[j1, j2 + 1] + j1 II[j1 + 1, j2 - 1] - j1 v12 II[j1 + 1, j2];
   eqs = Flatten[Table[{e1[j1, j2], e2[j1, j2], e3[j1, j2]}, {j1, jmin - 1, jmax}, {j2, 1, kmax}]];
   unk = SortBy[Union[Cases[eqs, _II, Infinity]], {-#[[2]], -Abs[#[[1]]]} &];
   sol = Quiet[Solve[Thread[eqs == 0], unk], Solve::svars];
   If[Length[sol] =!= 1, Print["IBP solve failed"]; Abort[]];
   tg = Flatten[Table[{j1, j2}, {j1, jmin, jmax}, {j2, 1, kmax}], 1];
   ibp = Association[# -> Collect[II @@ # /. First[sol], {I00, I01, I11}, Factor] & /@ tg];
   If[! FreeQ[Values[ibp], II], Print["IBP reduction incomplete: ", Select[Normal[ibp], ! FreeQ[#, II] &][[All, 1]]]; Abort[]];
   ibp];
(* d_c at the zero of U_u, i.e. A v12 *)
dAt[c_, u_] := Module[{a = If[u <= 2, u, u - 2], k, al, be}, {k, al, be} = rel[c, a, a]; k + 2 zeta If[u <= 2, be, al]];
(* masters through eps^0; Lam = Sqrt[(s+t)^2 + 4 Q^2 s23] kept as a symbol *)
mastersOrd[c_, u_] := {I00 -> 2 Pi/(1 - 2 eps), I01 -> 2 Pi AA/Lam Log[(2 AA + Lam)/(2 AA - Lam)],
   I11 -> Pi AA/dAt[c, u] (-1/eps + Log[dAt[c, u]^2/(Q^2 sig)])};
msOrd[u_, p_, c_, k_] := AA^(-k) (ibp[{-p, k}] /. {v22 -> Q^2 sig/AA^2, v12 -> dAt[c, u]/AA} /. mastersOrd[c, u]);
(* measure: Ordinary = prefE Sum_m c_m <M_m> *)
prefE = (1/8) (s23/4)^-eps 2 Pi^(1/2 - eps)/Gamma[1/2 - eps];

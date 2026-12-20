(* n03_test (2026-12-04): the library formulas against the verified disk-residue integration (d04v) on single monomials, one point. *)
$HistoryLength = 0; Get["/u/scratch/r/rushil/detector_test/nlo2/library_angular_integrals.wl"];
pt = {Q -> 1, s -> 7/3, s23 -> 1/9, t -> -5/3};
tests = {1, a12^2 u3^3, i1, i1^2 u3^2, i4^2 a12^3, i1 i4, i1^2 i4^2, i2 i3 a12 u3^2, i1 i3, i2^2 i4 u3^3, i1 i2 i3 i4, i1^2 i2 i3^2 i4^2 a12 u3,
   i5, i5^2 a12^2 u3, i6 u3^3, i5 i6 a12, i2 i5, i2^2 i5 u3, i4 i6^2 a12^2, i4^2 i5^2, i2 i4 i5, i2 i4 i6 u3 a12, i2^2 i4^2 i5^2 i6^2, i1 i6, i3 i5 a12^2};
back = {i1 -> 1/a12, i2 -> 1/(s - s23 - a12), i3 -> -1/u3, i4 -> 1/(s23 - t + u3), i5 -> 1/(Q^2 + s + u3 - a12), i6 -> 1/(a12 + Q^2 + t - u3)};
reds = monoRed /@ tests;
jmin = Min[Cases[reds, ms[_, p_, _, _] :> -p, Infinity], 0];
t0 = AbsoluteTime[]; buildIBP[jmin]; Print["IBP table for j1 >= ", jmin, " built in ", Round[AbsoluteTime[] - t0], " s"];
Print["coefficients of I01, I11 finite at eps = 0: ", And @@ ((Denominator[Together[Coefficient[#, I01]]] /. eps -> 0) =!= 0 && (Denominator[Together[Coefficient[#, I11]]] /. eps -> 0) =!= 0 & /@ Values[ibp])];
Print["I[0,2] = ", ibp[{0, 2}], "   I[2,1] = ", ibp[{2, 1}], "   I[-1,1] = ", ibp[{-1, 1}]];
lamv = Sqrt[(s + t)^2 + 4 Q^2 s23] /. pt;
mine[r_] := Module[{e = r /. {vn[a_, p_, b_, q_] :> vnOrd[a, p, b, q], ms[u_, p_, c_, k_] :> msOrd[u, p, c, k]} /. Lam -> lamv /. pt},
   e = Expand[Normal[Series[(prefE /. pt) e, {eps, 0, 0}]]]; N[{Coefficient[e, eps, -1], Coefficient[e, eps, 0]}, 30]];
(* reference: disk + residues + radial, as in d04v *)
rs = Sqrt[s23] /. pt; Ppn = Pp /. pt; Pkn = Pk /. pt; pk = sig/2 /. pt; Ep = Ppn/rs; Ek = Pkn/rs; kx = (Ek Ep - pk)/Ep; ky = Sqrt[Ek^2 - kx^2];
a12n = rs (Ek - kx nx - ky ny); u3n = -((s23 - t) /. pt) + rs Ep (1 - nx);
pref = (prefE /. pt) (1/2);
angular[g_] := Module[{h = Together[(g /. {nx -> (z + (1 - v^2)/z)/2, ny -> (z - (1 - v^2)/z)/(2 I)})/(I z)], roots, inside},
   roots = DeleteDuplicates[z /. Solve[Denominator[h] == 0, z]];
   inside = Select[roots, Abs[N[# /. v -> 3/5, 30]] < 4/5 &];
   Together[2 Pi I Total[Residue[h, {z, #}] & /@ inside]]];
Needs["NumericalDifferentialEquationAnalysis`"];
glw = NumericalDifferentialEquationAnalysis`GaussianQuadratureWeights[40, 9/10, 1, 120];
radial[Gk_] := Module[{ser, sing, ex, rem},
   sing = Table[{m, SeriesCoefficient[Gk, {v, 0, m}]}, {m, -8, -1}];
   ex = Total[2 #[[2]]/(#[[1]] + 1 - 2 eps) & /@ sing];
   rem = 2 NIntegrate[Evaluate[Gk - Total[#[[2]] v^#[[1]] & /@ sing]], {v, 0, 9/10}, WorkingPrecision -> 50, PrecisionGoal -> 25, MaxRecursion -> 20] +
     2 Total[#[[2]] N[(Gk - Total[#[[2]] v^#[[1]] & /@ sing]) /. v -> #[[1]], 40] & /@ glw];
   ex + rem];
ref[m_] := Module[{f = m /. back /. pt /. {a12 -> a12n, u3 -> u3n}, e},
   e = Expand[Normal[Series[pref radial[angular[Together[f]]], {eps, 0, 0}]]]; N[{Coefficient[e, eps, -1], Coefficient[e, eps, 0]}, 30]];
Do[Module[{a = mine[reds[[i]]], b = Chop[ref[tests[[i]]], 10^-25]},
   Print[tests[[i]], "  lib ", N[a, 12], "  disk ", N[b, 12], "  dev ", N[Max[Abs[a - b]]/Max[Abs[b], 10^-30], 3]]], {i, Length[tests]}];

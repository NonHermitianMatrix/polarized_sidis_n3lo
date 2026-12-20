(* transport_coefficients_numerical.m (= x187_hjnum.m with local solver variables; Psi(0) evaluated by hjVal (it contains G1 words for the v chain); precision 20 digits as in the driver) (2026-12-13, notes item 226): numerical values of the transport coefficients HJ of x186_holo.m.
   hjNum[def, poles, Kn] -> Association {s, component, n} -> value, n = 0..Kn, for the chain and twist of def (= hoDefs[hid]).
     F_0 = Psi0_0;  F_n' = Sum_(sigma != 0) Nt_sigma F_(n-1)/(t - sigma) + N_0 (F_(n-1) - Psi0_(n-1))/t   (N_0 Psi0 = 0),
     G_N = Sum_j (al log t)^j/j! F_(N-j)   (eps^N coefficient of t^(al eps) F),
     HJ[s, N] = Int_0^1 G_N/(t - s) dt  (s != 0),   HJ[0, N] = Int_0^1 (G_N - G_N[F -> Psi0])/t dt.
   One linear ODE system of size dim Kn + dim (Kn + 1) #poles on [10^-32, 1 - 10^-32] (integrable logarithms at both ends). *)
hjNum[def_, poles_List, Kn_Integer] := Module[{wp = 40, lets, d, al, psi, Nt, n0, ls, np = Length[poles], rhs, y0, yend, ta = 10^-32, tb = 1 - 10^-32, pl, res, tv, yy},
   al = def["al"]; lets = def["lets"]; d = Length[First[Values[def["Nt"]]]];
   psi = Table[N[Map[hjVal[Coefficient[#, eps, n]] &, def["psi0"]], wp], {n, 0, Kn}];
   Nt = N[Map[def["Nt"][#] &, DeleteCases[lets, 0]], wp]; ls = N[DeleteCases[lets, 0], wp];
   n0 = N[Lookup[def["Nt"], Key[0], ConstantArray[0, {d, d}]], wp]; pl = N[poles, wp];
   rhs[t_?NumericQ, y_?VectorQ] := Module[{Fs, lt = Log[t], pw, G, G0, dF, dA},
     Fs = Prepend[Partition[y[[1 ;; d Kn]], d], psi[[1]]];
     dF = Table[Sum[(Nt[[i]] . Fs[[n]])/(t - ls[[i]]), {i, Length[ls]}] + (n0 . (Fs[[n]] - psi[[n]]))/t, {n, 1, Kn}];
     pw = Table[If[j == 0, 1, (al lt)^j/j!], {j, 0, Kn}];
     G = Table[Sum[pw[[j + 1]] Fs[[nn - j + 1]], {j, 0, nn}], {nn, 0, Kn}];
     G0 = Table[Sum[pw[[j + 1]] psi[[nn - j + 1]], {j, 0, nn}], {nn, 0, Kn}];
     dA = Table[If[poles[[p]] === 0, (G[[nn + 1]] - G0[[nn + 1]])/t, G[[nn + 1]]/(t - pl[[p]])], {p, np}, {nn, 0, Kn}];
     Flatten[{dF, dA}]];
   y0 = N[Join[Flatten[psi[[2 ;; Kn + 1]]], ConstantArray[0, d (Kn + 1) np]], wp];
   yend = NDSolveValue[{yy'[tv] == rhs[tv, yy[tv]], yy[ta] == y0}, yy[tb], {tv, ta, tb}, WorkingPrecision -> wp, PrecisionGoal -> 20, AccuracyGoal -> 22,
     MaxSteps -> 10^7, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   res = Partition[Partition[yend[[d Kn + 1 ;;]], d], Kn + 1];        (* res[[p, n + 1, q]] *)
   Association[Flatten[Table[{poles[[p]], q, n} -> res[[p, n + 1, q]], {p, np}, {n, 0, Kn}, {q, d}]]]];
hjVal[e_] := If[FreeQ[e, G1], e, gValue[hoFixW[e]]];

(* fast_region_right_hand_side.m (2026-12-08): specRhsF of x110q with the eps-series assembled order by order.  Same result, same term types.
   The term integral comes as words per eps order (es[[j]] = coefficient of eps^(j + off), off = -5 mf, -3 t3 and Euler, -1 2f).
   x110q ran Series on prefactor x (whole word sum): for a three-mass triangle row of F92 (25000 words at eps^5) that took > 15 min
   against 75 s for t3Series itself.  Here only the prefactor nrm tm[[1]] is expanded; the product is the convolution of its eps
   coefficients with the word associations (linear in the number of words).  Load after the DownValues copy specRhs -> specRhsF. *)
fastConv[pre_, es_List, off_Integer, K_Integer, rep_] := Module[{jn, imin, lo, ps, out = 0},
   If[pre === 0, Return[0, Module]];
   jn = Select[Range[Length[es]], Length[es[[#]]] > 0 &];
   If[jn === {}, Return[0, Module]];
   imin = First[jn] + off; lo = lowOrdS[pre];
   If[lo + imin > K, Return[0, Module]];
   ps = With[{s = Series[pre, {eps, 0, K - imin}]}, Select[Table[{n, SeriesCoefficient[s, n]}, {n, lo, K - imin}], #[[2]] =!= 0 &]];
   Do[Module[{acc = <||>},
      Do[With[{j = n - p[[1]] - off}, If[1 <= j <= Length[es] && Length[es[[j]]] > 0, acc = Merge[{acc, (p[[2]] #) & /@ es[[j]]}, Total]]], {p, ps}];
      out += eps^n Total[KeyValueMap[Expand[#2 /. rep] If[#1 === {}, 1, G1[#1]] &, acc]]], {n, lo + imin, K}];
   out];
specRhsF[sp_, lam_, k_, spv_, K_] := Module[{nrm},
   nrm = Sin[Pi sp["aexp"]]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   Expand[Total[Function[tm, With[{pre = nrm tm[[1]]}, With[{kin = Max[0, K - lowOrdS[pre]]}, Which[
         tm[[2]] === None, Normal[Series[pre, {eps, 0, K}]],
         tm[[2, 1]] === "mf", fastConv[pre, multiFoldSeries[tm[[2, 2]], tm[[2, 3]], kin, tm[[2, 4]]], -5, K, G1c -> G1],
         tm[[2, 1]] === "t3", fastConv[pre, t3Series[tm[[2, 2]], tm[[2, 3]], tm[[2, 4]], tm[[2, 5]], tm[[2, 6]], tm[[2, 7]], tm[[2, 8]], kin], -3, K, {}],
         tm[[2, 1]] === "2f", fastConv[pre, twoFoldSeries[tm[[2, 2]], tm[[2, 3]], kin], -1, K, G1c -> G1],
         True, With[{eu = tm[[2]]}, fastConv[pre, eulerSeries[eu[[1]], eu[[2]], eu[[3]], eu[[4]], eu[[5]], eu[[6]], kin], -3, K, {}]]]]]] /@ sp["terms"]]]];

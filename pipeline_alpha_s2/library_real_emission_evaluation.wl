(* lib_eval (2026-12-04): the real emission in factorised form and its evaluation.
     sector tables  : basis b; taub[b] = {pole, finite} of the angular integral at fixed s23; hbk[b][k], sbk[b][k] (k = -1, 0, 1) the hard /
                      soft endpoint series as triples {nmin, nmax, coefficients}; rho[m][b] reduction coefficients, rhoS[m][b] their series
     target (hat, spin pair): ck[m] = coefficients of eps^0,1,2 of the integrand coefficient at fixed s23; cs[m] = their series triples
   Ordinary = Sum_b C_b T_b,  C_b = Sum_m rho[m][b] ck[m];   V_{h,s}[n] = Sum_b Sum_l Res_{s23=0}[ C_b^(l)(s23) T_b^{h,s}[n-l](s23) ]. *)
mulT[A_, B_] := Module[{n0 = A[[1]] + B[[1]], n1 = Min[A[[2]] + B[[1]], B[[2]] + A[[1]]]},
   {n0, n1, Table[Sum[With[{j = n - i}, If[i - A[[1]] + 1 <= Length[A[[3]]] && 1 <= j - B[[1]] + 1 <= Length[B[[3]]], A[[3]][[i - A[[1]] + 1]] B[[3]][[j - B[[1]] + 1]], 0]], {i, A[[1]], n - B[[1]]}], {n, n0, n1 - 1}]}];
addT[l_] := Module[{n0 = Min[l[[All, 1]]], n1 = Min[l[[All, 2]]]},
   {n0, n1, Table[Sum[With[{k = n - A[[1]] + 1}, If[1 <= k <= Length[A[[3]]], A[[3]][[k]], 0]], {A, l}], {n, n0, n1 - 1}]}];
res1T[A_, B_] := (If[A[[2]] + B[[1]] <= -1 || B[[2]] + A[[1]] <= -1, Print["series depth insufficient ", {A[[1]], A[[2]], B[[1]], B[[2]]}]; Abort[]];
   Sum[With[{j = -1 - i}, If[1 <= i - A[[1]] + 1 <= Length[A[[3]]] && 1 <= j - B[[1]] + 1 <= Length[B[[3]]], A[[3]][[i - A[[1]] + 1]] B[[3]][[j - B[[1]] + 1]], 0]], {i, A[[1]], A[[1]] + Length[A[[3]]] - 1}]);
(* rl: replacement rules (kinematic point; {} for the symbolic closed form).  Returns OrdPole, OrdFin, Vh, Vs (lists for eps^-1,0,1, without pE). *)
evalReal[tab_, tgt_, rl_] := Module[{basis = tab["basis"], ck = tgt["ck"] /. rl, cs = tgt["cs"] /. rl, rho = tab["rho"] /. rl, rhoS = tab["rhoS"] /. rl,
    taub = tab["taub"] /. rl, hbk = tab["hbk"] /. rl, sbk = tab["sbk"] /. rl, Cb, Cs, V},
   Cb = Association[Table[b -> Total[KeyValueMap[Function[{m, c3}, If[KeyExistsQ[rho[m], b], rho[m][b] c3[[1 ;; 2]], {0, 0}]], ck]], {b, basis}]];
   Cs = Association[Table[b -> Table[With[{l0 = l}, Module[{parts = KeyValueMap[Function[{m, c3}, If[KeyExistsQ[rhoS[m], b], mulT[c3[[l0]], rhoS[m][b]], Nothing]], cs]},
          If[parts === {}, None, addT[parts]]]], {l, 3}], {b, basis}]];
   V[t_] := Table[Sum[If[Cs[b][[l + 1]] === None || ! (-1 <= n - l <= 1), 0, res1T[Cs[b][[l + 1]], t[b][n - l]]], {b, basis}, {l, 0, 2}], {n, -1, 1}];
   <|"OrdPole" -> Sum[Cb[b][[1]] taub[b][[1]], {b, basis}], "OrdFin" -> Sum[Cb[b][[1]] taub[b][[2]] + Cb[b][[2]] taub[b][[1]], {b, basis}], "Vh" -> V[hbk], "Vs" -> V[sbk]|>];

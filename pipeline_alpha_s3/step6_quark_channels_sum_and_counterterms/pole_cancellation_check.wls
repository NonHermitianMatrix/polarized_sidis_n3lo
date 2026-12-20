(* x231c_polecheck (2026-12-16, notes item 244(w)) = x231_polecheck with the sum file as argument (default sum206.m) and the largest
   residual per colour sector.  usage: pole_cancellation_check.wls [sumfile] *)
(* x231_polecheck (2026-12-14, notes items 240(c), 242(u)): the pole check Re(Omega/i) + CT/9 = 0, per key {ch_UU, proj, monomial} of the
   counterterm (ctfc.m of x222c), at eps^-4 .. eps^0.  Omega from Kfam/sum206.m (x206b_sum: per key the family sum, the families, the order
   through which the sum is exact).  Orders above that order are marked "n/e".  usage: x231_polecheck.wls *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; sfile = If[Length[args] >= 1, args[[1]], "sum206.m"];   (* x231c *)
om = Get[odir <> "Kfam/" <> sfile]; ct = Get[odir <> "ctfc.m"]; Print["x231c: sum file ", sfile];
sec[k_] := Which[! (ListQ[k] && Length[k] >= 3 && ListQ[k[[3]]] && Length[k[[3]]] >= 4), "none", k[[3, 3]] =!= 0, "cm1", k[[3, 4]] =!= 0, "cm2", True, "none"]; worstS = <|"none" -> {0, None}, "cm1" -> {0, None}, "cm2" -> {0, None}|>;
Print["families without a transport: ", om["missing"]];
keys = Union[Keys[ct], Select[Keys[om], ListQ[#] && MemberQ[{"qq_UU", "qqbar_UU"}, #[[1]]] &]];
worst = 0;
Do[With[{o = Lookup[om, Key[k], None], c = Association[Rule @@@ Lookup[ct, Key[k], {}]]},
   Print[k, ": ", If[o === None, "no Omega", ToString[Length[o["fams"]]] <> " families, exact through eps^" <> ToString[o["exactTo"]]]];
   Do[With[{ov = If[o === None, 0, Re[Lookup[Association[Rule @@@ o["ser"]], j, 0]/I]], cv = Lookup[c, j, 0], ex = o === None || j <= o["exactTo"]},
      If[ex && j < 0, worst = Max[worst, Abs[N[ov + cv]]/Max[1, Abs[N[cv]], Abs[N[ov]]]]];
      If[ex && j < 0, With[{r = Abs[N[ov + cv]]/Max[1, Abs[N[cv]], Abs[N[ov]]]}, If[r > worstS[sec[k]][[1]], worstS[sec[k]] = {r, {k, j}}]]];
      Print["   eps^", j, ": Re(Omega/i) ", If[ex, ScientificForm[N[ov, 14], 14], "n/e"], "   CT/9 ", ScientificForm[N[cv, 14], 14],
       "   sum ", If[ex, ScientificForm[N[ov + cv, 6], 6], "n/e"]]], {j, -4, 0}]], {k, keys}];
Print["largest relative pole residual |Re(Omega/i) + CT/9| / max(1, |CT/9|, |Omega|) at the exact pole orders: ", ScientificForm[worst, 3]];
Print["x231c largest relative pole residual per sector (keys without cm = A+B+C, with cm1 = B, with cm2 = C): ", Normal[MapAt[ScientificForm[#, 3] &, #, 1] & /@ worstS]];

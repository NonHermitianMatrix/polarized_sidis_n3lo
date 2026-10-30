(* s06 step 4c (PLAN §12): canonical normalization of a one-master sector from its maximal-cut DE (s06_sector_de.sh).
   On the maximal cut d M = a M with a = (a_s, a_t, a_w). g = N M gives a' = a + d log N. The exact d log fit
   a|ep=0 = sum_l alpha_l d log l (letters l = irreducible denominator factors of a|ep=0, coefficients from the exact
   linear equations of the numerators, as in s06_eps0_removal.wls) fixes N = prod_l l^(-alpha_l) (algebraic: a square
   root for half-integer alpha_l, decision D19). Gates: a linear in ep (d-factorizing), a|ep=0 and (a - a|ep=0)/ep both
   exact d log forms, a' = a + d log N = ep * sum_l beta_l d log l identically.
   Multi-master sectors: not handled here (printed and skipped).
   Run: FAMILY=<family> SECTOR=<id> math -script common/s06_sector_canon.wls   (s06_family.wl per-sector mode)
   Output: s06_result/sec/<id>/canon.m <|"N" -> N, "alpha" -> {{l, alpha}}, "beta" -> {{l, beta}}, "aCanonical" -> a'|> *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; A = dm["A"]; vars = dm["vars"]; n = Length[dm["masters"]];
ep = Symbol["ep"];
If[n =!= 1, pr["TOOL sector ", Environment["SECTOR"], ": ", n, " masters (multi-master sector, not handled by this step)"]; pr["DONE sector canon (skipped)"]; Exit[]];
(* exact d log fit: form = {f_s, f_t, f_w} = sum_l c_l d log l; returns {{l, c_l}} or $Failed *)
dlogFit[form_] := Module[{ls, c, eqs, sol},
   ls = DeleteDuplicates@Select[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ form], !FreeQ[#, Alternatives @@ vars] &];
   If[ls === {}, Return[If[AllTrue[form, Together[#] === 0 &], {}, $Failed]]];
   eqs = Flatten@Table[CoefficientRules[Numerator[Together[form[[v]] - Sum[c[l] D[ls[[l]], vars[[v]]]/ls[[l]], {l, Length[ls]}]]], vars][[All, 2]], {v, Length[vars]}];
   sol = Solve[Thread[eqs == 0], Table[c[l], {l, Length[ls]}]];
   If[sol === {}, $Failed, DeleteCases[Transpose[{ls, Table[c[l], {l, Length[ls]}] /. First[sol] /. c[_] -> 0}], {_, 0}]]];
a = Together /@ A[[All, 1, 1]];
a0 = Together[a /. ep -> 0]; a1 = Together[(a - a0)/ep];
gate["linear_in_ep", FreeQ[a1, ep]];
f0 = dlogFit[a0]; f1 = If[FreeQ[a1, ep], dlogFit[a1], $Failed];
gate["eps0_part_dlog", ListQ[f0]]; gate["eps1_part_dlog", ListQ[f1]];
If[ListQ[f0] && ListQ[f1],
  nrm = Times @@ (#[[1]]^(-#[[2]]) & /@ f0);
  ac = Together[a + Table[D[Log[nrm], x], {x, vars}]];
  gate["canonical_ep_dlog", AllTrue[Together[ac - ep Table[Sum[f[[2]] D[f[[1]], x]/f[[1]], {f, f1}], {x, vars}]], # === 0 &]];
  pr["TOOL N = ", InputForm[nrm], "; alpha ", InputForm[f0], "; beta ", InputForm[f1], If[AnyTrue[f0[[All, 2]], !IntegerQ[#] &], "  (algebraic normalization)", ""]];
  Put[<|"sector" -> Environment["SECTOR"], "masters" -> dm["masters"], "vars" -> vars, "N" -> nrm, "alpha" -> f0, "beta" -> f1, "aCanonical" -> ac, "Gates" -> gates|>,
    FileNameJoin[{out, "canon.m"}]]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE sector canon"];

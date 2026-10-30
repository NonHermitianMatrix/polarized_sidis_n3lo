(* s06 (D19): composite change of variables s, t, w -> new variables for a family's rationalizable root set.
   Composition: SUBS (s,t,w -> X,Z,QT), PRESUBS (fixed chain, e.g. QT = v^2, X = xi^2, Euler for r1), then the
   parametrizations saved by s06_roots_multi.wls (file CHAIN, key "chain": {radicand, rules} in order).
   Checks exactly which radicands of ROOTS become perfect squares; writes the rules s,t,w -> new variables.
   Run: FAMILY=<family> ROOTS=<file> SUBS=<file> PRESUBS=<file> CHAIN=<roots_multi_*.m> math -script common/s06_varchange.wls
   Output: s06_result/fam/<family>/varchange.m <|"rules" -> {s -> .., t -> .., w -> ..}, "vars" -> new variables,
   "squares" -> radicands made perfect squares, "notSquares" -> the others|> *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
{s, t, w} = Symbol /@ {"s", "t", "w"};
rads = Get[Environment["ROOTS"]];
r1 = Get[Environment["SUBS"]]; r2 = Get[Environment["PRESUBS"]]; ch = Get[Environment["CHAIN"]]["chain"];
pr["TOOL chain steps from the search: ", Length[ch]];
(* compose: s,t,w in terms of the final variables *)
rules = {s, t, w} /. r1;
rules = Together[rules /. r2];
Do[rules = Together[rules /. step[[2]]], {step, ch}];
(* EXTRA = indices (1-based, ":"-separated) of radicands to rationalize now, in order: RationalizeRoot on the
   square-free part in the current variables, first parametrization that makes it a perfect square *)
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/rationalizeroots/RationalizeRoots.m"];
sqfree[e_] := With[{r = Together[e]}, Times @@ (Power @@@ ({#[[1]], Mod[#[[2]], 2]} & /@ Join[FactorList[Numerator[r]], FactorList[Denominator[r]]]))];
If[StringQ[Environment["EXTRA"]], Do[Module[{r = sqfree[rads[[k]] /. Thread[{s, t, w} -> rules]], pars},
     pars = Select[Quiet@Check[RationalizeRoot[Sqrt[r], OutputVariables -> {Symbol["y1"], Symbol["y2"], Symbol["y3"]}], {}],
       ListQ[#] && Module[{q = Together[r /. #]}, AllTrue[Join[FactorSquareFreeList[Numerator[q]], FactorSquareFreeList[Denominator[q]]], FreeQ[#[[1]], _Symbol] || EvenQ[#[[2]]] &]] &];
     pr["TOOL radicand ", k, ": ", Length[pars], " parametrizations; using ", InputForm[First[pars, None]]];
     If[pars =!= {}, rules = Together[rules /. First[pars]]]],
   {k, ToExpression /@ StringSplit[Environment["EXTRA"], ":"]}]];
fin = Thread[{s, t, w} -> rules];
newVars = Variables[rules];
pr["TOOL new variables ", newVars, "; s, t, w = ", InputForm[Factor /@ rules]];
squareQ[e_] := With[{f = Join[FactorSquareFreeList[Numerator[Together[e]]], FactorSquareFreeList[Denominator[Together[e]]]]},
   AllTrue[f, FreeQ[#[[1]], _Symbol] || EvenQ[#[[2]]] &]];
res = Table[{r, squareQ[r /. fin]}, {r, rads}];
Do[pr["TOOL ", InputForm[x[[1]]], " -> perfect square: ", x[[2]]], {x, res}];
jac = Det[D[rules, {newVars}]];
pr["TOOL Jacobian of (s,t,w) w.r.t. the new variables nonzero: ", Together[jac] =!= 0];
Put[<|"rules" -> fin, "vars" -> newVars, "squares" -> Select[res, #[[2]] &][[All, 1]], "notSquares" -> Select[res, !#[[2]] &][[All, 1]]|>,
  FileNameJoin[{out, "varchange.m"}]];
pr["DONE varchange"];

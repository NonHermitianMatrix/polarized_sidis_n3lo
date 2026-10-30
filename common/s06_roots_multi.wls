(* s06: can all square roots of a family be rationalized by ONE change of variables? Sequential search: take a remaining
   radicand r (square-free part), parametrize it -- if r is linear in a variable v: v from Solve[r == u^2, v] (exact,
   always works); otherwise RationalizeRoot (RationalizeRoots, Besier-Wasser-Weinzierl, arXiv:1910.13251) with fresh
   output variables -- substitute into the others, drop those that became perfect squares, repeat. Depth-first over the
   order (radicands linear in a variable first), at most 2 parametrizations per step, 120 s per call, 50 min in total.
   Input: ROOTS = file with the list of radicands; VARS = the variables they are written in (default s,t,w; e.g. the
   SIDIS variables X,Z,QT of s06_kinematics_roots.wls, with SUBS = file of the rules s,t,w -> X,Z,QT, applied first).
   Run: FAMILY=<family> ROOTS=<file> [VARS="X,Z,QT" SUBS=<file>] math -script common/s06_roots_multi.wls
   Output: s06_result/fam/<family>/roots_multi<VARS>.m (chain of substitutions if found). *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/rationalizeroots/RationalizeRoots.m"];
vars0 = ToExpression /@ StringSplit[If[StringQ[Environment["VARS"]], Environment["VARS"], "s,t,w"], "," | ":"];   (* qsub -v splits at commas: use X:Z:QT *)
rads0 = Get[Environment["ROOTS"]];
If[StringQ[Environment["SUBS"]], rads0 = Together[rads0 /. Get[Environment["SUBS"]]]];
(* PRESUBS: fixed substitutions applied before the search, e.g. {QT -> v^2} (q_T instead of q_T^2: then the
   discriminants of the radicands quadratic in X Z become perfect squares) *)
If[StringQ[Environment["PRESUBS"]], rads0 = Together[rads0 /. Get[Environment["PRESUBS"]]]];
sqfree[e_] := With[{r = Together[e]}, Times @@ (Power @@@ ({#[[1]], Mod[#[[2]], 2]} & /@ Join[FactorList[Numerator[r]],
     {#[[1]], #[[2]]} & /@ FactorList[Denominator[r]]]))];     (* square-free part: factors with odd multiplicity *)
squareQ[e_] := With[{f = Join[FactorSquareFreeList[Numerator[Together[e]]], FactorSquareFreeList[Denominator[Together[e]]]]},
   AllTrue[f, FreeQ[#[[1]], _Symbol] || EvenQ[#[[2]]] &]];
rads = DeleteDuplicates[Select[sqfree /@ rads0, !squareQ[#] &]];
pr["TOOL family ", famName, ": ", Length[rads], " radicands (square-free parts) in ", vars0];
Do[pr["  ", InputForm[r], "   degrees: ", Table[Exponent[Numerator[Together[r]], v], {v, vars0}]], {r, rads}];
allVars = vars0; found = None; best = {};
linVar[r_] := SelectFirst[Select[Variables[r], MemberQ[allVars, #] &], Exponent[Numerator[Together[r]], #] === 1 &, None];
params[r_] := Module[{v = linVar[r], u = Unique["u"], nv = Table[Unique["x"], {3}], ps},
   If[v =!= None,
     ps = Solve[Numerator[Together[r]] == u^2 Denominator[Together[r]], v]; allVars = Append[allVars, u],
     ps = TimeConstrained[Quiet@Check[RationalizeRoot[Sqrt[r], OutputVariables -> nv], {}], 120, {}]; allVars = Join[allVars, nv]];
   Select[If[ListQ[ps], ps, {}], ListQ[#] && squareQ[r /. #] &]];
search[rs_, subs_, depth_] := Module[{rem = DeleteDuplicates[Select[sqfree /@ rs, !squareQ[#] &]], done = False},
   If[Length[subs] > Length[best], best = subs];
   If[rem === {}, found = subs; Return[True]];
   Do[If[done, Break[]]; Module[{pars = params[r]},
       pr[StringRepeat["  ", depth], "depth ", depth, ": radicand of degree ", Exponent[Numerator[Together[r]], #] & /@ Select[Variables[r], MemberQ[allVars, #] &],
         " -> ", Length[pars], " parametrizations; ", Length[rem] - 1, " others left"];
       (* pruning of the search order only (results are still checked exactly): skip a parametrization whose substituted
          radicands exceed LeafCount 4000, where RationalizeRoot exhausts memory *)
       Do[With[{next = Together[# /. p] & /@ DeleteCases[rem, r]}, If[Max[LeafCount /@ Append[next, 0]] > 4000,
            pr[StringRepeat["  ", depth], "  skipped: substituted radicands too large (LeafCount ", Max[LeafCount /@ next], ")"],
            If[search[next, Append[subs, {r, p}], depth + 1], done = True; Break[]]]],
         {p, Take[pars, UpTo[2]]}]],
     {r, SortBy[rem, If[linVar[#] === None, 1, 0] &]}];
   done];
ok = TimeConstrained[search[rads, {}, 0], 3000, $Aborted];
pr["TOOL simultaneous rationalization in ", vars0, ": ", Which[ok === True, "FOUND", ok === $Aborted, "TIME LIMIT", True, "NOT FOUND"],
   "; length of the deepest chain: ", Length[If[found === None, best, found]], " of ", Length[rads]];
If[found =!= None, Scan[pr["  ", InputForm[#[[1]]], "  :  ", InputForm[#[[2]]]] &, found]];
Put[<|"variables" -> vars0, "radicands" -> rads, "result" -> ok, "chain" -> If[found === None, best, found]|>,
  FileNameJoin[{out, "roots_multi_" <> StringRiffle[ToString /@ vars0, ""] <> ".m"}]];
pr["DONE roots multi"];

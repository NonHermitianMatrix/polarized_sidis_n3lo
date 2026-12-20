(* c02_n1 (2026-12-20, notes 245(i), checks): every colour graph with a gluon line vanishes at N = 1 (Fierz factor (1 - 1/N)/2 = 0), and colour
   factors have definite N parity, so for gg: Omega(N) = Sum_a N^a Omega_a must vanish at N = 1 in every eps order and every (Nf, cm1, cm2)
   monomial (per family, independent of the integral values), and CT must be finite at N = 1.  The final gg (1+cm2) hat violates this at
   1e-3 (x459b).  Here: (a) (N^2-1) CT/9 at N = 1, (b) the summed Omega' (sumg.m) at N = 1, (c) per file (raw omega) at N = 1, gg keys. *)
$HistoryLength = 0; od = "/u/scratch/r/rushil/detector_test/nnlo/";
h = Get[od <> "hat_gluon_as3_point.m"];
Do[With[{c = h["CT9"][{"gg", p}]}, Print["(a) gg ", p, ": (N^2-1) CT/9 at N=1 per eps order, monomials in {Nf, cm1, cm2}:"];
    Do[Print["   eps^", r[[1]], ": ", InputForm[N[CoefficientRules[Expand[Together[(SUNN^2 - 1) r[[2]]] /. SUNN -> 1], {Nf, cm1, cm2}], 6]],
       "   denominator of CT: ", Denominator[Together[r[[2]]]] /. x_Real :> 1.], {r, c}]], {p, {"G", "PP"}}];
om = Get[od <> "Kfam/sumg.m"];
n1[keys_, get_] := Module[{g = GroupBy[keys, {#[[2]], Rest[#[[3]]]} &]},
   KeyValueMap[Function[{gk, ks}, Module[{js = Union[Flatten[Keys[Association[get[#]]] & /@ ks]]},
       {gk, Table[With[{v = Total[Lookup[Association[get[#]], j, 0] & /@ ks], m = Max[Abs[Lookup[Association[get[#]], j, 0]] & /@ ks]}, {j, N[Abs[v], 3], N[Abs[v]/Max[m, 10^-300], 3]}], {j, js}]}]], g]];
gk = Select[Keys[om], ListQ[#] && #[[1]] === "gg_UU" &];
Print["(b) sumg.m, gg: per {p, {Nf, cm1, cm2}}: {eps order, |Sum_a Omega'_a|, relative to the largest term}:"];
Do[Print["   ", InputForm[r]], {r, n1[gk, Function[k, Select[om[k]["ser"], #[[1]] <= 0 &]]]}];
files = Join[FileNames["*_tr200.m.gch", od <> "Kfam/"], FileNames["*_tr200.m.gch_*", od <> "Kfam/"]];
Print["(c) per file, raw omega, gg keys with relative N=1 sum > 1e-15 at some order <= 0:"];
Do[Module[{o = Get[f]["res"][1/3]["omega"], ks, r},
    ks = Select[Keys[o], #[[1]] === "gg_UU" &];
    If[ks =!= {}, r = n1[ks, Function[k, Select[o[k]["ser"], #[[1]] <= 0 &]]];
     r = Select[r, AnyTrue[#[[2]], Function[x, x[[3]] > 10^-15]] &];
     If[r =!= {}, Print["   ", FileNameTake[f], ": ", InputForm[r]]]]], {f, files}];
Print["done"];

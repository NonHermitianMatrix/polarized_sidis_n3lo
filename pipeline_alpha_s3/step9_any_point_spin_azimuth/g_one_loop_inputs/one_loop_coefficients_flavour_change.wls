(* one_loop_coefficients_flavour_change.wls: One-loop coefficients of q -> q', q -> qbar'. *)
(* one_loop_coefficients_flavour_change = ct_input_one_loop_coefficients_flavour_sums (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop
   and counterterm files cm1 = r and cm2 = r^2 (these channels have no other flavour sums), in the two-loop family sums ca = r. *)
(* ct_input_one_loop_coefficients_flavour_sums (2026-12-19, notes 245(h)): x212c on int1fc_q.m (channels qall, allq of x210q) with the k1fc4 reductions, output K1fc_q.m.
   ct_input_one_loop_coefficients (2026-12-14): x212b with the masters read from kira.out (Kira writes no rule for a target that is a master,
   e.g. C1236[1,1,1,1], which then is not on any right-hand side either).  Former header: ct_input_one_loop_coefficients_v1: x212_K1fc on int1fc4.m and k1fc4/ (channels qq, qqbar, qg, gq), output K1fc4.m.  Former header: full-colour one-loop forward functions K1 per channel and projection in the masters of
   the cube families (x210_map1 -> int1fc.m, Kira k1fc/C<F>/results/kira_targets.m).  A master with unit or zero indices is keyed by
   its corner set (same corners = same integral), identified with its mirror X -> P - X (l -> P - l keeps the cut pair {0, P});
   any other master keeps {"X", F, idx}.  Census per master: corners, the six squared distances, channels, order of the pole of
   its coefficient at s23 = 0, whether it has the s23 cut (corners 0 and P).  output nnlo/K1fc.m = <|"K" -> <|ch -> <|lab ->
   <|key -> coeff(eps, s, t, s23, SUNN, Nf, cm1, cm2)|>|>|>, "census" -> ..|>, Q2 = 1. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
tot = Get[odir <> "int1fc_qo.m"];
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
cube = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 1, 0}, {1, 0, -1}, {0, 1, -1}, {1, 1, -1}};
cName = {"0", "p", "q", "-k", "p+q", "p-k", "q-k", "P"};
mirror = {8, 7, 6, 5, 4, 3, 2, 1};
sq[c_] := Expand[c . gram . c] /. Q2 -> 1;
fName[F_] := "C" <> StringJoin[ToString /@ F];
canonS[S_] := First[Sort[{Sort[S], Sort[mirror[[S]]]}]];
mkey[F_, idx_] := If[AllTrue[idx, 0 <= # <= 1 &], canonS[F[[Flatten[Position[idx, 1]]]]], {"X", F, idx}];
fams = Union[Flatten[Table[Keys[tot[ch][lab]][[All, 1]], {ch, Keys[tot]}, {lab, Keys[tot[ch]]}], 2]];
(* reduction of every family integral to {master key -> coefficient} *)
rv = <||>;
Do[Module[{nm = fName[F], hd = Symbol[fName[F]], tab, redA, masters, ints},
   tab = Get[odir <> "k1fc4/" <> nm <> "/results/kira_targets.m"];
   If[! ListQ[tab], Print["FAIL: no reduction table for ", nm]; Exit[1]];
   redA = Association[tab]; masters = Union[Cases[tab[[All, 2]], _hd, Infinity],
     ToExpression[First[StringSplit[#, "#"]]] & /@ Select[Import[odir <> "k1fc4/" <> nm <> "/kira.out", "Lines"], StringMatchQ[#, nm ~~ "[" ~~ __ ~~ "#" ~~ __] &]];
   ints = Union[Cases[Flatten[Table[Keys[tot[ch][lab]], {ch, Keys[tot]}, {lab, Keys[tot[ch]]}], 2], {F, idx_} :> idx]];
   Do[Module[{g = hd @@ idx, e, cf},
      e = Which[KeyExistsQ[redA, g], redA[g], MemberQ[masters, g], g, True, Print["FAIL: not reduced ", g]; Exit[1]];
      cf = Coefficient[e, #] & /@ masters;
      If[Together[e - cf . masters] =!= 0, Print["FAIL: rule not linear in the masters ", g]; Exit[1]];
      rv[{F, idx}] = DeleteCases[Merge[MapThread[mkey[F, List @@ #1] -> (#2 /. d -> 4 - 2 eps) &, {masters, cf}], Total], 0]], {idx, ints}];
   Print["  ", nm, ": ", Length[ints], " integrals, masters ", InputForm[(List @@@ masters)]]], {F, fams}];
stamp["reductions read"];
LaunchKernels[ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "8"] - 1];
K = Association[Table[ch -> Association[Table[lab -> Module[{terms, ks},
        terms = Flatten[KeyValueMap[Function[{key, c}, KeyValueMap[{#1, #2 (c /. {D -> 4 - 2 eps, Q2 -> 1})} &, rv[key]]], tot[ch][lab]], 1];
        ks = GroupBy[terms, First -> Last];
        DeleteCases[AssociationThread[Keys[ks], ParallelMap[Together[Total[#]] &, Values[ks], Method -> "FinestGrained"]], 0]], {lab, Keys[tot[ch]]}]],
    {ch, Keys[tot]}]];
stamp["K1 per channel and projection"];
(* census *)
lowS[pl_] := Module[{cl = CoefficientList[pl, s23]}, First[FirstPosition[cl, x_ /; x =!= 0, {1}, {1}]] - 1];
pole[c_] := lowS[Denominator[c]] - lowS[Numerator[c]];
keys = Union[Flatten[Keys /@ (Join @@ (Values /@ Values[K])), 1]];
census = Association[Table[key -> <|"corners" -> If[ListQ[key] && key[[1]] =!= "X", cName[[key]], key],
      "dist" -> If[ListQ[key] && key[[1]] =!= "X", Table[{cName[[key[[i]]]], cName[[key[[j]]]], Factor[sq[cube[[key[[i]]]] - cube[[key[[j]]]]]]}, {i, Length[key]}, {j, i + 1, Length[key]}], {}],
      "cut" -> (ListQ[key] && SubsetQ[key, {1, 8}]),
      "pole" -> Association[Flatten[Table[If[KeyExistsQ[K[ch][lab], key], {ch, lab} -> pole[K[ch][lab][key]], Nothing], {ch, Keys[K]}, {lab, Keys[K[ch]]}], 1]]|>, {key, keys}]];
Put[<|"K" -> K, "census" -> census|>, odir <> "K1fc_qo.m"];
Print["masters: ", Length[keys]];
Do[With[{c = census[key]}, Print["  ", InputForm[c["corners"]], "  cut ", c["cut"], "  pole at s23=0 ", InputForm[Normal[c["pole"]]], "\n     distances ", InputForm[c["dist"]]]], {key, keys}];
Print["leaf counts: ", Map[LeafCount, K, {2}]];
stamp["done"];

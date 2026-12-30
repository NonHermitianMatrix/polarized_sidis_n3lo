(* y31_K1 (2026-12-23, notes 245(i), class 3) = y22b_K1 for the helicity blocks HH: usage y31_K1.wls <out> [<uu file>] with int1fc_<out>.m,
   k1fc_<out>/ of y27b_map1 (channel keys <ch>_HH, raw insertion of y30_raw1_hel).  Block per master, exact in eps, sign sigma = 1 here
   (the sign per channel is read off in y31_w2), -v^2 = -(s t + s23)/(1+s+t-s23), D - 3 = 1 - 2 eps:
     qq, qqbar:  K = [K_raw/(-v^2) - K_UU]/(1 - 2 eps)        (K_UU of the same channel from the uu file, default K1fc4.m)
     gq:         K = (1 - eps) K_raw/((1 - 2 eps) (-v^2))     (incoming gluon: the average 1/(D-2) of the raw set becomes 1/2)
     qg:         K = K_raw/((1 - 2 eps) (-v^2))
   Output K1fc4_HH.m (format of K1fc4.m, plain channel names) and K1fc_raw_<out>.m (K_raw alone).  Former header follows. *)
(* y22b_K1 = y22_K1 with the master list completed from kira.out (2026-12-23). *)
(* y22_K1 (2026-12-23, notes 245(i), class 4) = x212b_K1fc4 for the linear-gluon blocks: usage y22_K1.wls <out> <set> with
   int1fc_<out>.m, k1fc_<out>/ of y22_map1 (channel keys <ch>_<set>, set = LI | LO).  K_vv = coefficient of the insertion v v; then
   the block itself, exact in eps, per master:   T = [(D-2) eX eX - Sigma]/(D-3),  eX eX = v v/(-v^2),  -v^2 = -(s t + s23)/(1+s+t-s23):
     LI (incoming, density T/2, K_vv and K_UU carry the average 1/(D-2)):  K = (1-eps)/(1-2 eps) [2 (1-eps) K_vv/(-v^2) - K_UU]
     LO (outgoing, analyzer T):                                           K = [2 (1-eps) K_vv/(-v^2) - K_UU]/(1-2 eps)
   K_UU from <uu file> (third argument, default K1fc4.m), same channel.  Output K1fc4_<set>.m in the format of K1fc4.m with the plain
   channel names (gq for LI, qg for LO), and K1fc_vv_<out>.m (K_vv alone).  Former header follows. *)
(* x212b_K1fc4 (2026-12-14): x212_K1fc on int1fc4.m and k1fc4/ (channels qq, qqbar, qg, gq), output K1fc4.m.  Former header: full-colour one-loop forward functions K1 per channel and projection in the masters of
   the cube families (x210_map1 -> int1fc.m, Kira k1fc/C<F>/results/kira_targets.m).  A master with unit or zero indices is keyed by
   its corner set (same corners = same integral), identified with its mirror X -> P - X (l -> P - l keeps the cut pair {0, P});
   any other master keeps {"X", F, idx}.  Census per master: corners, the six squared distances, channels, order of the pole of
   its coefficient at s23 = 0, whether it has the s23 cut (corners 0 and P).  output nnlo/K1fc.m = <|"K" -> <|ch -> <|lab ->
   <|key -> coeff(eps, s, t, s23, SUNN, Nf, cm1, cm2)|>|>|>, "census" -> ..|>, Q2 = 1. *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; outN = args[[1]]; setN = "HH"; uuF = If[Length[args] >= 2, args[[2]], "K1fc4.m"];
tot = Get[odir <> "int1fc_" <> outN <> ".m"];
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
   tab = Get[odir <> "k1fc_" <> outN <> "/" <> nm <> "/results/kira_targets.m"];
   If[! ListQ[tab], Print["FAIL: no reduction table for ", nm]; Exit[1]];
   redA = Association[tab]; masters = Union[Cases[tab[[All, 2]], _hd, Infinity],
     ToExpression[First[StringSplit[#, "#"]]] & /@ Select[Import[odir <> "k1fc_" <> outN <> "/" <> nm <> "/kira.out", "Lines"], StringMatchQ[#, nm ~~ "[" ~~ __ ~~ "#" ~~ __] &]];   (* y22b: masters also from the Kira log, as x212k_K1gg (a target that is itself a master is on no right-hand side) *)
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
stamp["K_vv per channel and projection"];
Put[<|"K" -> K|>, odir <> "K1fc_raw_" <> outN <> ".m"];
KU = Get[odir <> uuF]["K"]; mv2 = -(s t + s23)/(1 + s + t - s23);
K = Association[KeyValueMap[Function[{tag, kv}, With[{ch = StringReplace[tag, "_" <> setN -> ""]},
     If[MemberQ[{"qq", "qqbar"}, ch] && ! KeyExistsQ[KU, ch], Print["FAIL: no UU coefficients for ", ch]; Exit[1]];
     ch -> Association[Table[lab -> With[{ku = If[MemberQ[{"qq", "qqbar"}, ch], KU[ch][lab], <||>], pf = If[MemberQ[{"gq", "gg"}, ch], (1 - eps)/(1 - 2 eps), 1/(1 - 2 eps)], m2 = mv2},
          With[{trip = {#, Lookup[kv[lab], Key[#], 0], Lookup[ku, Key[#], 0]} & /@ Union[Keys[kv[lab]], Keys[ku]]},
           DeleteCases[Association[ParallelMap[Function[x, x[[1]] -> Together[pf (x[[2]]/m2 - x[[3]])]], trip, Method -> "FinestGrained"]], 0]]], {lab, Keys[kv]}]]]], K]];
stamp["blocks ", setN, ": ", Keys[K], " (raw combined with UU from ", uuF, ")"];
(* census *)
lowS[pl_] := Module[{cl = CoefficientList[pl, s23]}, First[FirstPosition[cl, x_ /; x =!= 0, {1}, {1}]] - 1];
pole[c_] := lowS[Denominator[c]] - lowS[Numerator[c]];
keys = Union[Flatten[Keys /@ (Join @@ (Values /@ Values[K])), 1]];
census = Association[Table[key -> <|"corners" -> If[ListQ[key] && key[[1]] =!= "X", cName[[key]], key],
      "dist" -> If[ListQ[key] && key[[1]] =!= "X", Table[{cName[[key[[i]]]], cName[[key[[j]]]], Factor[sq[cube[[key[[i]]]] - cube[[key[[j]]]]]]}, {i, Length[key]}, {j, i + 1, Length[key]}], {}],
      "cut" -> (ListQ[key] && SubsetQ[key, {1, 8}]),
      "pole" -> Association[Flatten[Table[If[KeyExistsQ[K[ch][lab], key], {ch, lab} -> pole[K[ch][lab][key]], Nothing], {ch, Keys[K]}, {lab, Keys[K[ch]]}], 1]]|>, {key, keys}]];
Put[<|"K" -> K, "census" -> census|>, odir <> "K1fc4_" <> setN <> ".m"];
Print["masters: ", Length[keys]];
Do[With[{c = census[key]}, Print["  ", InputForm[c["corners"]], "  cut ", c["cut"], "  pole at s23=0 ", InputForm[Normal[c["pole"]]], "\n     distances ", InputForm[c["dist"]]]], {key, keys}];
Print["leaf counts: ", Map[LeafCount, K, {2}]];
stamp["done"];

(* one_loop_coefficients_helicity_flavour_sums.wls: One-loop coefficients of these sums. *)
(* one_loop_coefficients_helicity_flavour_sums (2026-12-23, notes 245(i), class 3) = ct_input_one_loop_coefficients_flavour_sums for the helicity blocks: usage one_loop_coefficients_helicity_flavour_sums.wls <out> with int1fc_<out>.m and
   k1fc_<out>/ of one_loop_integrals_helicity_flavour_sums (channel keys qall_<c>_HH, allq_<c>_HH, qall_<c>_UU, allq_<c>_UU, c = qq, qqbar: flavour-weighted sums of the
   raw helicity insertion and of UU).  Block per master, exact in eps, with the channel signs of helicity_signs.m (the helicity block of a
   quark-quark-type diagram set c is sigma_c [K_raw/(-v^2) - K_UU]/(1 - 2 eps), y31_K1):
     K[fl] = Sum_{c = qq, qqbar} sigma_c [K(fl_c_HH)/(-v^2) - K(fl_c_UU)]/(1 - 2 eps),   fl = qall, allq.
   Output K1fc_q_HH.m = <|"K" -> <|"qall" -> .., "allq" -> ..|>|> (read by y35_ctline with sign 1).  Former header follows. *)
(* y31_K1 (2026-12-23, notes 245(i), class 3) = one_loop_coefficients_linear_gluon for the helicity blocks HH: usage y31_K1.wls <out> [<uu file>] with int1fc_<out>.m,
   k1fc_<out>/ of one_loop_integrals_any_set (channel keys <ch>_HH, raw insertion of one_loop_integrand_helicity).  Block per master, exact in eps, sign sigma = 1 here
   (the sign per channel is read off in y31_w2), -v^2 = -(s t + s23)/(1+s+t-s23), D - 3 = 1 - 2 eps:
     qq, qqbar:  K = [K_raw/(-v^2) - K_UU]/(1 - 2 eps)        (K_UU of the same channel from the uu file, default K1fc4.m)
     gq:         K = (1 - eps) K_raw/((1 - 2 eps) (-v^2))     (incoming gluon: the average 1/(D-2) of the raw set becomes 1/2)
     qg:         K = K_raw/((1 - 2 eps) (-v^2))
   Output K1fc4_HH.m (format of K1fc4.m, plain channel names) and K1fc_raw_<out>.m (K_raw alone).  Former header follows. *)
(* one_loop_coefficients_linear_gluon = one_loop_coefficients_linear_gluon with the master list completed from kira.out (2026-12-23). *)
(* one_loop_coefficients_linear_gluon (2026-12-23, notes 245(i), class 4) = ct_input_one_loop_coefficients_v1 for the linear-gluon blocks: usage one_loop_coefficients_linear_gluon.wls <out> <set> with
   int1fc_<out>.m, k1fc_<out>/ of one_loop_integrals_linear_gluon (channel keys <ch>_<set>, set = LI | LO).  K_vv = coefficient of the insertion v v; then
   the block itself, exact in eps, per master:   T = [(D-2) eX eX - Sigma]/(D-3),  eX eX = v v/(-v^2),  -v^2 = -(s t + s23)/(1+s+t-s23):
     LI (incoming, density T/2, K_vv and K_UU carry the average 1/(D-2)):  K = (1-eps)/(1-2 eps) [2 (1-eps) K_vv/(-v^2) - K_UU]
     LO (outgoing, analyzer T):                                           K = [2 (1-eps) K_vv/(-v^2) - K_UU]/(1-2 eps)
   K_UU from <uu file> (third argument, default K1fc4.m), same channel.  Output K1fc4_<set>.m in the format of K1fc4.m with the plain
   channel names (gq for LI, qg for LO), and K1fc_vv_<out>.m (K_vv alone).  Former header follows. *)
(* ct_input_one_loop_coefficients_v1 (2026-12-14): x212_K1fc on int1fc4.m and k1fc4/ (channels qq, qqbar, qg, gq), output K1fc4.m.  Former header: full-colour one-loop forward functions K1 per channel and projection in the masters of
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
     ToExpression[First[StringSplit[#, "#"]]] & /@ Select[Import[odir <> "k1fc_" <> outN <> "/" <> nm <> "/kira.out", "Lines"], StringMatchQ[#, nm ~~ "[" ~~ __ ~~ "#" ~~ __] &]];   (* y22b: masters also from the Kira log, as ct_input_one_loop_coefficients_gg (a target that is itself a master is on no right-hand side) *)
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
sigH = Get[odir <> "helicity_signs.m"]; mv2 = -(s t + s23)/(1 + s + t - s23);
Kq = Association[Table[fl -> Association[Table[lab -> With[{kk = Function[tg, Lookup[Lookup[K, fl <> "_" <> tg, <||>], lab, <||>]] /@ {"qq_HH", "qq_UU", "qqbar_HH", "qqbar_UU"},
        sq = sigH["qq"], sb = sigH["qqbar"], m2 = mv2},
       With[{rows = Function[key, Prepend[Lookup[#, Key[key], 0] & /@ kk, key]] /@ (Union @@ (Keys /@ kk))},
        DeleteCases[Association[ParallelMap[Function[x, x[[1]] -> Together[(sq (x[[2]]/m2 - x[[3]]) + sb (x[[4]]/m2 - x[[5]]))/(1 - 2 eps)]], rows, Method -> "FinestGrained"]], 0]]],
      {lab, {"G", "PP"}}]], {fl, {"qall", "allq"}}]];
If[! SubsetQ[Keys[K], Flatten[Table[fl <> "_" <> tg, {fl, {"qall", "allq"}}, {tg, {"qq_HH", "qq_UU", "qqbar_HH", "qqbar_UU"}}]]], Print["FAIL: channel keys ", Keys[K]]; Exit[1]];
Put[<|"K" -> Kq|>, odir <> "K1fc_q_HH.m"];
Print["masters per flavour sum and projection: ", Map[Length, Kq, {2}], "; leaf counts: ", Map[LeafCount, Kq, {2}]];
stamp["done"];

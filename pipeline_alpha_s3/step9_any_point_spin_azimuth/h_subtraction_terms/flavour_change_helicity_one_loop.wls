(* flavour_change_helicity_one_loop.wls: The same with longitudinal polarization: one-loop functions. *)
(* flavour_change_helicity_one_loop = helicity_one_loop_at_point (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files
   cm1 = r, cm2 = r^2; two-loop family sums cc = r (ca, cb are the spin constants of the helicity set).  Former header follows. *)
(* helicity_one_loop_at_point (2026-12-23, notes 245(i), class 3) = helicity_one_loop_gg for any one-loop set: usage helicity_one_loop_at_point.wls <out>, env CTDIR, CTPT = s,t,s23.
   int1fc_<out>.m and k1fc_<out>/ are read from CTDIR; the kinematics of the point ("pt") and of the two counterterm lines ("in", "out",
   variable y as in the line script) are substituted into every term BEFORE the sum (x212k), so every master coefficient is a rational
   function of eps or of (y, eps).  (The fully symbolic table of the four quark-type helicity channels, y31_K1 on a 37 MB integrand, did
   not finish in useful time.)  Output Kraw_<out>_<v>.m (raw coefficients of every channel key) and the blocks of the set, exact in eps,
   sigma = 1, m2 = -v^2 = -(s t + s23)/(1+s+t-s23):
     <out> = HH4:  K1fc4_HH_<v>.m, channels qq, qqbar: [K_raw/m2 - K_UU]/(1-2 eps) (K_UU from K1fc4.m at the same kinematics),
                   gq: (1-eps) K_raw/((1-2 eps) m2), qg: K_raw/((1-2 eps) m2);
     <out> = HHgg: K1fc_gg_HH_<v>.m, (1-eps) K_raw/((1-2 eps) m2);
     <out> = qH:   K1fc_q_HH_<v>.m, flavour sums fl = qall, allq with the signs of helicity_signs.m:
                   Sum_{c = qq, qqbar} sigma_c [K(fl_c_HH)/m2 - K(fl_c_UU)]/(1-2 eps);
     any other <out>: raw coefficients only.
   The "pt" files carry the cut flags.  Former header follows. *)
(* helicity_one_loop_gg (2026-12-23, notes 245(i), class 3) = linear_gluon_one_loop_gg / two_linear_gluons_one_loop_gg for the helicity block of the channel gg: raw coefficients K_raw
   (tag gg_HH of one_loop_integrand_helicity) from int1fc_HHgg.m, k1fc_HHgg/ (one_loop_integrals_any_set, run_one_loop_any_set.sh); block per master, exact in eps (y31_K1, sigma = 1):
     K = (1 - eps) K_raw/((1 - 2 eps) (-v^2)),   -v^2 = -(s t + s23)/(1+s+t-s23) at the point or on the line (constant along both lines).
   Output K1fc_gg_HH_pt.m (with the cut flags), K1fc_gg_HH_in.m, K1fc_gg_HH_out.m (channel key gg).  Former header follows. *)
(* two_linear_gluons_one_loop_gg (2026-12-23, notes 245(i), class 5) = linear_gluon_one_loop_gg for the two linear-linear blocks of the channel gg at once.  Raw coefficients
   K4 (all four polarization vectors -> vo, vi; tag gg_L22) and KR (tag gg_L33) from int1fc_LLgg.m, k1fc_LLgg/ (y27_map1, y27_k1ll.sh); with
   the coefficients of UU (K1fc_gg_<v>.m), of the incoming-linear block (K1fc_gg_LI_<v>.m) and of the outgoing-linear block (K1fc_gg_LO_<v>.m)
   at the same point / on the same line, m2 = -v^2:
     {2,2}: K = (1-eps)/(1-2 eps)^2 [4 (1-eps)^2 K4/m2^2 - (1-2 eps)/(1-eps) K_LI - (1-2 eps) K_LO - K_UU],
     {3,3}: K = -(1-eps)/((1-2 eps) m2) [KR - 4 K4/m2].
   Output K1fc_gg_L22_<v>.m, K1fc_gg_L33_<v>.m (channel key gg), v = pt, in, out.  Former header follows. *)
(* linear_gluon_one_loop_gg (2026-12-23, notes 245(i), class 4) = one_loop_gg_at_point for the gg channel with one linearly polarized gluon, env CTSET = LI
   (incoming) | LO (outgoing): K_vv from int1fc_<set>gg.m, k1fc_<set>gg/ (one_loop_integrals_linear_gluon with the tag gg_<set>, Kira by run_one_loop_linear_gluon_gg.sh), then
   the block per master, exact in eps, with the UU coefficients K1fc_gg_<v>.m of the same point directory (one_loop_gg_at_point):
     LI: K = (1-eps)/(1-2 eps) [2 (1-eps) K_vv/(-v^2) - K_UU],   LO: K = [2 (1-eps) K_vv/(-v^2) - K_UU]/(1-2 eps),
   -v^2 = -(s t + s23)/(1+s+t-s23) with the kinematics of the point or of the line (a constant along both lines).
   Output K1fc_gg_<set>_pt.m, K1fc_gg_<set>_in.m, K1fc_gg_<set>_out.m (channel key gg).  Former header follows. *)
(* x471b (2026-12-22, notes 245(i)): copy of the cluster script ct_input_one_loop_coefficients_gg.wls run at any point: odir = $CTDIR (per-point directory with links to the point-independent inputs), {sv, tv, mv} = {$CTPT}; nothing else changed. *)
(* ct_input_one_loop_coefficients_gg (2026-12-19, notes 245(i)): the gg one-loop K only where it is used: x217g needs K at the point (s, t, s23) = (3, -1/2, 1/3)
   and the cut flag of each master (corners only); x220c needs K on the two line curves (in: p -> v p, out: k -> k/v; v = x0 + y, as in
   x220c) and at the point.  So the kinematics are substituted into every term BEFORE the sum: each master's sum is then a rational
   function of eps (point) or of (y, eps) (curves) instead of (s, t, s23, eps).  Reductions read as x212g.
   Output K1fc_gg_pt.m (<|"K", "census" -> cut flags|>), K1fc_gg_in.m, K1fc_gg_out.m (<|"K"|>, functions of y, eps). *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = Environment["CTDIR"];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
outN = Last[$CommandLine]; setN = "HH";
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
     ToExpression[First[StringSplit[#, "#"]]] & /@ Select[Import[odir <> "k1fc_" <> outN <> "/" <> nm <> "/kira.out", "Lines"], StringMatchQ[#, nm ~~ "[" ~~ __ ~~ "#" ~~ __] &]];
   ints = Union[Cases[Flatten[Table[Keys[tot[ch][lab]], {ch, Keys[tot]}, {lab, Keys[tot[ch]]}], 2], {F, idx_} :> idx]];
   Do[Module[{g = hd @@ idx, e, cf},
      e = Which[KeyExistsQ[redA, g], redA[g], MemberQ[masters, g], g, True, Print["FAIL: not reduced ", g]; Exit[1]];
      cf = Coefficient[e, #] & /@ masters;
      If[Together[e - cf . masters] =!= 0, Print["FAIL: rule not linear in the masters ", g]; Exit[1]];
      rv[{F, idx}] = DeleteCases[Merge[MapThread[mkey[F, List @@ #1] -> (#2 /. d -> 4 - 2 eps) &, {masters, cf}], Total], 0]], {idx, ints}];
   Print["  ", nm, ": ", Length[ints], " integrals, masters ", InputForm[(List @@@ masters)]]], {F, fams}];
stamp["reductions read"];
LaunchKernels[ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "8"] - 1];
{sv, tv, mv} = ToExpression["{" <> Environment["CTPT"] <> "}"];
x0i = -tv/(mv - tv); x0o = (sv - mv)/sv;
subs = <|"pt" -> {s -> sv, t -> tv, s23 -> mv},
   "in" -> {s -> (x0i + y) (sv + 1) - 1, t -> tv, s23 -> (x0i + y) (mv - tv) + tv},
   "out" -> {s -> sv, t -> (tv + 1)/(x0o + y) - 1, s23 -> sv - (sv - mv)/(x0o + y)}|>;
comb[terms_List] := Module[{nd, grp, L, num},
   nd = With[{tt = Together[#]}, {Numerator[tt], Denominator[tt]}] & /@ terms;
   grp = DeleteCases[GroupBy[nd, Last -> First, Expand[Total[#]] &], 0]; If[grp === <||>, Return[0]];
   L = PolynomialLCM @@ Keys[grp];
   num = Expand[Total[KeyValueMap[#2 Cancel[L/#1] &, grp]]];
   If[num === 0, 0, Cancel[num/L]]];
DistributeDefinitions[comb];
KUs = If[outN === "HH4", Get[odir <> "K1fc4.m"]["K"], <||>]; sigH = If[outN === "qoH", Get[odir <> "helicity_signs.m"], <||>];
Do[With[{sb = Join[subs[v], {D -> 4 - 2 eps, Q2 -> 1}]},
   Module[{rs, Kv},
    rs = Association[KeyValueMap[#1 -> Map[Function[r, r /. sb], #2] &, rv]];
    Kv = Association[Table[ch -> Association[Table[lab -> Module[{terms, ks},
            terms = Flatten[KeyValueMap[Function[{key, c}, With[{cs = Together[c /. sb]}, KeyValueMap[{#1, #2 cs} &, rs[key]]]], tot[ch][lab]], 1];
            ks = GroupBy[terms, First -> Last];
            DeleteCases[AssociationThread[Keys[ks], ParallelMap[comb, Values[ks], Method -> "FinestGrained"]], 0]], {lab, Keys[tot[ch]]}]],
        {ch, Keys[tot]}]];
    (* y37: raw coefficients of every channel key, then the blocks of the set *)
    Put[<|"K" -> Kv|>, odir <> "Kraw_" <> outN <> "_" <> v <> ".m"];
    Module[{m2 = Together[(-(s t + s23)/(1 + s + t - s23)) /. subs[v]], Kb = None, name = ""},
     If[! FreeQ[m2, y], Print["FAIL: -v^2 depends on y along the line ", v]; Exit[1]];
     Which[
      outN === "HHgg",
       name = "K1fc_gg_HH_";
       Kb = <|"gg" -> Association[Table[lab -> With[{m2v = m2}, DeleteCases[Association[ParallelMap[Function[x, x[[1]] -> comb[{(1 - eps)/((1 - 2 eps) m2v) x[[2]]}]], List @@@ Normal[Kv["gg_HH"][lab]], Method -> "FinestGrained"]], 0]], {lab, Keys[Kv["gg_HH"]]}]]|>,
      outN === "HH4",
       name = "K1fc4_HH_";
       Kb = Association[Table[ch -> Association[Table[lab -> With[{kr = Kv[ch <> "_HH"][lab], ku = If[MemberQ[{"qq", "qqbar"}, ch], KUs[ch][lab], <||>], m2v = m2, sbv = sb,
             pf = If[ch === "gq", (1 - eps)/(1 - 2 eps), 1/(1 - 2 eps)]},
            With[{rows = {#, Lookup[kr, Key[#], 0], Lookup[ku, Key[#], 0]} & /@ Union[Keys[kr], Keys[ku]]},
             DeleteCases[Association[ParallelMap[Function[x, x[[1]] -> comb[{pf x[[2]]/m2v, -pf (x[[3]] /. sbv)}]], rows, Method -> "FinestGrained"]], 0]]], {lab, {"G", "PP"}}]], {ch, {"qq", "qqbar", "gq", "qg"}}]],
      outN === "qoH",
       name = "K1fc_qo_HH_";
       Kb = Association[Table[c[[1]] -> Association[Table[lab -> With[{kr = Kv["qo_" <> c[[2]] <> "_HH"][lab], ku = Kv["qo_" <> c[[2]] <> "_UU"][lab], m2v = m2, sg = sigH[c[[2]]]},
            With[{rows = {#, Lookup[kr, Key[#], 0], Lookup[ku, Key[#], 0]} & /@ Union[Keys[kr], Keys[ku]]},
             DeleteCases[Association[ParallelMap[Function[x, x[[1]] -> comb[{sg x[[2]]/(m2v (1 - 2 eps)), -sg x[[3]]/(1 - 2 eps)}]], rows, Method -> "FinestGrained"]], 0]]], {lab, {"G", "PP"}}]], {c, {{"qp", "qq"}, {"qpb", "qqbar"}}}]],
      outN === "qH",
       name = "K1fc_q_HH_";
       Kb = Association[Table[fl -> Association[Table[lab -> With[{kk = Function[tg, Lookup[Lookup[Kv, fl <> "_" <> tg, <||>], lab, <||>]] /@ {"qq_HH", "qq_UU", "qqbar_HH", "qqbar_UU"}, sq = sigH["qq"], sb2 = sigH["qqbar"], m2v = m2},
            With[{rows = Function[key, Prepend[Lookup[#, Key[key], 0] & /@ kk, key]] /@ (Union @@ (Keys /@ kk))},
             DeleteCases[Association[ParallelMap[Function[x, x[[1]] -> comb[{sq x[[2]]/(m2v (1 - 2 eps)), -sq x[[3]]/(1 - 2 eps), sb2 x[[4]]/(m2v (1 - 2 eps)), -sb2 x[[5]]/(1 - 2 eps)}]], rows, Method -> "FinestGrained"]], 0]]], {lab, {"G", "PP"}}]], {fl, {"qall", "allq"}}]]];
     If[outN === "qoH" && ! (MemberQ[{1, -1}, sigH["qq"]] && MemberQ[{1, -1}, sigH["qqbar"]]), Print["FAIL: signs of helicity_signs.m"]; Exit[1]];
     If[Kb =!= None,
      If[v === "pt",
       Put[<|"K" -> Kb, "census" -> Association[# -> <|"cut" -> (ListQ[#] && SubsetQ[#, {1, 8}])|> & /@ Union[Flatten[Keys /@ Values /@ Values[Kb], 2]]]|>, odir <> name <> "pt.m"],
       Put[<|"K" -> Kb|>, odir <> name <> v <> ".m"]];
      stamp[v, ": blocks ", Keys[Kb], ", masters per projection ", Map[Length, Kb, {2}], ", -v^2 = ", m2],
      stamp[v, ": raw coefficients only, channels ", Keys[Kv]]]];
    ]], {v, {"pt", "in", "out"}}];
stamp["done"];

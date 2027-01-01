(* one_loop_integrals_azimuthal.wls: One-loop integrals of these sets. *)
(* z1_map (2026-12-28) = one_loop_integrals_helicity_flavour_sums for the z sets: usage one_loop_integrals_azimuthal.wls <out> <tag> .. (raw1_<tag>/); labels as found (PK, KK, EP, EK); every tag is kept as a channel key,
   and for qq_*, qqbar_* also the flavour sums qall_<tag>, allq_<tag>; spin constants by the block name.  Former header follows. *)
(* one_loop_integrals_helicity_flavour_sums (2026-12-23, notes 245(i), class 3) = one_loop_integrals_any_set with the flavour weights of ct_input_one_loop_integrands_flavour_sums, kept per channel: usage
   one_loop_integrals_helicity_flavour_sums.wls <out> <tag> .., tags qq_HH, qqbar_HH, qq_UU, qqbar_UU (raw1_<tag>/).  Every diagram enters "qall_<tag>" (any detected quark
   or antiquark: out-line of qg) and "allq_<tag>" (any incoming one: in-line of gq) with the weights of its chain type (tag1.m of x426):
   type x: 1, 1; type pp with nPi = 2, 0, 1 photons on the chain through pi: Nf, 1+cm2 | 1+cm2, Nf | 1+cm1, 1+cm1.
   Output int1fc_<out>.m (channel keys qall_<tag>, allq_<tag>) and the Kira directories k1fc_<out>/.  Former header follows. *)
(* one_loop_integrals_any_set (2026-12-23) = y27_map1 with the per-file step and the sums run on subkernels (the gg sets are 6 to 50 times larger than gq). *)
(* y27_map1 (2026-12-23, class 5) = one_loop_integrals_linear_gluon with the labels of the linear-linear sets (tags gg_L22, gg_L33: ca and cb). *)
(* one_loop_integrals_linear_gluon (2026-12-23, notes 245(i), class 4) = one_loop_integrals_transversity_qqbar for the linear-gluon blocks: usage one_loop_integrals_linear_gluon.wls <out> <tag> [<tag> ..],
   tags gq_LI, gg_LI (incoming gluon, label ca = -(q.p)/(k.p)) and qg_LO, gg_LO (outgoing gluon, ca = -(q.k)/(p.k)) of one_loop_integrand_linear_gluon
   (raw1_<tag>/); both polarization vectors of the gluon are v = q + ca n, the weight 1/(-v^2) and the combination with UU come later
   (one_loop_coefficients_linear_gluon).  Output int1fc_<out>.m (channel keys = tags) and the Kira directories k1fc_<out>/C<F>/.  Former header follows. *)
(* one_loop_integrals_transversity_qqbar (2026-12-23) = one_loop_integrals_transversity_qq for the channel qqbar (raw1_qqbar_XX): int1fc_xb.m, k1fc_xb/.  Former header follows. *)
(* one_loop_integrals_transversity_qq (2026-12-23, notes 245(i)) = x210_map1 for the transversity block: channel qq, raw1_qq_XX, spin constants substituted
   after the sum; output int1fc_xb.m and the Kira directories k1fc_xb/C<F>/.  Original header follows. *)
(* x210_map1 (2026-12-14, notes item 242): the one-loop (O(alpha_s^2)) forward integrand of every channel at FULL colour in
   cube families, for the counterterm of the O(alpha_s^3) sum beyond leading colour.
   (a) The loop of a one-loop forward diagram has external legs that are sums of q, p, -k (and -P, P = p+q-k), so its dual points
       are, after l1 -> sg l + X0, corners of the cube C = {a p + b q - c k; a,b,c in {0,1}}: every denominator is (l - X)^2, X in C.
   (b) A dependent corner set (five corners, or four in a plane) obeys sum a_i D_i = sum a_i X_i^2 =: c with sum a_i = 0,
       sum a_i X_i = 0, and c != 0 for generic kinematics: 1/prod D = sum_i (a_i/c)/prod_{j} D_j^(n_j - delta_ij), repeated.
   (c) An independent set goes to the family of its corners completed by the priority list {0, P, p, p+q, q-k, -k, q, p-k};
       (l^2, l.p, l.q, l.k) are linear in the four D_i of the family, so numerators become negative indices.
   input nnlo/raw1_<ch>_UU/d####.m (one_loop_integrand_per_diagram); output nnlo/int1fc.m = <|ch -> <|lab -> <|{F, idx} -> coefficient|>|>|> and the
   Kira directories nnlo/k1fc/C<F>/ (one per family; propagators k1 - X with p1 = p, p2 = q, p3 = k as in m23). *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; outN = args[[1]]; chs = Rest[args];
tags = Get[odir <> "tag1.m"]; baseOf[tag_] := First[StringSplit[tag, "_"]];
wts[tag_, f_] := If[! KeyExistsQ[tags, baseOf[tag]], {0, 0}, wts0[tag, f]];
wts0[tag_, f_] := Module[{tg = tags[baseOf[tag]][Get[f]["Index"]]}, If[tg[[1]] =!= "pp", {1, 1}, Switch[tg[[2]], 2, {Nf, 1 + cm2}, 0, {1 + cm2, Nf}, 1, {1 + cm1, 1 + cm1}]]];
(* classes as extra channel keys: pp -> qp_<set>, qpb_<set> with 1, cm1, cm2 for 0, 1, 2 photons on the k1 line (cm1 = r, cm2 = r^2); one trace, both photons on one chain -> qqS_<set>, qbS_<set> *)
clsN = <|"qq" -> {"qp", "qqS"}, "qqbar" -> {"qpb", "qbS"}|>;
cls[tag_, f_, rl_] := If[! KeyExistsQ[tags, baseOf[tag]], None, Module[{tg = tags[baseOf[tag]][Get[f]["Index"]], sf = StringDrop[tag, StringLength[baseOf[tag]]], nm = clsN[baseOf[tag]]},
    Which[tg[[1]] === "pp", {nm[[1]] <> sf, Switch[tg[[2]], 2, 1, 1, cm1, 0, cm2]}, tg[[2]] === 2 || (tg[[2]] === 0 && FreeQ[rl, cm1 | cm2]), {nm[[2]] <> sf, 1}, True, None]]];
bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
Get[odir <> "azimuthal_sets.m"]; spinRof[tag_] := Thread[{ca, cb, cc} -> zspin[tag]];
labs = {"G", "PP", "PK", "KK", "EP", "EK"};
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
cube = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 1, 0}, {1, 0, -1}, {0, 1, -1}, {1, 1, -1}};   (* coefficients of (p, q, k) *)
cName = {"0", "p", "q", "-k", "p+q", "p-k", "q-k", "P"};
cIdx = AssociationThread[cube -> Range[8]];
sq[c_] := Expand[c . gram . c];
prio = {1, 8, 2, 5, 7, 4, 3, 6};
affDep[cs_] := NullSpace[Prepend[Transpose[cube[[cs]]], ConstantArray[1, Length[cs]]]];
(* (a): sign and shift with all corners in C; prefer maps that contain both cut corners 0 and P *)
mapDiag[vs_] := Module[{sols = {}},
   Do[With[{X0 = -sg c - vs[[1]]}, With[{X = (-sg (X0 + #)) & /@ vs}, If[AllTrue[X, KeyExistsQ[cIdx, #] &], AppendTo[sols, {sg, X0, cIdx /@ X}]]]],
    {sg, {1, -1}}, {c, cube}];
   If[sols === {}, $Failed, First[SortBy[sols, {-Boole[SubsetQ[#[[3]], {1, 8}]], Sort[DeleteDuplicates[#[[3]]]], -#[[1]]} &]]]];
(* (b) *)
pf[pw_Association] := Module[{cs = Keys[pw], ns, a, c},
   ns = affDep[cs];
   If[ns === {}, Return[{{pw, 1}}, Module]];
   a = First[ns]; c = Together[Sum[a[[i]] sq[cube[[cs[[i]]]]], {i, Length[cs]}]];
   If[c === 0, Throw[{"dependent corners with c = 0", cName[[cs]]}, "bad"]];
   Join @@ Table[If[a[[i]] == 0, {},
      With[{pw2 = DeleteCases[MapAt[# - 1 &, pw, Key[cs[[i]]]], 0]}, {#[[1]], Together[#[[2]] a[[i]]/c]} & /@ pf[pw2]]], {i, Length[cs]}]];
(* (c) *)
famOf[cs_] := Module[{f = Sort[cs]}, Do[If[Length[f] < 4 && ! MemberQ[f, k] && affDep[Append[f, k]] === {}, f = Sort[Append[f, k]]], {k, prio}]; f];
yOf[F_] := yOf[F] = Module[{M = Table[Join[{1}, -2 cube[[i]]], {i, F}], c0 = Table[sq[cube[[i]]], {i, F}]},
    Thread[{y1, y2, y3, y4} -> LinearSolve[M, Array[dd, 4] - c0]]];
proc[ch_, f_] := Catch[Module[{r = Get[f], vs, mp, sg, X0, cs, zsub, terms},
    If[! AssociationQ[r] || KeyExistsQ[r, "failed"], Throw[{"raw file failed", f}, "bad"]];
    If[! AllTrue[r["den"], Coefficient[#, l1] === 1 &], Throw[{"l1 coefficient", f}, "bad"]];
    vs = Function[m, Coefficient[m, #] & /@ {pi, qi, ki}] /@ r["den"];
    mp = mapDiag[vs]; If[mp === $Failed, Throw[{"no cube map", f, r["den"]}, "bad"]];
    {sg, X0, cs} = mp;
    zsub = {z[1] -> y1 + 2 sg X0 . {y2, y3, y4} + sq[X0], z[4] -> sg y2 + (X0 . gram)[[1]], z[5] -> sg y3 + (X0 . gram)[[2]],
      z[6] -> sg y4 + (X0 . gram)[[3]]};
    terms = pf[Counts[cs]];
    Join @@ Table[Module[{nl = Lookup[r["num"], lab, {}], poly},
       If[nl === {}, {},
        If[AnyTrue[nl[[All, 1]], #[[{2, 3, 7, 8, 9}]] =!= {0, 0, 0, 0, 0} &], Throw[{"l2 in a one-loop numerator", f}, "bad"]];
        poly = Total[MapIndexed[Function[{tm, k}, cfv[k[[1]]] Expand[Times @@ ((Array[z, 9] /. zsub)^tm[[1]])]], nl]];
        Join @@ Function[tm, Module[{F = famOf[Keys[tm[[1]]]], cr},
             cr = CoefficientRules[Expand[poly /. yOf[F]], Array[dd, 4]];
             Function[rule, {ch, lab, {F, Table[Lookup[tm[[1]], F[[j]], 0] - rule[[1, j]], {j, 4}]}} ->
                Together[r["tree"] tm[[2]] (rule[[2]] /. cfv[k_] :> nl[[k, 2]])]] /@ cr]] /@ terms]], {lab, labs}]], "bad"];
Print["channels: ", chs];
LaunchKernels[Max[1, ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "4"] - 1]];
DistributeDefinitions["Global`"];
all = Flatten[Table[Module[{fs = FileNames["d*.m", odir <> "raw1_" <> ch], res, bad},
     res = With[{c = ch}, ParallelMap[proc[c, #] &, fs, Method -> "FinestGrained"]];
     bad = Select[res, ! ListQ[#] || (# =!= {} && Head[First[#]] =!= Rule) &];
     If[bad =!= {}, Print["FAIL ", ch, ": ", InputForm[Short[#, 4] & /@ Take[bad, UpTo[5]]]]; Exit[1]];
     res = MapThread[Function[{rl, w, k}, If[w === {0, 0}, rl, Join[rl, If[k === None, {}, ({k[[1]], #[[1, 2]], #[[1, 3]]} -> k[[2]] #[[2]]) & /@ rl], ({"qall_" <> #[[1, 1]], #[[1, 2]], #[[1, 3]]} -> w[[1]] #[[2]]) & /@ rl, ({"allq_" <> #[[1, 1]], #[[1, 2]], #[[1, 3]]} -> w[[2]] #[[2]]) & /@ rl]]], {res, wts[ch, #] & /@ fs, MapThread[cls[ch, #1, #2] &, {fs, res}]}];
     stamp[ch, ": ", Length[fs], " diagrams, ", Total[Length /@ res], " family terms"]; res], {ch, chs}], 2];
chs = Flatten[Function[g, If[KeyExistsQ[tags, baseOf[g]], With[{sf = StringDrop[g, StringLength[baseOf[g]]]}, Join[{g, "qall_" <> g, "allq_" <> g}, (# <> sf) & /@ clsN[baseOf[g]]]], {g}]] /@ chs];
(* y27b: the sums per {channel, projection, family integral} in parallel *)
grp = GroupBy[all, #[[1]] & -> (#[[2]] &)];
sums = With[{rls = Association[# -> spinRof[#] & /@ chs]}, ParallelMap[Function[kv, kv[[1]] -> Together[Together[Total[kv[[2]]]] /. rls[kv[[1, 1]]]]], KeyValueMap[List, grp], Method -> "FinestGrained"]];
tot = Association[Table[c -> Association[Table[lab -> Association[Cases[sums, ({c, lab, key_} -> val_) :> (key -> val)]], {lab, labs}]], {c, chs}]];
If[! FreeQ[tot, ca | cb | cc], Print["FAIL: spin constant left"]; Exit[1]];
tot = Map[DeleteCases[#, <||>] &, Map[DeleteCases[#, 0] &, tot, {2}]];
stamp["summed per channel, projection and family integral"];
Put[tot, odir <> "int1fc_" <> outN <> ".m"];
fams = Union[Flatten[Table[Keys[tot[ch][lab]][[All, 1]], {ch, Keys[tot]}, {lab, Keys[tot[ch]]}], 2]];
Print["families: ", Length[fams], ": ", StringRiffle[("{" <> StringRiffle[cName[[#]], ","] <> "}") & /@ fams, " "]];
Print["integrals per channel/projection: ", Map[Length, tot, {2}]];
(* Kira directories *)
kin = "kinematics:\n  incoming_momenta: [p1, p2, p3]\n  outgoing_momenta: []\n  momentum_conservation: []\n  kinematic_invariants:\n    - [Q2, 2]\n    - [s, 2]\n    - [t, 2]\n    - [s23, 2]\n  scalarproduct_rules:\n    - [ [p1, p1], 0]\n    - [ [p2, p2], -Q2]\n    - [ [p3, p3], 0]\n    - [ [p1, p2], (Q2+s)/2]\n    - [ [p1, p3], (Q2+s-s23+t)/2]\n    - [ [p2, p3], (-Q2-t)/2]\n  symbol_to_replace_by_one: Q2\n";
propStr[i_] := "k1" <> If[cube[[i, 1]] == 1, "-p1", ""] <> If[cube[[i, 2]] == 1, "-p2", ""] <> If[cube[[i, 3]] == -1, "+p3", ""];
fName[F_] := "C" <> StringJoin[ToString /@ F];
Do[Module[{nm = fName[F], k = odir <> "k1fc_" <> outN <> "/" <> fName[F] <> "/", ints, rmax, smax},
   ints = Union[Cases[Flatten[Table[Keys[tot[ch][lab]], {ch, Keys[tot]}, {lab, Keys[tot[ch]]}], 2], {F, idx_} :> idx]];
   If[! DirectoryQ[k <> "config"], CreateDirectory[k <> "config", CreateIntermediateDirectories -> True]];
   rmax = Max[Total[Select[#, Positive]] & /@ ints]; smax = Max[-Total[Select[#, Negative]] & /@ ints];
   Export[k <> "targets", StringRiffle[(nm <> "[" <> StringRiffle[ToString /@ #, ","] <> "]") & /@ ints, "\n"] <> "\n", "Text"];
   Export[k <> "config/integralfamilies.yaml", "integralfamilies:\n  - name: " <> nm <> "\n    loop_momenta: [k1]\n    top_level_sectors: [15]\n    propagators:\n" <>
     StringJoin[("      - [ \"" <> propStr[#] <> "\", 0]\n") & /@ F], "Text"];
   Export[k <> "config/kinematics.yaml", kin, "Text"];
   Export[k <> "job.yaml", "jobs:\n  - reduce_sectors:\n      reduce:\n        - {topologies: [" <> nm <> "], sectors: [15], r: " <> ToString[rmax + 1] <>
     ", s: " <> ToString[smax] <> "}\n      select_integrals:\n        select_mandatory_list:\n          - \"targets\"\n      run_initiate: true\n" <>
     "      run_triangular: true\n      run_back_substitution: true\n      integral_ordering: 2\n  - kira2math:\n      target:\n       - [" <> nm <> ", \"targets\"]\n", "Text"];
   Print["  ", nm, " {", StringRiffle[cName[[F]], ","], "}: ", Length[ints], " integrals, r ", rmax, ", s ", smax]], {F, fams}];
stamp["done"];

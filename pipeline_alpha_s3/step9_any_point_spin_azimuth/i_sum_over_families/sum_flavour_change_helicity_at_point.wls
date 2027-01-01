(* sum_flavour_change_helicity_at_point.wls: The same with longitudinal polarization. *)
(* sum_flavour_change_helicity_at_point = sum_flavour_change_at_point (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files
   cm1 = r, cm2 = r^2; two-loop family sums cc = r (ca, cb are the spin constants of the helicity set).  Former header follows. *)
(* y183b (2026-12-27): rows reconstructed on a line through the point are taken at xln = 0.  y183_assemble = sum_unpolarized for the rows kf/<F>_qo; output hatqo_<pt>.m (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop
   and counterterm files cm1 = r and cm2 = r^2 (these channels have no other flavour sums), in the two-loop family sums ca = r. *)
(* sum_unpolarized (2026-12-23) = x518d_assemble with the family loop as an array (env X518_ONLY, X518_MERGE; see the comment at ev).
   x518d_assemble (2026-12-23) = x518c_assemble with F93 read from the dirs _g1s3, _g2s3 and a general fix mode (env X518_FIX, X518_SUB,
   X518_ADD, X518_SUF; see the comment at dirsOf).
   x518c_assemble (2026-12-23) = x518b_assemble without the double count of F149, F150, F151 (see the comment at dirsOf), and with a fix mode
   for results already assembled by x518b.  Former header follows. *)
(* x518b_assemble (2026-12-23) = x518_assemble with 8th argument btag: masters Kfam/<F>_ev517_<pt>.<btag>.m, output hat518_<pt>.<btag>.m.
   usage: x518b_assemble.wls <s1> <t1> <y1> <famlist> <mapfile> <ct dir | none> [sigma_gg = 1] [btag | none] *)
(* x518_assemble (2026-12-23, notes 245(i)) = x470i_assemble at a GENERAL point (s1, t1, s23 = y1): masters of x517
   (Kfam/<F>_ev517_<pt>.m), K exact in d at the point (kf/<dir>/K_ampE_<pt>.txt of x516; at y1 = 1/3 also the symbolic K_ampE_st.txt;
   series files only as fallback: at y1 != 1/3 only those that are symbolic in s23), counterterm from <ct dir>/ctfc.m and ct9.m (x521).
   Output nnlo/hat518_<pt>.m, <pt> = s1_t1_y1.
   usage: x518_assemble.wls <s1> <t1> <y1> <famlist> <mapfile> <ct dir | none> [sigma_gg = 1] *)
(* x470i_assemble (2026-12-23) = x470h_assemble with the symbolic K(s,t,d) of x506 (kf/<dir>/K_ampE_st.txt) read first and the masters of x507. *)
(* x470h_assemble (2026-12-23, notes 245(i)) = x470g_assemble reading the masters of x500 (Kfam/<F>_ev500_<pt>.m: boundary in the frame,
   complete through eps^htop, and the linear response "hp" to the unknown order eps^(E+1) of the frame vector).  Per key and family the
   response K . hp is summed; the lowest order at which it does not cancel (above 10^-15 of the sum of the absolute terms) is the first
   order of that key that is NOT exact.  "exactTo" of a key = min(completeness of the series products, that order - 1). *)
(* x470g_assemble (2026-12-23) = x470f_assemble reading the masters of x497 (straight segment; Kfam/<F>_ev497_<pt>.m). *)
(* x470f_assemble (2026-12-23) = x470e_assemble reading the masters of x493 (exact matrices; Kfam/<F>_ev493_<pt>.m). *)
(* x470e_assemble (2026-12-23) = x470d_assemble; the exact K file may still contain s (x485b fallback): s, t, s23 are set on reading. *)
(* x470d_assemble (2026-12-23) = x470c_assemble with K exact in d at the point (kf/<dir>/K_ampE_<pt>.txt, x485) when that file exists; the eps-series K files are the fallback. *)
(* x470c_assemble (2026-12-23) = x470b_assemble reading the masters of x469d (Kfam/<F>_ev469d_<pt>.m). *)
(* x470b_assemble (2026-12-23, notes 245(i)) = x470_assemble with: masters from x469c (Kfam/<F>_ev469c_<pt>.m, exactness per master); the gluon
   dirs of the point run (F93: _g1P, _g2P; F41: _g1, _g2q; else _g1, _g2); the coefficients on masters outside the production list from
   K_amp13x_ser4.txt (x475) through the x419 map; exactness of K h from the true lowest order of h and the top order of the K file; the
   terms that limit a key below eps^0 are listed (dir, master, K order needed). *)
(* x470_assemble (2026-12-21, notes item 245(i), form of item 243(e3)): the O(alphaS^3) hats at (s1, t1), s23 = 1/3, from
   (1) the masters of every family at (s1, t1) (x469_eval: Kfam/<F>_ev469_<pt>.m, h = Disc M of the subsystem S, eps orders),
   (2) the amplitude coefficients K(s, t) at s23 = 1/3 (x464h: kf/<dir>/K_amp13_ser4.txt, or K_amp_ser8/ser4 at s23 = 1/3), rows AMP[...]
       mapped to keys by kf/<dir>/amp_map.m (as x89 / x89g), dirs <F> (quark channels), <F>_g1, <F>_g2 (gluon channels);
       gluon coefficients on masters outside S of their own family are placed on the identical master of family B (map file of x420/x421,
       lines A|v|B|suffix|w), with B's masters at (s1, t1),
   (3) optionally the counterterm at (s1, t1) from the x471 point directory (ctfc.m, hat_gluon_as3_point.m), CT/9 at eps^-4..eps^0.
   Steps as at the point: Omega_key = Sum_F Sum_m K_key,m h_m (x206g, x431b); units (x206h, x431b): quark channels and qg
   Omega' = Re(Omega/i)/(-4 X), key N^a -> N^(a-1); gq, gg Omega' = Re(Omega/i)/(-4 X (1 - eps)), den = N^2 - 1; sign sigma (qg +1, gq -1,
   gg sigma_gg, x432b).  Pole check per monomial sigma Omega'_j + den CT/9_j (j = -4..-1); hats (x238c, x432b):
     Fhat_r = alphaS^3 eq^2 (-9)/(128 Pi^4) F_r[R], R_p = Sum_mono mono sigma Omega'_0/den + CT/9_0, F_1 = -1/2 R_G + 2 xh^2 R_PP,
     F_2 = 12 xh^3 R_PP - xh R_G, xh = 1/(1 + s1).
   Output nnlo/hat470_<pt>.m.  usage: x470_assemble.wls <s1> <t1> <famlist> <mapfile> [x471 point dir pt_<tag>, or none] [sigma_gg = 1] *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{s1, t1, y1} = ToExpression /@ args[[1 ;; 3]]; fams = ReadList[odir <> args[[4]], String];
mp = Select[StringSplit[#, "|"] & /@ StringSplit[Import[odir <> args[[5]], "Text"], "\n"], Length[#] == 5 && #[[3]] =!= "NONE" &];
(* counterterm from the x471 point directory: ctfc.m (quark, {ch_UU, p, mono} -> {{j, CT/9}}) and hat_gluon_as3_point.m ("CT9": {ch, p} -> {{j, CT/9}}) *)
ctf = If[Length[args] >= 6 && args[[6]] =!= "none", Module[{pd = odir <> args[[6]] <> "/", q, g, c = <||>},
    q = If[FileExistsQ[pd <> "ctfcqo.m"], Get[pd <> "ctfcqo.m"], <||>]; g = Which[True, <||>];
    KeyValueMap[Function[{k, v}, With[{cp = {StringReplace[k[[1]], "_UU" -> ""], k[[2]]}},
       c[cp] = Lookup[c, Key[cp], ConstantArray[0, 5]] + Table[Lookup[Association[Rule @@@ v], j, 0], {j, -4, 0}] SUNN^k[[3, 1]] Nf^k[[3, 2]] cm1^k[[3, 3]] cm2^k[[3, 4]]]], q];
    KeyValueMap[(c[#1] = Table[Lookup[Association[Rule @@@ #2], j, 0], {j, -4, 0}]) &, g];
    Print["counterterms read for ", Keys[c]]; c], None];
sgg = If[Length[args] >= 7, ToExpression[args[[7]]], 1]; btag = If[Length[args] >= 8 && args[[8]] =!= "none", "." <> args[[8]], ""];
pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];
toM[f_, s_] := ToExpression[f <> "[" <> s <> "]"];
img = Association[Table[{r[[1]], toM[r[[1]], r[[2]]]} -> {r[[3]], toM[r[[3]], r[[5]]]}, {r, mp}]];
(* masters at (s1, t1): master name -> <|"ser" -> {o -> value}, "exactTo"|> *)
(* x518e: env X518_ONLY = <family>: only the rows of that family, written to Kfam/<F>_om518_<pt><btag>.m (one array task per family);
   env X518_MERGE = 1: sum of those files instead of the rows (the masters are then not read). *)
only = Environment["X518_ONLY"] /. $Failed -> None; merge = (Environment["X518_MERGE"] /. $Failed -> "0") === "1";
ev = <||>; noEv = {};
Do[With[{f = odir <> "Kfam/" <> F <> "_ev517_" <> pt <> btag <> ".m"}, If[! FileExistsQ[f], AppendTo[noEv, F], If[merge, Null,
    Module[{e = Get[f], ms = Get[odir <> "Kfam/" <> F <> "_sl_disc.m"]["Masters"]},
     Do[ev[ms[[i]]] = <|"ser" -> Association[Cases[Normal[e["h"]], ({i, o_} -> v_) :> (o -> v)]], "serp" -> Association[Cases[Normal[e["hp"]], ({i, o_} -> v_) :> (o -> v)]], "fam" -> F, "exactTo" -> e["exactI"][i]|>, {i, e["S"]}]]]]], {F, fams}];
Print["families ", Length[fams], "; without masters at the point: ", noEv];
(* K rows: <|key -> <|master -> eps series|>|> per dir *)
(* {tag, "qp|G", {N, Nf, cm1, cm2, ca, cb, cc}} -> {"qp_UU", "G", {N, Nf, power 1 of r, power 2 of r}} *)
qoKey[{_, lab_, m_}] := With[{l = StringSplit[lab, "|"]}, If[m[[{3, 4}]] =!= {0, 0}, Print["FAIL: other flavour label ", {lab, m}]; Exit[1]];
   {l[[1]] <> "_UU", l[[2]], {m[[1]], m[[2]], If[m[[7]] == 1, 1, 0], If[m[[7]] == 2, 1, 0]}}];
sigH = Get[odir <> "helicity_signs.m"]; spinV = {-(1 + s1)/(1 + s1 + t1 - y1), (1 + t1)/(1 + s1 + t1 - y1)}; mv2 = -(s1 t1 + y1)/(1 + s1 + t1 - y1);
spinF[{_, _, m_}] := spinV[[1]]^m[[5]] spinV[[2]]^m[[6]];
ktop = <||>;
readAmp[dir_] := Module[{fl = Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ If[y1 === 1/3, {"amp13_ser6", "amp13_ser4", "amp_ser8", "amp_ser4"}, {"amp_ser8", "amp_ser4"}], FileExistsQ], amap, tab = <||>, top = -99,
    fx = If[y1 === 1/3, Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ {"amp13x_ser6", "amp13x_ser4"}, FileExistsQ], {}]},
   (* x470d: K exact in d at the point (x485) if present: no eps truncation of K *)
   With[{fe = With[{f0 = odir <> "kf/" <> dir <> "/K_ampE_" <> pt <> ".txt", f1 = odir <> "kf/" <> dir <> "/K_ampE_st.txt"}, If[! FileExistsQ[f0] && y1 === 1/3 && FileExistsQ[f1], f1, f0]]}, If[FileExistsQ[fe],
     amap = Get[odir <> "kf/" <> dir <> "/amp_map.m"];
     Scan[Function[hx, Cases[hx, HoldPattern[Set[CO[AMP[p__Integer], m_], e_]] :>
          With[{ev0 = e /. {xln -> 0, s -> s1, t -> t1, s23 -> y1, d -> 4 - 2 eps}}, If[ev0 =!= 0, With[{key = qoKey[amap[[FromDigits[{p}]]]]},
             tab[key] = Lookup[tab, Key[key], <||>]; tab[key][m] = Lookup[tab[key], Key[m], 0] + ev0 spinF[amap[[FromDigits[{p}]]]]]]], Infinity]], ReadList[fe, Hold[Expression]]];
     ktop[dir] = Infinity; Return[tab]]];
   If[fl === {}, Return[None]]; amap = Get[odir <> "kf/" <> dir <> "/amp_map.m"];
   Scan[Function[hx, Cases[hx, HoldPattern[Set[ORDER[CO[AMP[p__Integer], m_], eo_], e_]] :>
        With[{ev0 = e /. {s -> s1, t -> t1, s23 -> y1}, k = Exponent[eo, eps]}, top = Max[top, k]; If[ev0 =!= 0, With[{key = qoKey[amap[[FromDigits[{p}]]]]},
           tab[key] = Lookup[tab, Key[key], <||>]; tab[key][m] = Lookup[tab[key], Key[m], 0] + ev0 spinF[amap[[FromDigits[{p}]]]] eps^k]]], Infinity]],
    Join[ReadList[First[fl], Hold[Expression]], If[fx === {}, {}, ReadList[First[fx], Hold[Expression]]]]]; ktop[dir] = top; tab];
(* omega per key: series in eps with exactness *)
tot = <||>; unplaced = {}; lim = {}; curDir = "";
hlow[hm_] := hlow[hm] = With[{os = Select[Sort[Keys[hm["ser"]]], Abs[hm["ser"][#]] > 10^-20 &]}, If[os === {}, Infinity, First[os]]];
addTerm[key_, kser_, hm_] /; key[[1]] === "qq_UU_v3" := Null;   (* item 242 / x206: exact copy of qq_UU, dropped *)
low0[x_] := With[{e = Expand[x]}, If[e === 0, 0, Sum[eps^j Coefficient[e, eps, j], {j, Exponent[e + eps^99, eps, Min], 0}]]];
addTerm[key_, kser0_, hm_] := Module[{old = Lookup[tot, Key[key], <|"ser" -> 0, "exactTo" -> Infinity, "serp" -> <||>, "absp" -> <||>|>], kser = kser0, kmin, ex, tp},
   If[hlow[hm] === Infinity, Return[Null]];
   If[ktop[curDir] === Infinity,
    (* exact K: lowest eps order from numerator and denominator; the product is exact through exactTo_m + kmin; K expanded as far as that needs *)
    With[{tg = Together[kser0]}, If[tg === 0, Return[Null]];
     kmin = Exponent[Numerator[tg], eps, Min] - Exponent[Denominator[tg], eps, Min];
     kser = Normal[Series[tg, {eps, 0, Max[kmin, hm["exactTo"] + kmin - hlow[hm]]}]]],
    kmin = Exponent[kser + eps^99, eps, Min]];
   ex = Min[ktop[curDir] + hlow[hm], hm["exactTo"] + kmin];
   If[ex < 0, AppendTo[lim, {curDir, key, "K to eps^" <> ToString[-hlow[hm]] <> " (file " <> ToString[ktop[curDir]] <> ")", "h to eps^" <> ToString[-kmin] <> " (exact " <> ToString[hm["exactTo"]] <> ")"}]];
   tp = low0[kser Sum[eps^o hm["serp"][o], {o, Keys[hm["serp"]]}]];
   tot[key] = <|"ser" -> old["ser"] + Expand[kser Sum[eps^o hm["ser"][o], {o, Keys[hm["ser"]]}]], "exactTo" -> Min[old["exactTo"], ex],
     "serp" -> Append[old["serp"], hm["fam"] -> Lookup[old["serp"], hm["fam"], 0] + tp],
     "absp" -> Append[old["absp"], hm["fam"] -> Lookup[old["absp"], hm["fam"], 0] + If[tp === 0, 0, Total[Abs[CoefficientList[tp eps^20, eps]]]]]|>];
(* x518c: kf/F149, kf/F150, kf/F151 hold the whole gluon amplitude of these gluon-only families (keys gq, qg, gg), the same rows as their
   _g1 (gq, qg) and _g2 (gg) dirs; x518b read all three dirs and counted these families twice.  Only _g1, _g2 are read now.
   Fix mode (env X518_FIX = an old hat file of x518b): only the plain dirs of the three families are summed and subtracted from the stored
   omegaPrime of that file; pole check and hats are redone and written to hat518_<pt>.fix.m. *)
fixOld = Environment["X518_FIX"] /. $Failed -> None; dup3 = {"F149", "F150", "F151"};
(* x518d: F93 from the reseeded dirs _g1s3, _g2s3 (the tags of the production sum, x246_gK_F93_s3.out); the dirs _g1P, _g2P (production
   system, run_gluon_reduction_at_point) leave eight rank-6 integrals with the cut 1,6,8 unreduced in the gg PP rows.  Fix mode: omegaPrime of the old file
   minus the rows of the dirs X518_SUB plus the rows of the dirs X518_ADD (comma lists; default SUB = plain dirs of F149-F151, ADD empty). *)
subD = With[{e = Environment["X518_SUB"]}, If[StringQ[e], StringSplit[e, ","], If[fixOld =!= None, dup3, {}]]];
addD = With[{e = Environment["X518_ADD"]}, If[StringQ[e], StringSplit[e, ","], {}]];
famOfDir[dir_] := First[StringSplit[dir, "_"]];
sgnDir[dir_] := If[fixOld =!= None && MemberQ[subD, dir], -1, 1];
dirsOf[F_] := {F <> "_qoh"};
(* one family: its three dirs; run in parallel over the families, then merged *)
famC[F_] := Block[{tot = <||>, unplaced = {}, lim = {}, noK = {}, curDir = "", ktop = <||>},
   Do[curDir = dir; With[{tab = readAmp[dir]}, If[tab === None, If[DirectoryQ[odir <> "kf/" <> dir], AppendTo[noK, dir]]]; If[tab =!= None,
      KeyValueMap[Function[{key, row}, KeyValueMap[Function[{m, kser},
          Which[KeyExistsQ[ev, m], addTerm[key, sgnDir[dir] kser, ev[m]],
           KeyExistsQ[img, {F, m}] && KeyExistsQ[ev, img[{F, m}][[2]]], addTerm[key, sgnDir[dir] kser, ev[img[{F, m}][[2]]]],
           True, AppendTo[unplaced, {dir, m}]]], row]], tab]]], {dir, dirsOf[F]}];
   <|"tot" -> tot, "unplaced" -> unplaced, "lim" -> lim, "noK" -> noK|>];
famsDo = If[fixOld =!= None, Union[famOfDir /@ Join[subD, addD]], Complement[fams, noEv]];
partFile[F_] := odir <> "Kfam/" <> F <> "_omqoh_" <> pt <> btag <> ".m";
Which[
 only =!= None, If[MemberQ[noEv, only], Print["no masters at the point for ", only]; Exit[0]]; Put[famC[only], partFile[only]]; Print["part written: ", only]; Exit[0],
 merge, With[{miss = Select[famsDo, ! FileExistsQ[partFile[#]] &]}, If[miss =!= {}, Print["FAIL: no part file for ", miss]; Exit[1]]]; parts = Get[partFile[#]] & /@ famsDo,
 True, LaunchKernels[Max[1, ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "2"] - 1]];
  DistributeDefinitions[qoKey, spinF, spinV, famC, addTerm, low0, readAmp, hlow, dirsOf, ev, img, s1, t1, y1, odir, pt, fixOld, dup3, subD, addD, famOfDir, sgnDir];
  parts = ParallelMap[famC, famsDo, Method -> "FinestGrained"]];
tot = <||>; Do[KeyValueMap[Function[{key, v}, With[{old = Lookup[tot, Key[key], <|"ser" -> 0, "exactTo" -> Infinity, "serp" -> <||>, "absp" -> <||>|>]},
      tot[key] = <|"ser" -> old["ser"] + v["ser"], "exactTo" -> Min[old["exactTo"], v["exactTo"]], "serp" -> Merge[{old["serp"], v["serp"]}, Total], "absp" -> Merge[{old["absp"], v["absp"]}, Total]|>]], p["tot"]], {p, parts}];
(* linear response: per key and family the lowest order <= 0 at which K . hp does not cancel; best cancelled ratio as a measure *)
respL = {}; canc = 0;
tot = Association[KeyValueMap[Function[{key, v}, Module[{first = 1},
      KeyValueMap[Function[{F, sp}, If[sp =!= 0 && v["absp"][F] > 0, Do[With[{rt = Abs[Coefficient[sp, eps, o]]/v["absp"][F]},
            If[rt > 10^-15, first = Min[first, o]; AppendTo[respL, {F, o}]; Break[], canc = Max[canc, rt]]], {o, Exponent[sp + eps^99, eps, Min], 0}]]], v["serp"]];
      key -> <|"ser" -> v["ser"], "complete" -> v["exactTo"], "exactTo" -> Min[v["exactTo"], first - 1]|>]], tot]];
Print["linear response to the unknown frame order: keys exact through eps^0: ", Count[Values[tot], _?(#["exactTo"] >= 0 &)], " of ", Length[tot],
  "; largest cancelled ratio ", ScientificForm[N[canc, 3]], "; {family, first order not exact} (number of keys): ", InputForm[SortBy[Tally[respL], First]]];
unplaced = Join @@ (#["unplaced"] & /@ parts); lim = Join @@ (#["lim"] & /@ parts); noK = Join @@ (#["noK"] & /@ parts);
Print["dirs without an amplitude file: ", noK];
Print["terms whose series product is incomplete below eps^0 (htop too small): ", Length[lim], "; by dir and need: ", InputForm[Tally[lim[[All, {1, 3, 4}]]]]];
Print["keys ", Length[tot], "; K masters without values (no discontinuity or not placed): ", Length[Union[unplaced]]];
(* units *)
nY = 16; Xe = (1 - 2 eps) (1 - 3 eps) (1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3);
chOf[key_] := StringReplace[key[[1]], "_UU" -> ""];
sig = <|"qp" -> 1, "qpb" -> 1, "qq" -> 1, "qqbar" -> 1, "qg" -> 1, "gq" -> -1, "gg" -> sgg|>; den = <|"qp" -> 1, "qpb" -> 1, "qq" -> 1, "qqbar" -> 1, "qg" -> 1, "gq" -> SUNN^2 - 1, "gg" -> SUNN^2 - 1|>;
omP = Association[KeyValueMap[Function[{key, v}, Module[{ch = chOf[key], y, sr},
      y = If[MemberQ[{"gq", "gg"}, ch], 1/(-4 Xe (1 - eps)), 1/(-4 Xe)];
      sr = Expand[v["ser"]]; sr = Sum[Re[Coefficient[sr, eps, j]/I] eps^j, {j, Exponent[sr + eps^99, eps, Min], v["exactTo"]}];   (* Re per coefficient *)
      sr = Normal[Series[sr y, {eps, 0, v["exactTo"]}]];
      If[MemberQ[{"gq", "gg"}, ch], key, {key[[1]], key[[2]], {key[[3, 1]] - 1, key[[3, 2]], key[[3, 3]], key[[3, 4]]}}] ->
       <|"exactTo" -> v["exactTo"], "ser" -> Table[j -> Coefficient[sr, eps, j], {j, -6, v["exactTo"]}]|>]], tot]];
If[fixOld =!= None, Module[{old = Get[odir <> fixOld]["omegaPrime"], dup = omP},
   Print["fix mode: ", fixOld, ", keys ", Length[old], "; subtracted dirs ", subD, ", added dirs ", addD, "; keys of the change ", Length[dup], ", not in the old file: ", Complement[Keys[dup], Keys[old]]];
   omP = Association[KeyValueMap[Function[{k, v}, With[{dv = Lookup[dup, Key[k], None]}, With[{ex = If[dv === None, v["exactTo"], Min[v["exactTo"], dv["exactTo"]]]},
        k -> <|"exactTo" -> ex, "ser" -> Table[j -> (Lookup[Association[v["ser"]], j, 0] + If[dv === None, 0, Lookup[Association[dv["ser"]], j, 0]]), {j, -6, ex}]|>]]], old]]]];
(* helicity block, exact in eps: sigma [Omega'_raw/(-v^2) - Omega'_UU]/(1 - 2 eps); Omega'_UU = "omegaPrime" of hatqo_<pt>.m *)
uu = Get[odir <> "hatqo_" <> pt <> btag <> ".m"]["omegaPrime"]; omPraw = omP;
Print["keys: raw ", Length[omPraw], ", UU ", Length[uu], "; only raw ", InputForm[Complement[Keys[omPraw], Keys[uu]]], "; only UU ", InputForm[Complement[Keys[uu], Keys[omPraw]]]];
omP = Association[Table[key -> Module[{v = Lookup[omPraw, Key[key], None], u = Lookup[uu, Key[key], None], ex, sv, su, sr},
     ex = Min[If[v === None, Infinity, v["exactTo"]], If[u === None, Infinity, u["exactTo"]]];
     sv = If[v === None, 0, Sum[eps^j Lookup[Association[v["ser"]], j, 0], {j, -6, ex}]]; su = If[u === None, 0, Sum[eps^j Lookup[Association[u["ser"]], j, 0], {j, -6, ex}]];
     sr = If[sv === 0 && su === 0, 0, Normal[Series[sigH[If[chOf[key] === "qp", "qq", "qqbar"]] (sv/mv2 - su)/(1 - 2 eps), {eps, 0, ex}]]];
     <|"exactTo" -> ex, "ser" -> Table[j -> Coefficient[sr, eps, j], {j, -6, ex}]|>], {key, Union[Keys[omPraw], Keys[uu]]}]];
monoOf[m_] := SUNN^m[[1]] Nf^m[[2]] cm1^m[[3]] cm2^m[[4]];
oval[key_, j_] := With[{o = Lookup[omP, Key[key], None]}, If[o === None, {0, True}, {Lookup[Association[o["ser"]], j, 0], j <= o["exactTo"]}]];
chans = Union[chOf /@ Keys[omP]];
res = <||>; worst = <||>;
Do[Module[{kp = Select[Keys[omP], chOf[#] === ch && #[[2]] === p &], ct, mono, R, wst = 0},
   ct = If[ctf === None, None, Lookup[ctf, Key[{ch, p}], None]];
   mono[e_] := Association[(MapAt[# - 8 &, #1, 1] -> #2) & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]];
   If[ct =!= None,
    Do[Module[{c = mono[den[ch] ct[[j + 5]]], ms},
       ms = Union[kp[[All, 3]], Keys[c]];
       Do[With[{o = oval[{ch <> "_UU", p, m}, j]}, If[o[[2]], wst = Max[wst, Abs[N[sig[ch] o[[1]] + Lookup[c, Key[m], 0]]]/Max[1, Abs[N[Lookup[c, Key[m], 0]]]]]]], {m, ms}]], {j, -4, -1}]];
   worst[{ch, p}] = wst;
   R = Total[(With[{o = oval[#, 0]}, If[o[[2]], sig[ch] o[[1]], Indeterminate]] monoOf[#[[3]]]) & /@ kp]/den[ch] + If[ct === None, 0, ct[[5]]];
   res[{ch, p}] = R], {ch, chans}, {p, {"G", "PP"}}];
xh = 1/(1 + s1); pref = (-9)/(128 Pi^4);
hats = Association[Table[ch -> <|"F1" -> pref (-1/2 res[{ch, "G"}] + 2 xh^2 res[{ch, "PP"}]), "F2" -> pref (12 xh^3 res[{ch, "PP"}] - xh res[{ch, "G"}])|>, {ch, chans}]];
Print["largest relative pole residual per {channel, projection}: ", If[ctf === None, "no counterterm file", N[worst, 3]]];
Do[Print[ch, " ", r, ": ", N[hats[ch][r] /. SUNN -> 3, 20]], {ch, chans}, {r, {"F1", "F2"}}];
Put[<|"point" -> {s1, t1, y1}, "boundaryTag" -> btag, "units" -> "alphaS^3 eq^2, Q = mu = 1", "withCT" -> (ctf =!= None), "omegaPrime" -> omP, "hats" -> hats,
   "poleResidual" -> worst, "noMasters" -> noEv, "unplaced" -> Union[unplaced]|>, odir <> "hatqoHH_" <> pt <> btag <> If[fixOld =!= None, Environment["X518_SUF"] /. $Failed -> ".fix", ""] <> ".m"];
Print["done"];

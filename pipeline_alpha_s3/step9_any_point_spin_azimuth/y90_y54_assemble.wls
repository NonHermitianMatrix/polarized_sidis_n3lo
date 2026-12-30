(* y90_y54_assemble.wls (2026-12-24) = y54_assemble.wls with the per-family work in array tasks (see the y90 comment). *)
(* y54_assemble (2026-12-24, notes: T-odd blocks, second part) = y36_assemble for the T-odd blocks (class 6):
     Hgq {4,3} (key gq),  Hqg {3,4} (key qg),  Hgg {3,4} = TS + TA (key gg34),  Hgg {4,3} = TS - TA (key gg43).
   Rows of y24_rows.sh on the sign-weighted family sums of y50_famsum.wls: kf/<F>_t1 (tags gg_TS_sm, gg_TA_sm), kf/<F>_t2 (gq_TM_sm,
   qg_TM_sm).  Masters: Z of the row family (see the comment at zOf).  Block = - (constants of the helicity block of the channel) x
   Sum K Z in the units of the helicity block; the overall sign of a channel is fixed by its poles against the counterterm, so the pole
   residual is printed for both signs, and the poles of the block alone are printed (Hqg {3,4}, Hgg {3,4}: no counterterm at this order).
   Counterterm file <ct dir>/ct9.m with the keys {channel, projection} (optional).  Output hat518TO_<pt>[.btag].m.  Former header follows. *)
(* y36_assemble (2026-12-23, notes 245(i), class 3) = y25_assemble for the helicity blocks HH (reference pairs {4,4}) of all five channels.
   Rows of y24_rows.sh: kf/<F>_h1 (tags qq_HH_sm, qqbar_HH_sm), kf/<F>_h2 (gq_HM_sm, qg_HM_sm; mirror-reduced raw set, equal to the
   raw helicity insertion), kf/<F>_l4 (gg_HS_sm, gg_HA_sm; raw gg = HS - HA, so the rows of gg_HA enter with -1; gg_L22_sm is skipped).
   Spin constants set here: ca = -(1+s)/(1+s+t-s23), cb = (1+t)/(1+s+t-s23).  With the units of UU this gives Omega'_raw; block, exact in
   eps, signs sigma_ch of sigH.m, -v^2 = -(s t + s23)/(1+s+t-s23):
     qq, qqbar: Omega' = sigma [Omega'_raw/(-v^2) - Omega'_UU]/(1 - 2 eps)      (Omega'_UU = "omegaPrime" of hat518_<pt>[.btag].m)
     gq, gg:    Omega' = sigma (1 - eps) Omega'_raw/((1 - 2 eps) (-v^2)),       qg: Omega' = sigma Omega'_raw/((1 - 2 eps) (-v^2)).
   Counterterm ct9.m of y35_ct.sh (<ct dir>; helicity scheme: MS-bar with the first-order helicity restoration on every quark line).
   Output hat518HH_<pt>[.btag].m.  Arguments as x518b.  Former header follows. *)
(* y25_assemble (2026-12-23, notes 245(i), class 4) = y11e_assemble for the linear-gluon sets, env Y25_SET = LI (incoming gluon linear:
   channels gq, gg; reference pairs Hgq {1,2}, Hgg {1,2}) | LO (outgoing gluon linear: qg, gg; Hqg {2,1}, Hgg {2,1}).
   Rows kf/<F>_l1 (gq_LI, qg_LO) and kf/<F>_l2 (gg_LI, gg_LO) of y24_rows.sh are those of the insertion v v, v = q + ca n; ca is set here
   (LI: -(1+s)/(1+s+t-s23), LO: (1+t)/(1+s+t-s23)).  With the same units as UU this gives Omega'_vv; the block is, exact in eps,
     LI: Omega' = (1-eps)/(1-2 eps) [2 (1-eps) Omega'_vv/(-v^2) - Omega'_UU],   LO: Omega' = [2 (1-eps) Omega'_vv/(-v^2) - Omega'_UU]/(1-2 eps),
   -v^2 = -(s t + s23)/(1+s+t-s23), Omega'_UU = "omegaPrime" of hat518_<pt>[.btag].m (same masters, same point).  Counterterm ct9.m of
   y23_ct.sh (<ct dir>).  Output hat518L<set>_<pt>[.btag].m.  Arguments as x518b.  Former header follows. *)
(* y11e_assemble (2026-12-23) = y11d_assemble with the row directory chosen by the row file (see dsel).  Former header follows. *)
(* y11d_assemble (2026-12-23) = y11c_assemble reading the rows of kf/<F>_<ksuf>u (union of the own and the UU system, y12e_k.sh) where they exist.
   Former header follows. *)
(* y11c_assemble (2026-12-23) = y11b_assemble; a row file written on the line (s, t, s23) = point + xln (2, 3, 5) (y12c_k.sh, used when a
   pivot of the trace vanishes at the point for every partial setting) is read at xln = 0.  Former header follows. *)
(* y11b_assemble (2026-12-23) = y11_assemble with the antiquark rows read from kf/<F>_bt.  Former header follows. *)
(* y11_assemble (2026-12-23, notes 245(i)) = y09_assemble with the spin constants kept as labels: the rows of kf/<F>_xs (qq) or kf/<F>_bs
   (qqbar) carry seven exponents (colour, then ca, cb, cc); the three numbers are inserted here at the point and the keys collapse to
   {<ch>_XX, p, colour monomial}.  env Y11_CH = qq | qqbar.  Former header follows. *)
(* y09_assemble (2026-12-23, notes 245(i)) = x518b_assemble for the transversity block: amplitude rows from kf/<F>_xx (y08_xx.sh),
   keys {qq_XX, p, mono}, counterterm ctfc_xx.m (y09_ct), output hat518xx_<pt>.m.  Same masters, units and map F_r.  Original header follows. *)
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
(* y11: channel of the block (env Y11_CH = qq | qqbar), rows kf/<F>_<ksuf> with keys {tag, lab, {SUNN, Nf, cm1, cm2, ca, cb, cc exponents}};
   the spin constants of x81 at the point (Q2 = 1) *)
tagsOK = {"gq_TM_sm", "qg_TM_sm", "gg_TS_sm", "gg_TA_sm"}; otag = "TO"; ctName = "none"; sigH = Get[odir <> "sigH.m"];
spinV = {-(1 + s1)/(1 + s1 + t1 - y1), (1 + t1)/(1 + s1 + t1 - y1), 1}; mv2 = -(s1 t1 + y1)/(1 + s1 + t1 - y1);
Print["T-odd blocks, rows kf/<F>_t1, _t2 with the tags ", tagsOK, ", ca, cb = ", InputForm[spinV[[1 ;; 2]]], ", -v^2 = ", InputForm[mv2], ", signs ", InputForm[sigH]];
(* counterterm from the x471 point directory: ctfc.m (quark, {ch_UU, p, mono} -> {{j, CT/9}}) and hat_gluon_as3_point.m ("CT9": {ch, p} -> {{j, CT/9}}) *)
ctf = If[Length[args] >= 6 && args[[6]] =!= "none", Module[{pd = odir <> args[[6]] <> "/", q, g, c = <||>},
    q = If[FileExistsQ[pd <> ctName], Get[pd <> ctName], <||>]; g = Which[FileExistsQ[pd <> "ct9.m"], Get[pd <> "ct9.m"]["CT9"], FileExistsQ[pd <> "hat_gluon_as3_point.m"], Get[pd <> "hat_gluon_as3_point.m"]["CT9"], True, <||>];
    KeyValueMap[Function[{k, v}, With[{cp = {k[[1]], k[[2]]}},
       c[cp] = Lookup[c, Key[cp], ConstantArray[0, 5]] + Table[Lookup[Association[Rule @@@ v], j, 0], {j, -4, 0}] SUNN^k[[3, 1]] Nf^k[[3, 2]] cm1^k[[3, 3]] cm2^k[[3, 4]]]], q];
    KeyValueMap[(c[#1] = Table[Lookup[Association[Rule @@@ #2], j, 0], {j, -4, 0}]) &, g];
    Print["counterterms read for ", Keys[c]]; c], None];
sgg = If[Length[args] >= 7, ToExpression[args[[7]]], 1]; btag = If[Length[args] >= 8 && args[[8]] =!= "none", "." <> args[[8]], ""];
pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {s1, t1, y1}, "_"], {"/" -> "o", "-" -> "m"}];

toM[f_, s_] := ToExpression[f <> "[" <> s <> "]"];
img = Association[Table[{r[[1]], toM[r[[1]], r[[2]]]} -> {r[[3]], toM[r[[3]], r[[5]]]}, {r, mp}]];
(* masters at (s1, t1): master name -> <|"ser" -> {o -> value}, "exactTo"|> *)
ev = <||>; noEv = {};
Do[With[{f = odir <> "Kfam/" <> F <> "_ev517_" <> pt <> btag <> ".m"}, If[! FileExistsQ[f], AppendTo[noEv, F],
    Module[{e = Get[f], ms = Get[odir <> "Kfam/" <> F <> "_sl_disc.m"]["Masters"]},
     Do[ev[ms[[i]]] = <|"ser" -> Association[Cases[Normal[e["h"]], ({i, o_} -> v_) :> (o -> v)]], "serp" -> Association[Cases[Normal[e["hp"]], ({i, o_} -> v_) :> (o -> v)]], "fam" -> F, "exactTo" -> e["exactI"][i]|>, {i, e["S"]}]]]], {F, fams}];
Print["families ", Length[fams], "; without masters at the point: ", noEv];
(* y54: Z = Y'(pair 1) - Y'(pair 2) of a master in the family of the row.  Pairs of a family: two lines with the same loop part that differ
   by P (positions ascending).  No complete pair: 0.  One complete pair a: zeta_a Im[M/i] (zeta = +1, -1) from the usual master file, also
   when the master is stored in another family.  Both pairs: the transported Z of the own family (Kfam/<F>_ev517_<pt>.todd.m, boundary of
   y51b_zbdry.wls); for the seven two-pair masters of F150 that are stored in F12, F16, P1 the sign of allch_e/todd_mapsign.txt (+1 pair 1 to
   pair 1, -1 exchanged, 0 if the master has a loop relabelling that exchanges its pairs, where Z = 0).  The series are stored as i Z so
   that the step Re[coefficient/i] below returns Z. *)
famsDef = Get[odir <> "allch_e/families.m"]; cXp = {1, 1, -1};
prsOf[F_] := prsOf[F] = With[{fl = famsDef[F]}, Select[Subsets[Range[9], {2}], fl[[#[[1]], 1]] == fl[[#[[2]], 1]] && MemberQ[{cXp, -cXp}, fl[[#[[2]], 2]] - fl[[#[[1]], 2]]] &]];
hasP[F_, m_] := With[{iv = List @@ m}, (iv[[#[[1]]]] > 0 && iv[[#[[2]]]] > 0) & /@ prsOf[F]];
evT = <||>; famT = {};
Do[With[{f = odir <> "Kfam/" <> F <> "_ev517_" <> pt <> ".todd.m"}, If[FileExistsQ[f], AppendTo[famT, F];
    Module[{e = Get[f], ms = Get[odir <> "Kfam/" <> F <> "_sl_disc.m"]["Masters"]},
     Do[evT[ms[[i]]] = <|"ser" -> Association[Cases[Normal[e["h"]], ({i, o_} -> v_) :> (o -> v)]], "serp" -> Association[Cases[Normal[e["hp"]], ({i, o_} -> v_) :> (o -> v)]], "fam" -> F, "exactTo" -> e["exactI"][i]|>, {i, e["S"]}]]]], {F, fams}];
mapSign = Association[(With[{p = StringSplit[#, "|"]}, {p[[1]], toM[p[[1]], p[[2]]]} -> ToExpression[p[[3]]]]) & /@ Select[StringSplit[Import[odir <> "allch_e/todd_mapsign.txt", "Text"], "\n"], StringLength[#] > 0 && ! StringStartsQ[#, "#"] &]];
Print["families with transported Z: ", famT, "; signs for masters stored in another family: ", Length[mapSign]];
imS[hm_, z_] := <|"ser" -> Map[I z Im[#/I] &, hm["ser"]], "serp" -> Map[I z Im[#/I] &, hm["serp"]], "fam" -> hm["fam"], "exactTo" -> hm["exactTo"]|>;
scS[hm_, z_] := <|"ser" -> Map[z # &, hm["ser"]], "serp" -> Map[z # &, hm["serp"]], "fam" -> hm["fam"], "exactTo" -> hm["exactTo"]|>;
zOf[F_, m_] := Module[{h = hasP[F, m], src},
   Which[Count[h, True] == 0, None,
    Count[h, True] == 1, src = Which[KeyExistsQ[ev, m], ev[m], KeyExistsQ[img, {F, m}] && KeyExistsQ[ev, img[{F, m}][[2]]], ev[img[{F, m}][[2]]], True, $Failed];
     If[src === $Failed, $Failed, imS[src, If[h[[1]], 1, -1]]],
    KeyExistsQ[evT, m], evT[m],
    KeyExistsQ[mapSign, {F, m}], With[{sg = mapSign[{F, m}], tm = img[{F, m}][[2]]}, Which[sg == 0, None, KeyExistsQ[evT, tm], scS[evT[tm], sg], True, $Failed]],
    True, $Failed]];
(* tests without new input: (1) on every master of the families famT with one pair the transported Z must be zeta Im[M/i];
   (2) Z = 0 on the masters with a pair-exchanging relabelling (images listed with sign 0) *)
Module[{d1 = 0, n1 = 0, worst = None, d0 = 0},
  KeyValueMap[Function[{m, hz}, With[{F = hz["fam"]}, With[{h = hasP[F, m]}, If[Count[h, True] == 1 && KeyExistsQ[ev, m],
       With[{zt = If[h[[1]], 1, -1], sc = Max[Append[Abs[Values[ev[m]["ser"]]], 10^-30]]}, n1++;
        Do[If[KeyExistsQ[ev[m]["ser"], o] && o <= Min[hz["exactTo"], ev[m]["exactTo"]], With[{dv = Abs[Re[hz["ser"][o]/I] - zt Im[ev[m]["ser"][o]/I]]/sc},
           If[dv > d1, d1 = dv; worst = {m, o}]]], {o, Keys[hz["ser"]]}]]]]]], evT];
  KeyValueMap[Function[{k, sg}, If[sg == 0, With[{tm = img[k][[2]]}, If[KeyExistsQ[evT, tm], d0 = Max[d0, Max[Append[Abs[Values[evT[tm]["ser"]]], 0]]/Max[Append[Abs[Values[ev[tm]["ser"]]], 10^-30]]]]]]], mapSign];
  Print["test (1): transported Z against zeta Im[M/i] on ", n1, " one-pair masters: largest difference relative to the master ", ScientificForm[N[d1, 3]], " at ", InputForm[worst],
   "; test (2): largest |Z|/|M| on the images of the pair-symmetric masters ", ScientificForm[N[d0, 3]]]];
(* K rows: <|key -> <|master -> eps series|>|> per dir *)
ktop = <||>;
readAmp[dir_] := Module[{fl = Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ If[y1 === 1/3, {"amp13_ser6", "amp13_ser4", "amp_ser8", "amp_ser4"}, {"amp_ser8", "amp_ser4"}], FileExistsQ], amap, tab = <||>, top = -99,
    fx = If[y1 === 1/3, Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ {"amp13x_ser6", "amp13x_ser4"}, FileExistsQ], {}]},
   (* x470d: K exact in d at the point (x485) if present: no eps truncation of K *)
   With[{fe = With[{f0 = odir <> "kf/" <> dir <> "/K_ampE_" <> pt <> ".txt", f1 = odir <> "kf/" <> dir <> "/K_ampE_st.txt"}, If[! FileExistsQ[f0] && y1 === 1/3 && FileExistsQ[f1], f1, f0]]}, If[FileExistsQ[fe],
     amap = Get[odir <> "kf/" <> dir <> "/amp_map.m"];
     Scan[Function[hx, Cases[hx, HoldPattern[Set[CO[AMP[p__Integer], m_], e_]] :>
          With[{ev0 = e /. {s -> s1, t -> t1, s23 -> y1, xln -> 0, d -> 4 - 2 eps}}, If[ev0 =!= 0 && MemberQ[tagsOK, amap[[FromDigits[{p}], 1]]], With[{key0 = amap[[FromDigits[{p}]]]}, With[{sf = Times @@ (spinV^Drop[key0[[3]], 4]), kl = Switch[key0[[1]], "gg_TS_sm", {{"gg34", 1}, {"gg43", 1}}, "gg_TA_sm", {{"gg34", 1}, {"gg43", -1}}, _, {{First[StringSplit[key0[[1]], "_"]], 1}}]},
             Do[With[{key = {kk[[1]], key0[[2]], Take[key0[[3]], 4]}}, tab[key] = Lookup[tab, Key[key], <||>]; tab[key][m] = Lookup[tab[key], Key[m], 0] + kk[[2]] sf ev0], {kk, kl}]]]]], Infinity]], ReadList[fe, Hold[Expression]]];
     ktop[dir] = Infinity; Return[tab]]];
   If[fl === {}, Return[None]]; amap = Get[odir <> "kf/" <> dir <> "/amp_map.m"];
   Scan[Function[hx, Cases[hx, HoldPattern[Set[ORDER[CO[AMP[p__Integer], m_], eo_], e_]] :>
        With[{ev0 = e /. {s -> s1, t -> t1, s23 -> y1}, k = Exponent[eo, eps]}, top = Max[top, k]; If[ev0 =!= 0, With[{key = amap[[FromDigits[{p}]]]},
           tab[key] = Lookup[tab, Key[key], <||>]; tab[key][m] = Lookup[tab[key], Key[m], 0] + ev0 eps^k]]], Infinity]],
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
dirsOf[F_] := Select[{F <> "_t1", F <> "_t2"}, DirectoryQ[odir <> "kf/" <> #] &];
(* one family: its three dirs; run in parallel over the families, then merged *)
famC[F_] := Block[{tot = <||>, unplaced = {}, lim = {}, noK = {}, curDir = "", ktop = <||>},
   Do[curDir = dir; With[{tab = readAmp[dir]}, If[tab === None, If[DirectoryQ[odir <> "kf/" <> dir], AppendTo[noK, dir]]]; If[tab =!= None,
      KeyValueMap[Function[{key, row}, KeyValueMap[Function[{m, kser},
          With[{hz = zOf[F, m]}, Which[hz === None, Null, hz === $Failed, AppendTo[unplaced, {dir, m}], True, addTerm[key, kser, hz]]]], row]], tab]]], {dir, dirsOf[F]}];
   <|"tot" -> tot, "unplaced" -> unplaced, "lim" -> lim, "noK" -> noK|>];
(* y90: the per-family work famC runs in array tasks (env Y90_MODE=part, Y90_A = task, Y90_NT = number of tasks: families number
   a, a + NT, .. of the list), each family's result goes to <Y90_DIR>/<family>.wxf; Y90_MODE=final reads them and goes on.
   Reason: the unpolarized assembly at this point took 2 h on 8 cores, about 14 core hours of independent per-family work. *)
famsDo = Complement[fams, noEv]; pdir90 = odir <> Environment["Y90_DIR"] <> "/"; nT90 = ToExpression[Environment["Y90_NT"]]; t90 = AbsoluteTime[];
If[Environment["Y90_MODE"] === "part", Module[{ia = ToExpression[Environment["Y90_A"]], mineF},
   mineF = If[ia > Length[famsDo], {}, famsDo[[ia ;; ;; nT90]]];
   Do[With[{res = famC[fam90], fo = pdir90 <> fam90 <> ".wxf"}, Export[fo <> ".tmp", res, "WXF"]; If[FileExistsQ[fo], DeleteFile[fo]]; RenameFile[fo <> ".tmp", fo];
     Print["  ", fam90, ": keys ", Length[res["tot"]], ", unplaced ", Length[res["unplaced"]], "  [", Round[AbsoluteTime[] - t90], " s]"]], {fam90, mineF}];
   Put[{ia, nT90, mineF}, pdir90 <> "done_" <> ToString[ia] <> ".m"]; Print["part done"]; Exit[0]]];
With[{mk = Table[pdir90 <> "done_" <> ToString[ia] <> ".m", {ia, nT90}]},
  If[! AllTrue[mk, FileExistsQ], Print["FAIL: assembly parts missing: ", Select[Range[nT90], ! FileExistsQ[mk[[#]]] &]]; Exit[1]];
  If[Sort[Flatten[(Get /@ mk)[[All, 3]]]] =!= Sort[famsDo], Print["FAIL: the parts do not cover the families"]; Exit[1]]];
parts = Function[fam90, Import[pdir90 <> fam90 <> ".wxf", "WXF"]] /@ famsDo;
If[! AllTrue[parts, AssociationQ], Print["FAIL: unreadable assembly part"]; Exit[1]];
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
chOf[key_] := key[[1]];
sig = <|"qg" -> 1, "gq" -> -1, "gg34" -> sgg, "gg43" -> sgg|>; den = <|"qg" -> 1, "gq" -> SUNN^2 - 1, "gg34" -> SUNN^2 - 1, "gg43" -> SUNN^2 - 1|>;
gluonIn = {"gq", "gg34", "gg43"}; sigT = <|"gq" -> sigH["gq"], "qg" -> sigH["qg"], "gg34" -> sigH["gg"], "gg43" -> sigH["gg"]|>;
omP = Association[KeyValueMap[Function[{key, v}, Module[{ch = chOf[key], y, sr},
      y = If[MemberQ[gluonIn, ch], 1/(-4 Xe (1 - eps)), 1/(-4 Xe)];
      sr = Expand[v["ser"]]; sr = Sum[Re[Coefficient[sr, eps, j]/I] eps^j, {j, Exponent[sr + eps^99, eps, Min], v["exactTo"]}];   (* Re per coefficient *)
      sr = Normal[Series[sr y, {eps, 0, v["exactTo"]}]];
      If[MemberQ[gluonIn, ch], key, {key[[1]], key[[2]], {key[[3, 1]] - 1, key[[3, 2]], key[[3, 3]], key[[3, 4]]}}] ->
       <|"exactTo" -> v["exactTo"], "ser" -> Table[j -> Coefficient[sr, eps, j], {j, -6, v["exactTo"]}]|>]], tot]];
(* y36: the blocks from the raw functions (omP so far) and, for qq and qqbar, the UU functions of the same point *)
uuK = <||>;   (* y54: no unpolarized part in a T-odd block *)
Print["keys: raw ", Length[omP], ", UU (qq, qqbar) ", Length[uuK], "; raw keys per channel ", InputForm[Tally[Keys[omP][[All, 1]]]], "; qq, qqbar keys only in raw: ",
  InputForm[Complement[Select[Keys[omP], MemberQ[{"qq", "qqbar"}, #[[1]]] &], Keys[uuK]]], "; only in UU: ", InputForm[Complement[Keys[uuK], Keys[omP]]]];
If[! SubsetQ[Keys[sigT], Union[Keys[omP][[All, 1]]]], Print["FAIL: channel without a sign"]; Exit[1]];
omPraw = omP;
omP = Association[Table[key -> Module[{ch = key[[1]], v = Lookup[omPraw, Key[key], None], u, ex, sv, su, sr},
     u = If[MemberQ[{"qq", "qqbar"}, ch], Lookup[uuK, Key[key], None], None];
     ex = Min[If[v === None, Infinity, v["exactTo"]], If[u === None, Infinity, u["exactTo"]]];
     sv = If[v === None, 0, Sum[eps^j Lookup[Association[v["ser"]], j, 0], {j, -6, ex}]]; su = If[u === None, 0, Sum[eps^j Lookup[Association[u["ser"]], j, 0], {j, -6, ex}]];
     sr = If[sv === 0 && su === 0, 0, Normal[Series[-sigT[ch] Switch[ch, "gq" | "gg34" | "gg43", (1 - eps) sv/((1 - 2 eps) mv2), "qg", sv/((1 - 2 eps) mv2)], {eps, 0, ex}]]];
     <|"exactTo" -> ex, "ser" -> Table[j -> Coefficient[sr, eps, j], {j, -6, ex}]|>], {key, Union[Keys[omPraw], Keys[uuK]]}]];
monoOf[m_] := SUNN^m[[1]] Nf^m[[2]] cm1^m[[3]] cm2^m[[4]];
oval[key_, j_] := With[{o = Lookup[omP, Key[key], None]}, If[o === None, {0, True}, {Lookup[Association[o["ser"]], j, 0], j <= o["exactTo"]}]];
chans = Union[chOf /@ Keys[omP]];
res = <||>; worst = <||>;
worstM = <||>; lowP = <||>;
Do[Module[{kp = Select[Keys[omP], chOf[#] === ch && #[[2]] === p &], ct, mono, R, wst = 0, wstM = 0},
   ct = If[ctf === None, None, Lookup[ctf, Key[{ch, p}], None]];
   mono[e_] := Association[(MapAt[# - 8 &, #1, 1] -> #2) & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]];
   If[ct =!= None,
    Do[Module[{c = mono[den[ch] ct[[j + 5]]], ms},
       ms = Union[kp[[All, 3]], Keys[c]];
       Do[With[{o = oval[{ch, p, m}, j]}, If[o[[2]], wst = Max[wst, Abs[N[sig[ch] o[[1]] + Lookup[c, Key[m], 0]]]/Max[1, Abs[N[Lookup[c, Key[m], 0]]]]];
           wstM = Max[wstM, Abs[N[-sig[ch] o[[1]] + Lookup[c, Key[m], 0]]]/Max[1, Abs[N[Lookup[c, Key[m], 0]]]]]]], {m, ms}]], {j, -4, -1}]];
   worst[{ch, p}] = wst; worstM[{ch, p}] = wstM;
   (* the poles of the block alone (largest |coefficient| per order), for the channels whose poles cancel without a counterterm *)
   lowP[{ch, p}] = Table[j -> Max[Append[(Abs[N[oval[#, j][[1]]]] &) /@ kp, 0]], {j, -4, 0}];
   R = Total[(With[{o = oval[#, 0]}, If[o[[2]], sig[ch] o[[1]], Indeterminate]] monoOf[#[[3]]]) & /@ kp]/den[ch] + If[ct === None, 0, ct[[5]]];
   res[{ch, p}] = R], {ch, chans}, {p, {"G", "PP"}}];
xh = 1/(1 + s1); pref = (-9)/(128 Pi^4);
hats = Association[Table[ch -> <|"F1" -> pref (-1/2 res[{ch, "G"}] + 2 xh^2 res[{ch, "PP"}]), "F2" -> pref (12 xh^3 res[{ch, "PP"}] - xh res[{ch, "G"}])|>, {ch, chans}]];
Print["largest relative pole residual per {channel, projection}: ", If[ctf === None, "no counterterm file", N[worst, 3]]];
Print["the same with the opposite overall sign of the block: ", If[ctf === None, "no counterterm file", N[worstM, 3]]];
Print["largest |coefficient| of the block per order (-4 .. 0), without counterterm: ", InputForm[N[lowP, 6]]];
Do[Print[ch, " ", r, ": ", N[hats[ch][r] /. SUNN -> 3, 20]], {ch, chans}, {r, {"F1", "F2"}}];
Put[<|"point" -> {s1, t1, y1}, "boundaryTag" -> btag, "units" -> "alphaS^3 eq^2, Q = mu = 1", "withCT" -> (ctf =!= None), "omegaPrime" -> omP, "omegaPrimeRaw" -> omPraw, "signs" -> sigT, "poleResidualOppositeSign" -> worstM, "blockOrders" -> lowP, "hats" -> hats,
   "poleResidual" -> worst, "noMasters" -> noEv, "unplaced" -> Union[unplaced]|>, odir <> "hat518" <> otag <> "_" <> pt <> btag <> ".m"];
Print["done"];

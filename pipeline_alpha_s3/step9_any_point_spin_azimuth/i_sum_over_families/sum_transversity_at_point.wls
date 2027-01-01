(* sum_transversity_at_point.wls: The same for transversity. *)
(* sum_transversity_at_point (2026-12-23) = y11d_assemble with the row directory chosen by the row file (see dsel).  Former header follows. *)
(* y11d_assemble (2026-12-23) = y11c_assemble reading the rows of kf/<F>_<ksuf>u (union of the own and the UU system, y12e_k.sh) where they exist.
   Former header follows. *)
(* y11c_assemble (2026-12-23) = y11b_assemble; a row file written on the line (s, t, s23) = point + xln (2, 3, 5) (y12c_k.sh, used when a
   pivot of the trace vanishes at the point for every partial setting) is read at xln = 0.  Former header follows. *)
(* y11b_assemble (2026-12-23) = y11_assemble with the antiquark rows read from kf/<F>_bt.  Former header follows. *)
(* y11_assemble (2026-12-23, notes 245(i)) = y09_assemble with the spin constants kept as labels: the rows of kf/<F>_xs (qq) or kf/<F>_bs
   (qqbar) carry seven exponents (colour, then ca, cb, cc); the three numbers are inserted here at the point and the keys collapse to
   {<ch>_XX, p, colour monomial}.  env Y11_CH = qq | qqbar.  Former header follows. *)
(* y09_assemble (2026-12-23, notes 245(i)) = x518b_assemble for the transversity block: amplitude rows from kf/<F>_xx (y08_xx.sh),
   keys {qq_XX, p, mono}, counterterm ctfc_xx.m (transversity_qq_subtraction_terms), output hat518xx_<pt>.m.  Same masters, units and map F_r.  Original header follows. *)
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
chB = Environment["Y11_CH"] /. $Failed -> "qq"; chX = chB <> "_XX";
{ksuf, ctName, otag} = Switch[chB, "qq", {"xs", "ctfc_xx.m", "xx"}, "qqbar", {"bs", "ctfc_xb.m", "xb"}];
(* y11b: the row directories of the antiquark block are kf/<F>_bt (the eleven kf/<F>_bs of 2026-12-23 10:55 were started on incomplete family sums and are not read) *)
If[chB === "qqbar", ksuf = "bt"];
spinV = Module[{bq, aq, QE, kT2, alU, beU}, bq = (1 + s1 - y1 + t1)/(1 + s1); aq = (-(1 + t1)/2 + bq)/((1 + s1)/2);
   QE = (1 + s1 - 2 y1 + t1 - s1 t1)/(2 (1 + s1)); kT2 = QE^2 - (1 + t1)^2/4; alU = (-(1 + t1)/(2 QE))/kT2; beU = 1/QE;
   {-alU aq, bq, beU - alU bq}];
Print["block ", chX, ", rows kf/<F>_", ksuf, ", spin constants {ca, cb, cc} = ", InputForm[spinV]];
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
(* K rows: <|key -> <|master -> eps series|>|> per dir *)
ktop = <||>;
readAmp[dir_] := Module[{fl = Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ If[y1 === 1/3, {"amp13_ser6", "amp13_ser4", "amp_ser8", "amp_ser4"}, {"amp_ser8", "amp_ser4"}], FileExistsQ], amap, tab = <||>, top = -99,
    fx = If[y1 === 1/3, Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ {"amp13x_ser6", "amp13x_ser4"}, FileExistsQ], {}]},
   (* x470d: K exact in d at the point (x485) if present: no eps truncation of K *)
   With[{fe = With[{f0 = odir <> "kf/" <> dir <> "/K_ampE_" <> pt <> ".txt", f1 = odir <> "kf/" <> dir <> "/K_ampE_st.txt"}, If[! FileExistsQ[f0] && y1 === 1/3 && FileExistsQ[f1], f1, f0]]}, If[FileExistsQ[fe],
     amap = Get[odir <> "kf/" <> dir <> "/amp_map.m"];
     Scan[Function[hx, Cases[hx, HoldPattern[Set[CO[AMP[p__Integer], m_], e_]] :>
          With[{ev0 = e /. {s -> s1, t -> t1, s23 -> y1, xln -> 0, d -> 4 - 2 eps}}, If[ev0 =!= 0, With[{key0 = amap[[FromDigits[{p}]]]}, With[{key = {chX, key0[[2]], Take[key0[[3]], 4]}, sf = Times @@ (spinV^Drop[key0[[3]], 4])},
             tab[key] = Lookup[tab, Key[key], <||>]; tab[key][m] = Lookup[tab[key], Key[m], 0] + sf ev0]]]], Infinity]], ReadList[fe, Hold[Expression]]];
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
(* y11e: row directory per family = the first of kf/<F>_<ksuf>v (y12h, chosen exports), kf/<F>_<ksuf>u (y12e, union with UU), kf/<F>_<ksuf>
   that HAS the row file at the point (y11d looked at the done file, which also exists after a failed trace).  A v or u directory
   without rows is reported: its plain directory is then the one with unreduced cut integrals. *)
kfile[dir_] := odir <> "kf/" <> dir <> "/K_ampE_" <> pt <> ".txt";
dsel = Association[Table[F -> SelectFirst[F <> "_" <> ksuf <> # & /@ {"v", "u", ""}, FileExistsQ[kfile[#]] &, F <> "_" <> ksuf], {F, fams}]];
Print["row directories other than kf/<F>_", ksuf, ": ", Select[Values[dsel], ! StringEndsQ[#, "_" <> ksuf] &]];
Print["v or u directories WITHOUT rows (plain directory used): ", Select[Flatten[Table[F <> "_" <> ksuf <> # & /@ {"v", "u"}, {F, fams}]], DirectoryQ[odir <> "kf/" <> #] && ! FileExistsQ[kfile[#]] &]];
dirsOf[F_] := {dsel[F]};
(* one family: its three dirs; run in parallel over the families, then merged *)
famC[F_] := Block[{tot = <||>, unplaced = {}, lim = {}, noK = {}, curDir = "", ktop = <||>},
   Do[curDir = dir; With[{tab = readAmp[dir]}, If[tab === None, If[DirectoryQ[odir <> "kf/" <> dir], AppendTo[noK, dir]]]; If[tab =!= None,
      KeyValueMap[Function[{key, row}, KeyValueMap[Function[{m, kser},
          Which[KeyExistsQ[ev, m], addTerm[key, kser, ev[m]],
           KeyExistsQ[img, {F, m}] && KeyExistsQ[ev, img[{F, m}][[2]]], addTerm[key, kser, ev[img[{F, m}][[2]]]],
           True, AppendTo[unplaced, {dir, m}]]], row]], tab]]], {dir, dirsOf[F]}];
   <|"tot" -> tot, "unplaced" -> unplaced, "lim" -> lim, "noK" -> noK|>];
LaunchKernels[Max[1, ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "2"] - 1]];
DistributeDefinitions[famC, addTerm, low0, readAmp, hlow, dirsOf, ev, img, s1, t1, y1, odir, pt, chX, ksuf, spinV, dsel];
parts = ParallelMap[famC, Complement[fams, noEv], Method -> "FinestGrained"];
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
sig = <|chX -> 1|>; den = <|chX -> 1|>;
omP = Association[KeyValueMap[Function[{key, v}, Module[{ch = chOf[key], y, sr},
      y = If[MemberQ[{"gq", "gg"}, ch], 1/(-4 Xe (1 - eps)), 1/(-4 Xe)];
      sr = Expand[v["ser"]]; sr = Sum[Re[Coefficient[sr, eps, j]/I] eps^j, {j, Exponent[sr + eps^99, eps, Min], v["exactTo"]}];   (* Re per coefficient *)
      sr = Normal[Series[sr y, {eps, 0, v["exactTo"]}]];
      If[MemberQ[{"gq", "gg"}, ch], key, {key[[1]], key[[2]], {key[[3, 1]] - 1, key[[3, 2]], key[[3, 3]], key[[3, 4]]}}] ->
       <|"exactTo" -> v["exactTo"], "ser" -> Table[j -> Coefficient[sr, eps, j], {j, -6, v["exactTo"]}]|>]], tot]];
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
       Do[With[{o = oval[{ch, p, m}, j]}, If[o[[2]], wst = Max[wst, Abs[N[sig[ch] o[[1]] + Lookup[c, Key[m], 0]]]/Max[1, Abs[N[Lookup[c, Key[m], 0]]]]]]], {m, ms}]], {j, -4, -1}]];
   worst[{ch, p}] = wst;
   R = Total[(With[{o = oval[#, 0]}, If[o[[2]], sig[ch] o[[1]], Indeterminate]] monoOf[#[[3]]]) & /@ kp]/den[ch] + If[ct === None, 0, ct[[5]]];
   res[{ch, p}] = R], {ch, chans}, {p, {"G", "PP"}}];
xh = 1/(1 + s1); pref = (-9)/(128 Pi^4);
hats = Association[Table[ch -> <|"F1" -> pref (-1/2 res[{ch, "G"}] + 2 xh^2 res[{ch, "PP"}]), "F2" -> pref (12 xh^3 res[{ch, "PP"}] - xh res[{ch, "G"}])|>, {ch, chans}]];
Print["largest relative pole residual per {channel, projection}: ", If[ctf === None, "no counterterm file", N[worst, 3]]];
Do[Print[ch, " ", r, ": ", N[hats[ch][r] /. SUNN -> 3, 20]], {ch, chans}, {r, {"F1", "F2"}}];
Put[<|"point" -> {s1, t1, y1}, "boundaryTag" -> btag, "units" -> "alphaS^3 eq^2, Q = mu = 1", "withCT" -> (ctf =!= None), "omegaPrime" -> omP, "hats" -> hats,
   "poleResidual" -> worst, "noMasters" -> noEv, "unplaced" -> Union[unplaced]|>, odir <> "hat518" <> otag <> "_" <> pt <> btag <> ".m"];
Print["done"];

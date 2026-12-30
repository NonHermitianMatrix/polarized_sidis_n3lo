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
{s1, t1} = ToExpression /@ args[[1 ;; 2]]; fams = ReadList[odir <> args[[3]], String];
mp = Select[StringSplit[#, "|"] & /@ StringSplit[Import[odir <> args[[4]], "Text"], "\n"], Length[#] == 5 && #[[3]] =!= "NONE" &];
(* counterterm from the x471 point directory: ctfc.m (quark, {ch_UU, p, mono} -> {{j, CT/9}}) and hat_gluon_as3_point.m ("CT9": {ch, p} -> {{j, CT/9}}) *)
ctf = If[Length[args] >= 5 && args[[5]] =!= "none", Module[{pd = odir <> args[[5]] <> "/", q, g, c = <||>},
    q = If[FileExistsQ[pd <> "ctfc.m"], Get[pd <> "ctfc.m"], <||>]; g = If[FileExistsQ[pd <> "hat_gluon_as3_point.m"], Get[pd <> "hat_gluon_as3_point.m"]["CT9"], <||>];
    KeyValueMap[Function[{k, v}, With[{cp = {StringReplace[k[[1]], "_UU" -> ""], k[[2]]}},
       c[cp] = Lookup[c, Key[cp], ConstantArray[0, 5]] + Table[Lookup[Association[Rule @@@ v], j, 0], {j, -4, 0}] SUNN^k[[3, 1]] Nf^k[[3, 2]] cm1^k[[3, 3]] cm2^k[[3, 4]]]], q];
    KeyValueMap[(c[#1] = Table[Lookup[Association[Rule @@@ #2], j, 0], {j, -4, 0}]) &, g];
    Print["counterterms read for ", Keys[c]]; c], None];
sgg = If[Length[args] >= 6, ToExpression[args[[6]]], 1];
pt = StringReplace[ToString[InputForm[s1]] <> "_" <> ToString[InputForm[t1]], {"/" -> "o", "-" -> "m"}];
toM[f_, s_] := ToExpression[f <> "[" <> s <> "]"];
img = Association[Table[{r[[1]], toM[r[[1]], r[[2]]]} -> {r[[3]], toM[r[[3]], r[[5]]]}, {r, mp}]];
(* masters at (s1, t1): master name -> <|"ser" -> {o -> value}, "exactTo"|> *)
ev = <||>; noEv = {};
Do[With[{f = odir <> "Kfam/" <> F <> "_ev469_" <> pt <> ".m"}, If[! FileExistsQ[f], AppendTo[noEv, F],
    Module[{e = Get[f], ms = Get[odir <> "Kfam/" <> F <> "_sl_disc.m"]["Masters"]},
     Do[ev[ms[[i]]] = <|"ser" -> Association[Cases[Normal[e["h"]], ({i, o_} -> v_) :> (o -> v)]], "exactTo" -> e["exactTo"]|>, {i, e["S"]}]]]], {F, fams}];
Print["families ", Length[fams], "; without masters at the point: ", noEv];
(* K rows: <|key -> <|master -> eps series|>|> per dir *)
readAmp[dir_] := Module[{fl = Select[odir <> "kf/" <> dir <> "/K_" <> # <> ".txt" & /@ {"amp13_ser4", "amp_ser8", "amp_ser4"}, FileExistsQ], amap, tab = <||>},
   If[fl === {}, Return[None]]; amap = Get[odir <> "kf/" <> dir <> "/amp_map.m"];
   Scan[Function[hx, Cases[hx, HoldPattern[Set[ORDER[CO[AMP[p__Integer], m_], eo_], e_]] :>
        With[{ev0 = e /. {s -> s1, t -> t1, s23 -> 1/3}, k = Exponent[eo, eps]}, If[ev0 =!= 0, With[{key = amap[[FromDigits[{p}]]]},
           tab[key] = Lookup[tab, Key[key], <||>]; tab[key][m] = Lookup[tab[key], Key[m], 0] + ev0 eps^k]]], Infinity]],
    ReadList[First[fl], Hold[Expression]]]; tab];
(* omega per key: series in eps with exactness *)
tot = <||>; unplaced = {};
addTerm[key_, kser_, hm_] /; key[[1]] === "qq_UU_v3" := Null;   (* item 242 / x206: exact copy of qq_UU, dropped *)
addTerm[key_, kser_, hm_] := Module[{old = Lookup[tot, Key[key], <|"ser" -> 0, "exactTo" -> Infinity|>], kmin, ex},
   kmin = Exponent[kser + eps^99, eps, Min];
   ex = Min[4, hm["exactTo"] + kmin, 4 + Min[Keys[hm["ser"]]]];
   tot[key] = <|"ser" -> old["ser"] + Expand[kser Sum[eps^o hm["ser"][o], {o, Keys[hm["ser"]]}]], "exactTo" -> Min[old["exactTo"], ex]|>];
Do[Do[With[{tab = readAmp[dir]}, If[tab =!= None,
     KeyValueMap[Function[{key, row}, KeyValueMap[Function[{m, kser},
         Which[KeyExistsQ[ev, m], addTerm[key, kser, ev[m]],
          KeyExistsQ[img, {F, m}] && KeyExistsQ[ev, img[{F, m}][[2]]], addTerm[key, kser, ev[img[{F, m}][[2]]]],
          True, AppendTo[unplaced, {dir, m}]]], row]], tab]]], {dir, {F, F <> "_g1", F <> "_g2"}}], {F, Complement[fams, noEv]}];
Print["keys ", Length[tot], "; K masters without values (no discontinuity or not placed): ", Length[Union[unplaced]]];
(* units *)
nY = 16; Xe = (1 - 2 eps) (1 - 3 eps) (1 - 3 eps/2) Gamma[1 - 2 eps] Gamma[1 - 3 eps]/(Exp[2 EulerGamma eps] Gamma[1 - eps]^3);
chOf[key_] := StringReplace[key[[1]], "_UU" -> ""];
sig = <|"qq" -> 1, "qqbar" -> 1, "qg" -> 1, "gq" -> -1, "gg" -> sgg|>; den = <|"qq" -> 1, "qqbar" -> 1, "qg" -> 1, "gq" -> SUNN^2 - 1, "gg" -> SUNN^2 - 1|>;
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
       Do[With[{o = oval[{ch <> "_UU", p, m}, j]}, If[o[[2]], wst = Max[wst, Abs[N[sig[ch] o[[1]] + Lookup[c, Key[m], 0]]]/Max[1, Abs[N[Lookup[c, Key[m], 0]]]]]]], {m, ms}]], {j, -4, -1}]];
   worst[{ch, p}] = wst;
   R = Total[(With[{o = oval[#, 0]}, If[o[[2]], sig[ch] o[[1]], Indeterminate]] monoOf[#[[3]]]) & /@ kp]/den[ch] + If[ct === None, 0, ct[[5]]];
   res[{ch, p}] = R], {ch, chans}, {p, {"G", "PP"}}];
xh = 1/(1 + s1); pref = (-9)/(128 Pi^4);
hats = Association[Table[ch -> <|"F1" -> pref (-1/2 res[{ch, "G"}] + 2 xh^2 res[{ch, "PP"}]), "F2" -> pref (12 xh^3 res[{ch, "PP"}] - xh res[{ch, "G"}])|>, {ch, chans}]];
Print["largest relative pole residual per {channel, projection}: ", If[ctf === None, "no counterterm file", N[worst, 3]]];
Do[Print[ch, " ", r, ": ", N[hats[ch][r] /. SUNN -> 3, 12]], {ch, chans}, {r, {"F1", "F2"}}];
Put[<|"point" -> {s1, t1, 1/3}, "units" -> "alphaS^3 eq^2, Q = mu = 1", "withCT" -> (ctf =!= None), "omegaPrime" -> omP, "hats" -> hats,
   "poleResidual" -> worst, "noMasters" -> noEv, "unplaced" -> Union[unplaced]|>, odir <> "hat470_" <> pt <> ".m"];
Print["done"];

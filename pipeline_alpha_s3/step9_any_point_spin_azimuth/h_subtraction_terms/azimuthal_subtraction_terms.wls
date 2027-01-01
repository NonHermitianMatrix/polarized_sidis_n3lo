(* azimuthal_subtraction_terms.wls: Sum. *)
(* z_ct (2026-12-28) = helicity_subtraction_terms for the z sets (env ZSET): lines of z_ctline, CT_1 of z_ct1; the lines z<-z only next to helicity kernels.  Output $CTOUT/ct9.m.
   Former header follows. *)
(* helicity_subtraction_terms (2026-12-23, notes 245(i), class 3) = subtraction_terms_more_digits / linear_gluon_subtraction_terms for the helicity blocks HH of all five channels: lines of y35_ctline,
   CT_1 of helicity_subtraction_double_poles (ct1H.m).  The lines "z<-z" (eps term of the quark-quark kernel, first-order helicity restoration) enter with the
   weight eps next to every line "u<-u".  Output $CTOUT/ct9.m ("CT9", all five channels).  Former header follows. *)
(* linear_gluon_subtraction_terms (2026-12-23, notes 245(i), class 4) = subtraction_terms_more_digits for the linear-gluon blocks, env CTSET = LI | LO: lines of linear_gluon_subtraction_line, CT_1 of
   linear_gluon_subtraction_double_poles (ct1L.m); the lines with a transition between the linear gluon and a quark are absent.  Output $CTOUT/ct9.m ("CT9"). *)
(* subtraction_terms (2026-12-24, notes 245(i)): counterterms of all five channels at a point from the quadrature lines of x520 (numbers), replacing
   x471b_ctfc (= x222c) and the counterterm part of x471b_gct (= x432b):
     CT = (2 b0/eps) omega_2 - (1/eps) Sum_lines w L + CT_1,
   omega_2 = "w2" of the first line of the channel (sign of the channel included), lines as x222c / x432b, CT_1 from ct1x.m / ct1g.m (exact, small).
   env CTDIR (ct1x.m, ct1g.m, libraries), CTOUT (ctl/ of x520; outputs).
   output $CTOUT/ctfc.m = <|{ch_UU, p, mono} -> {{order, CT/9}..}|> (qq, qqbar; format of x222c) and
          $CTOUT/ct9.m  = <|"CT9" -> <|{ch, p} -> {{order, CT/9}..}|>|> (qg, gq, gg; format of the "CT9" entry of hat_gluon_as3_point.m).
   If the files of the word route exist in CTDIR, the largest difference to them is printed. *)
$HistoryLength = 0; odir = Environment["CTDIR"]; wdir = Environment["CTOUT"]; $MaxExtraPrecision = 4000;
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"]; Get[odir <> "word_integrator.m"];
(* x528 = x521 with env CTDIG = requested digits (default 38): lines from subtraction_line_more_digits with the same CTDIG, CT_1 words evaluated to dg + 60 digits (at least 150) *)
dg = ToExpression[Environment["CTDIG"] /. $Failed -> "38"];
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, Max[400, dg + 200]]], Max[150, dg + 60]];
ser[l_, o0_] := Sum[l[[i]] eps^(o0 + i - 1), {i, Length[l]}];
mono[e_] := Association[(MapAt[# - 8 &, #1, 1] -> #2) & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]];
Get[odir <> "azimuthal_sets.m"]; setN = Environment["ZSET"]; {kI, kO} = zker[setN];
ctn = "ct1z_" <> setN <> ".m";
spec = <|"qq" -> {ctn, {{"in_u_u_qq", 1}, {"in_z_z_qq", eps}, {"in_g_u_gq", 1}, {"out_u_u_qq", 1}, {"out_z_z_qq", eps}, {"out_u_g_qg", 1}}},
   "qqbar" -> {ctn, {{"in_u_u_qqbar", 1}, {"in_z_z_qqbar", eps}, {"in_g_u_gq", 1}, {"out_u_u_qqbar", 1}, {"out_z_z_qqbar", eps}, {"out_u_g_qg", 1}}},
   "qp" -> {ctn, {{"in_u_u_qp", 1}, {"in_z_z_qp", eps}, {"in_g_u_gq", cm2}, {"out_u_u_qp", 1}, {"out_z_z_qp", eps}, {"out_u_g_qg", 1}}},
   "qpb" -> {ctn, {{"in_u_u_qpb", 1}, {"in_z_z_qpb", eps}, {"in_g_u_gq", cm2}, {"out_u_u_qpb", 1}, {"out_z_z_qpb", eps}, {"out_u_g_qg", 1}}},
   "qqS" -> {ctn, {{"in_u_u_qqS", 1}, {"in_z_z_qqS", eps}, {"out_u_u_qqS", 1}, {"out_z_z_qqS", eps}}},
   "qbS" -> {ctn, {{"in_u_u_qbS", 1}, {"in_z_z_qbS", eps}, {"out_u_u_qbS", 1}, {"out_z_z_qbS", eps}}},
   "qg" -> {ctn, {{"in_u_u_qg", 1}, {"in_z_z_qg", eps}, {"in_g_u_gg", 1}, {"out_g_g_qg", 1}, {"out_g_u_qall", 1}}},
   "gq" -> {ctn, {{"in_g_g_gq", 1}, {"in_u_g_allq", 1}, {"out_u_u_gq", 1}, {"out_z_z_gq", eps}, {"out_u_g_gg", 1}}},
   "gg" -> {ctn, {{"in_g_g_gg", 1}, {"in_u_g_qg", 2 (1 + cm2)}, {"out_g_g_gg", 1}, {"out_g_u_gq", 2 (1 + cm2)}}}|>;
spec = Map[{#[[1]], Select[#[[2]], Function[l, ! (StringStartsQ[l[[1]], "in_z"] && kI =!= "H") && ! (StringStartsQ[l[[1]], "out_z"] && kO =!= "H") && zokK[If[StringStartsQ[l[[1]], "in"], kI, kO], With[{p = StringSplit[l[[1]], "_"]}, p[[2]] <> "<-" <> p[[3]]] /. "z<-z" -> "u<-u"]]]} &, KeyTake[spec, Keys[zcomb[setN]]]];
Print["lines: ", InputForm[spec]];
ct1f = Association[# -> If[FileExistsQ[odir <> #], Get[odir <> #], <||>] & /@ {ctn}];
ctv = <||>;
Do[Module[{files, rs, L, w2, c1, ct},
   files = (wdir <> "ctl/" <> #[[1]] <> "_" <> p <> ".m" &) /@ spec[ch][[2]];
   If[! AllTrue[files, FileExistsQ] || ! KeyExistsQ[ct1f[spec[ch][[1]]], ch], Print[ch, " ", p, ": missing ", Select[files, ! FileExistsQ[#] &]]; Continue[]];
   rs = Get /@ files;
   L = Total[MapThread[#2 ser[#1["total"], Min[#1["ords"]]] &, {rs, spec[ch][[2, All, 2]]}]];
   w2 = rs[[1]]["w2"];
   c1 = With[{c0 = ct1f[spec[ch][[1]]][ch][p]["CT1"]}, If[c0 === {0, 0, 0}, c0, gNum[c0]]];
   ct = Expand[2 kb0/eps ser[w2, -3] - L/eps + ser[c1, -2]];
   ctv[{ch, p}] = Table[{k, Total[KeyValueMap[Re[#2] SUNN^#1[[1]] Nf^#1[[2]] cm1^#1[[3]] cm2^#1[[4]] &, mono[Chop[Coefficient[ct, eps, k]/9, 10^-(dg + 12)]]]]}, {k, -4, 0}];
   Print[ch, " ", p, ": CT/9 eps^-4..0 per monomial: ", InputForm[(N[mono[#[[2]]], 14] &) /@ ctv[{ch, p}]]]], {ch, Keys[spec]}, {p, zprj[setN]}];
Put[<|"CT9" -> ctv|>, wdir <> "ct9.m"];
Print["done"];

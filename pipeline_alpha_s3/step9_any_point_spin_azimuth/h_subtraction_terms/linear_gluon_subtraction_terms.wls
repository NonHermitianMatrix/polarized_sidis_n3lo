(* linear_gluon_subtraction_terms.wls: One linear gluon: sum. *)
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
setN = Environment["CTSET"];
spec = If[setN === "LI",
   <|"gq" -> {"ct1L.m", {{"in_gL_gL_gq", 1}, {"out_u_u_gq", 1}, {"out_u_g_gg", 1}}},
     "gg" -> {"ct1L.m", {{"in_gL_gL_gg", 1}, {"out_g_g_gg", 1}, {"out_g_u_gq", 2 (1 + cm2)}}}|>,
   <|"qg" -> {"ct1L.m", {{"in_u_u_qg", 1}, {"in_g_u_gg", 1}, {"out_gL_gL_qg", 1}}},
     "gg" -> {"ct1L.m", {{"in_g_g_gg", 1}, {"in_u_g_qg", 2 (1 + cm2)}, {"out_gL_gL_gg", 1}}}|>];
ct1f = Association[# -> If[FileExistsQ[odir <> #], Get[odir <> #], <||>] & /@ {"ct1L.m"}];
ctv = <||>;
Do[Module[{files, rs, L, w2, c1, ct},
   files = (wdir <> "ctl/" <> #[[1]] <> "_" <> p <> ".m" &) /@ spec[ch][[2]];
   If[! AllTrue[files, FileExistsQ] || ! KeyExistsQ[ct1f[spec[ch][[1]]], ch], Print[ch, " ", p, ": missing ", Select[files, ! FileExistsQ[#] &]]; Continue[]];
   rs = Get /@ files;
   L = Total[MapThread[#2 ser[#1["total"], Min[#1["ords"]]] &, {rs, spec[ch][[2, All, 2]]}]];
   w2 = rs[[1]]["w2"];
   c1 = gNum[ct1f[spec[ch][[1]]][ch][p]["CT1"]];
   ct = Expand[2 kb0/eps ser[w2, -3] - L/eps + ser[c1, -2]];
   ctv[{ch, p}] = Table[{k, Total[KeyValueMap[Re[#2] SUNN^#1[[1]] Nf^#1[[2]] cm1^#1[[3]] cm2^#1[[4]] &, mono[Chop[Coefficient[ct, eps, k]/9, 10^-(dg + 12)]]]]}, {k, -4, 0}];
   Print[ch, " ", p, ": CT/9 eps^-4..0 per monomial: ", InputForm[(N[mono[#[[2]]], 14] &) /@ ctv[{ch, p}]]]], {ch, Keys[spec]}, {p, {"G", "PP"}}];
out = <||>;
Do[If[KeyExistsQ[ctv, {ch, p}], Do[KeyValueMap[(out[{ch <> "_UU", p, #1}] = Append[Lookup[out, Key[{ch <> "_UU", p, #1}], {}], {c[[1]], #2}]) &, mono[c[[2]]]], {c, ctv[{ch, p}]}]],
  {ch, {"qq", "qqbar"}}, {p, {"G", "PP"}}];
Put[out, wdir <> "ctfc.m"];
Put[<|"CT9" -> KeySelect[ctv, MemberQ[{"qg", "gq", "gg"}, #[[1]]] &]|>, wdir <> "ct9.m"];
(* comparison with the word route, if present *)
dmax[a_, b_] := Max[Append[Abs[Values[mono[a - b]]], 0]]/Max[Append[Abs[Values[mono[a]]], 1]];
If[FileExistsQ[odir <> "ctfc.m"], With[{old = Get[odir <> "ctfc.m"]},
   Print["quark, against ctfc.m of the word route: keys ", Length[old], " / ", Length[out], ", largest relative difference ",
    ScientificForm[N[Max[Table[With[{a = Association[Rule @@@ old[key]], b = Association[Rule @@@ Lookup[out, Key[key], {}]]},
         Max[Table[Abs[Lookup[a, k, 0] - Lookup[b, k, 0]]/Max[1, Abs[Lookup[a, k, 0]]], {k, -4, 0}]]], {key, Union[Keys[old], Keys[out]]}]], 5], 3]]]];
If[FileExistsQ[odir <> "hat_gluon_as3_point.m"], With[{old = Get[odir <> "hat_gluon_as3_point.m"]["CT9"]},
   Do[If[KeyExistsQ[ctv, key], Print["gluon ", key, ", against CT9 of the word route, eps^-4..0: ",
       InputForm[N[Table[dmax[old[key][[i, 2]], ctv[key][[i, 2]]], {i, 5}], 3]]]], {key, Keys[old]}]]];
Print["done"];

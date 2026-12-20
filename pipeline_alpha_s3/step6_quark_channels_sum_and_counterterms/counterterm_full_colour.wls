(* x222c_ctfc = x222b with the words evaluated at 300 digits (cancellation of ~110 digits between word coefficients).
   x222b_ctfc = x222_ctfc with $MaxExtraPrecision raised for the numerical values.
   x222_ctfc (2026-12-14, notes items 242(b),(o)): full-colour counterterm of qq_UU and qqbar_UU at (3, -1/2, 1/3), assembled from
     omega_2 at the point (w2G.m, eps^-1..1), the line convolutions (ctl/*.m from x220b, eps^-3..1) and the omega_1 part (ct1x.m, eps^-2..0):
     CT = (2 b0/eps) omega_2 - (1/eps) [(P_in + P_out) (x) omega_2] + CT_1.
   Prints CT/9 per {SUNN, Nf, cm1, cm2} monomial (exponents as in Kfam/sum206.m) and, where Omega is exact, Omega + CT/9 (item 240(c): must vanish
   at the pole orders).  Output nnlo/ctfc.m = <|{ch_UU, p, mono} -> {{order, CT/9}..}|> *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
$MaxExtraPrecision = 4000;   (* x223b: the exact G3 coefficients contain nested algebraic numbers that cancel to ~70 digits; at the default 50 N loses all digits *)
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"]; Get[odir <> "word_integrator.m"];
(* x223b/x222b: the exact coefficients of different words cancel by ~110 digits; evaluate the words at 300 digits *)
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 400]], 300];
w2G = Get[odir <> "w2G.m"]["w2"]; ct1 = Get[odir <> "ct1x.m"];
lines = <|"qq" -> {"in_u_u_qq", "in_g_u_gq", "out_u_u_qq", "out_u_g_qg"}, "qqbar" -> {"in_u_u_qqbar", "in_g_u_gq", "out_u_u_qqbar", "out_u_g_qg"}|>;
ser[l_, o0_] := Sum[l[[i]] eps^(o0 + i - 1), {i, Length[l]}];
mono[e_] := Association[(MapAt[# - 8 &, #1, 1] -> #2) & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]];
om = If[FileExistsQ[odir <> "Kfam/sum206.m"], Get[odir <> "Kfam/sum206.m"], <||>];
out = <||>;
Do[Module[{L, files, ct, cto},
   files = (odir <> "ctl/" <> # <> "_" <> p <> ".m" &) /@ lines[ch];
   If[! AllTrue[files, FileExistsQ], Print[ch, " ", p, ": missing ", Select[files, ! FileExistsQ[#] &]]; Continue[]];
   L = Total[(With[{r = Get[#]}, ser[r["total"], Min[r["ords"]]]] &) /@ files];
   ct = 2 kb0/eps ser[w2G[{ch, p}], -1] - L/eps + ser[ct1[ch][p]["CT1"], -2];
   cto = Table[{k, Coefficient[Expand[ct], eps, k]/9}, {k, -4, 0}];
   Do[With[{m = mono[gNum[c[[2]]]]}, KeyValueMap[(out[{ch <> "_UU", p, #1}] = Append[Lookup[out, Key[{ch <> "_UU", p, #1}], {}], {c[[1]], #2}]) &, m]], {c, cto}];
   Print[ch, " ", p, ": CT/9 eps^-4..0 per monomial:"];
   Do[If[key[[1]] === ch <> "_UU" && key[[2]] === p,
     Print["  ", key[[3]], ": ", InputForm[N[out[key], 12]], "  (precision ", Min[Precision /@ Flatten[out[key]]], ")",
      If[KeyExistsQ[om, key], With[{o = om[key]}, "   Omega+CT/9 at exact orders: " <> ToString[InputForm[N[Select[({#[[1]], Re[Lookup[Association[Rule @@@ o["ser"]], #[[1]], 0]/I] + #[[2]]} &) /@ out[key], #[[1]] <= o["exactTo"] &], 8]]]],
       "   (no Omega)"]]], {key, Keys[out]}]],
  {ch, Keys[lines]}, {p, {"G", "PP"}}];
Put[out, odir <> "ctfc.m"];
Print["done"];

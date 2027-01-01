(* helicity_standard_msbar.wls: Helicity results in the standard MSbar scheme. *)
(* helicity_standard_msbar (2026-12-28): helicity hats in the standard MSbar scheme, second-order scheme term included; no integral.
   CT_1 -> CT_1 + z2 (x) omega_1 at eps^0 (header of helicity_scheme_second_order.m), omega_1 = Born delta(s23) shape, so at s23 > 0 the term is the product
     z2(x0) x0^(n-1) Born(x0 line)/Jacobian   on the incoming line (x0 = xs) and on the detected line (x0 = zs, time-like z2),
   with the flavour table "P1in", "P1out" of helicity_subtraction_double_poles / flavour_change_helicity_subtraction_double_poles.  The term does not depend on the scales at this order.
   usage: helicity_standard_msbar.wls <s> <t> <s23>.  Output hatz2_<pt>.m = <|"HH" -> <|ch -> <|"F1","F2" -> ..|>|>, "HH flavour change" -> ..|> (to be added to the hats);
   check (exact property of an anticommuting gamma5): valence part, qq minus q -> q' at equal charges, HH + z2 term = UU; qqbar the same with the sign -1. *)
$HistoryLength = 0; D0 = "/path/to/workdir/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{sv, tv, mv} = ToExpression /@ args[[1 ;; 3]]; pt = StringReplace[StringRiffle[ToString[InputForm[#]] & /@ {sv, tv, mv}, "_"], {"/" -> "o", "-" -> "m"}];
Get[D0 <> "splitting_kernels_with_gluon_nlo.m"]; Get[D0 <> "helicity_scheme_second_order.m"]; sigH = Get[D0 <> "helicity_signs.m"]; bfc = Get[D0 <> "born_fc_HH.m"];
xs = -tv/(mv - tv); zs = (sv - mv)/sv; nx = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>;
cfB = <|"qq" -> 2 kCF, "qg" -> 2 kCF, "gq" -> 1|>; sB = <|"qq" -> 1, "qg" -> 1, "gq" -> -1|>;
bsh[ch_, p_] := bsh[ch, p] = Factor[Together[9 I sB[ch] sigH["B_" <> ch] bfc[ch][p]/cfB[ch]]];
Bf[ch_, p_][ss_, tt_] := bsh[ch, p] /. {s -> ss, t -> tt, eps -> 0};
inE[f_, ch_, p_] := f[xs] xs^(nx[p][[1]] - 1) Bf[ch, p][xs (sv + 1) - 1, tv]/(mv - tv);
outE[f_, ch_, p_] := f[zs] zs^(nx[p][[2]] - 1) Bf[ch, p][sv, (tv + 1)/zs - 1]/sv;
tab = <|"HH" -> <|"qq" -> {{{"u<-u", "qq", 1}}, {{"u<-u", "qq", 1}}}, "qqbar" -> {{{"ub<-u", "qq", 1}}, {{"ub<-u", "qq", 1}}},
     "qg" -> {{{"u<-u", "qg", 1}, {"ub<-u", "qg", 1}, {"ps", "qg", 2 cm2}}, {}}, "gq" -> {{}, {{"u<-u", "gq", 1}, {"ub<-u", "gq", 1}, {"ps", "gq", 2 cm2}}}, "gg" -> {{}, {}}|>,
   "HH flavour change" -> <|"qp" -> {{{"ps", "qq", cm2}}, {{"ps", "qq", 1}}}, "qpb" -> {{{"ps", "qq", cm2}}, {{"ps", "qq", 1}}}|>|>;
xh = 1/(1 + sv); pref = (-9)/(128 Pi^4);
fmap[g_, pp_] := <|"F1" -> pref (-1/2 g + 2 xh^2 pp), "F2" -> pref (12 xh^3 pp - xh g)|>;
dR[l_, p_] := (Sum[e[[3]] cfB[e[[2]]] inE[z2f["in"][e[[1]]], e[[2]], p], {e, l[[1]]}] + Sum[e[[3]] cfB[e[[2]]] outE[z2f["out"][e[[1]]], e[[2]], p], {e, l[[2]]}])/9;
out = Map[Function[l, fmap[dR[l, "G"], dR[l, "PP"]]], tab, {2}];
Put[out, D0 <> "hatz2_" <> pt <> ".m"];
num[e_] := Module[{n = N[Expand[e], 20]}, If[! FreeQ[n, Complex], Print["FAIL: imaginary part"]; Exit[1]]; n];
Do[Print[b, " ", ch, " z2 term, N = 3: ", InputForm[N[num[Values[out[b][ch]] /. SUNN -> 3], 12]]], {b, Keys[out]}, {ch, Keys[out[b]]}];
rd[f_, bt_] := With[{g = Select[{D0 <> f <> pt <> bt <> ".m", D0 <> f <> pt <> ".m"}, FileExistsQ]}, If[g === {}, None, Get[First[g]]["hats"]]];
{uu, hh, uo, ho} = {rd["hat518_", ".hz100c"], rd["hat518HH_", ".hz100c"], rd["hatqo_", ""], rd["hatqoHH_", ""]};
If[! MemberQ[{uu, hh, uo, ho}, None], one = {cm1 -> 1, cm2 -> 1};
  Do[Module[{val, u, h, d, co}, val[a_, b_] := Expand[(a[c[[1]]][r]) - (b[c[[2]]][r] /. one)];
     co[e_] := Association[CoefficientRules[Expand[SUNN^8 N[e, 30]], {SUNN, Nf, cm1, cm2}]];
     u = co[c[[3]] val[uu, uo]]; h = co[val[hh, ho]]; d = co[val[out["HH"], out["HH flavour change"]]];
     Print["valence ", c[[1]], " ", r, ":  max |UU| ", N[Max[Abs[Values[u]]], 4], ",  |HH - UU| without z2 ", N[Max[Abs[Values[Merge[{h, -u}, Total]]]], 4],
      ",  with z2 ", N[Max[Abs[Values[Merge[{h, d, -u}, Total]]]], 4]]], {c, {{"qq", "qp", 1}, {"qqbar", "qpb", -1}}}, {r, {"F1", "F2"}}]];
Print["done"];

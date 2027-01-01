(* azimuthal_sets.m: Definition of the azimuthal, lepton-spin and Z, W sets. *)
(* azimuthal_sets.m (2026-12-28): the block table of the z chain (azimuthal projections PK, KK; polarized lepton EP, EK); read by z1_K1pt, z_born, z_ct1, z_ctline,
   z_ct, z_asm.  zcomb[set][ch] = {{raw set, coefficient}, ..}: the physical block as a combination of raw insertions, exact in eps; mv = -v^2 = -(s t + s23)/(1+s+t-s23)
   (constant along both collinear lines); the same list is used for the Born, one-loop and two-loop functions.  Signs of the helicity insertions: helicity_signs.m
   (incoming gluon -1, detected gluon -1, detected antiquark -1, relative to a quark).  EI, EO: the common factor 1/Sqrt[mv] of the one eX is left out (put in the structure functions).
   zker[set] = {evolution kernels of the incoming line, of the detected line}: U unpolarized, H helicity (with the first-order restoration term z<-z of weight eps), L linearly polarized gluon, T transversity.
   zpow[prj] = {power of xi on the incoming line, power of zeta on the detected line} from the external p (1/xi each) and k (zeta each) of the photon tensor. *)
zpow = <|"G" -> {0, 0}, "PP" -> {-2, 0}, "PK" -> {-1, 1}, "KK" -> {0, 2}, "EP" -> {-1, 0}, "EK" -> {0, 1}|>;
zprj = <|"UUz" -> {"PK", "KK"}, "EI" -> {"EP", "EK"}, "EO" -> {"EP", "EK"}, "HHz" -> {"PK", "KK"}, "LIz" -> {"PK", "KK"}, "LOz" -> {"PK", "KK"}, "L2z" -> {"PK", "KK"}, "L3z" -> {"PK", "KK"}, "XXz" -> {"PK", "KK"}, "UUg" -> {"G", "PP"}, "WU" -> {"EP", "EK"}, "WH" -> {"EP", "EK"}, "WI" -> {"G", "PP", "PK", "KK"}, "WO" -> {"G", "PP", "PK", "KK"}|>;
zker = <|"UUz" -> {"U", "U"}, "EI" -> {"H", "U"}, "EO" -> {"U", "H"}, "HHz" -> {"H", "H"}, "LIz" -> {"L", "U"}, "LOz" -> {"U", "L"}, "L2z" -> {"L", "L"}, "L3z" -> {"L", "L"}, "XXz" -> {"T", "T"}, "UUg" -> {"U", "U"}|>;
zcomb = With[{h1 = 1/(1 - 2 eps), hg = (1 - eps)/(1 - 2 eps)}, <|
   "UUz" -> Association[Table[c -> {{c <> "_UUz", 1}}, {c, {"qq", "qqbar", "qg", "gq", "gg"}}]],
   "EI" -> <|"qq" -> {{"qq_EI", h1}}, "qqbar" -> {{"qqbar_EI", h1}}, "qg" -> {{"qg_EI", h1}}, "gq" -> {{"gq_EI", -hg}}, "gg" -> {{"gg_EI", -hg}}|>,
   "EO" -> <|"qq" -> {{"qq_EO", h1}}, "qqbar" -> {{"qqbar_EO", -h1}}, "qg" -> {{"qg_EO", -h1}}, "gq" -> {{"gq_EO", h1}}, "gg" -> {{"gg_EO", -h1}}|>,
   "HHz" -> <|"qq" -> {{"qq_HHz", h1/mv}, {"qq_UUz", -h1}}, "qqbar" -> {{"qqbar_HHz", -h1/mv}, {"qqbar_UUz", h1}}, "qg" -> {{"qg_HMz", -h1/mv}},
     "gq" -> {{"gq_HMz", -hg/mv}}, "gg" -> {{"gg_HSz", hg/mv}, {"gg_HAz", -hg/mv}}|>,
   "LIz" -> Association[Table[c -> {{c <> "_LIz", 2 (1 - eps) hg/mv}, {c <> "_UUz", -hg}}, {c, {"gq", "gg"}}]],
   "LOz" -> Association[Table[c -> {{c <> "_LOz", 2 (1 - eps) h1/mv}, {c <> "_UUz", -h1}}, {c, {"qg", "gg"}}]],
   "L2z" -> <|"gg" -> {{"gg_L22z", 4 (1 - eps)^2 hg h1/mv^2}, {"gg_LIz", -2 (1 - eps) hg h1/mv}, {"gg_LOz", -2 (1 - eps) hg h1/mv}, {"gg_UUz", hg h1}}|>,
   "XXz" -> <|"qq" -> {{"qq_XXz", 1}}, "qqbar" -> {{"qqbar_XXz", 1}}|>,
   "L3z" -> <|"gg" -> {{"gg_L33z", -hg/mv}, {"gg_L22z", 4 hg/mv^2}}|>|>];
(* classes of the quark-quark diagrams (tag1.m, tag2.m) kept as channels of their own: qp, qpb = q -> q', qbar' (separate traces for p and k1; labels cm1 = r, cm2 = r^2, r = e_q'/e_q);
   qqS, qbS = part of qq, qqbar with p and k1 on one trace and both photons on the same side of k1 (needed for W exchange, where it keeps the flavour); same combinations as qq, qqbar *)
zcls[lst_, a_, b_] := MapAt[StringReplace[#, StartOfString ~~ a <> "_" -> b <> "_"] &, #, 1] & /@ lst;
Do[zcomb[st] = Join[zcomb[st], <|"qp" -> zcls[zcomb[st]["qq"], "qq", "qp"], "qpb" -> zcls[zcomb[st]["qqbar"], "qqbar", "qpb"]|>], {st, {"UUz", "EI", "EO", "HHz"}}];
Do[zcomb[st] = Join[zcomb[st], <|"qqS" -> zcls[zcomb[st]["qq"], "qq", "qqS"], "qbS" -> zcls[zcomb[st]["qqbar"], "qqbar", "qbS"]|>], {st, {"UUz", "EI"}}];
(* vector-axial coupling on a closed quark loop (integrand_closed_loop_axial_coupling.wls): finite, no counterterm.  Signs: at order alphaS the insertion on the open line reproduces the vector blocks
   (z8_test.wls).  Factors for the physical normalization (in the structure-function script): WU 2 xh/zh, WI, WO, WH 2 xh/(zh mv).
   The physical polarized-detected blocks are MINUS the combinations "EO" above (helicity conservation on one massless line: EO = EI in qq). *)
zcomb["WU"] = Association[Table[c -> {{c <> "_WU", -1}}, {c, {"qq", "qg", "gq"}}]]; zcomb["WI"] = <|"qq" -> {{"qq_WI", 1}}, "qg" -> {{"qg_WI", 1}}, "gq" -> {{"gq_WI", -1}}|>;
zcomb["WO"] = <|"qg" -> {{"qg_WO", 1}}, "gq" -> {{"gq_WO", -1}}|>; zcomb["WH"] = <|"qg" -> {{"qg_WH", 1}}, "gq" -> {{"gq_WH", 1}}|>;
zcomb["UUg"] = <|"qqS" -> {{"qqS_UU", 1}}, "qbS" -> {{"qbS_UU", 1}}|>;
(* a line of type L (linearly polarized gluon, no mixing) keeps the kernel g<-g only (table gL<-gL of splitting_kernels_linear_gluon.m), type T (transversity) the quark kernels only *)
zokK[ty_, k_] := Switch[ty, "L", k === "g<-g", "T", MemberQ[{"u<-u", "ub<-u"}, k], _, True];
(* spin constants {ca, cb, cc} of a raw set (Q2, s, t, s23 symbolic): v = q + ca k (incoming parton), q + cb p (detected parton); LO has the detected gluon in ca; XX: x81 *)
zspin[tag_] := With[{den = Q2 + s - s23 + t}, Which[StringContainsQ[tag, "_LO"], {(Q2 + t)/den, 1, 1},
    StringContainsQ[tag, "_XX"], Module[{bq = den/(Q2 + s), aq, QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)), kT2, alU, beU},
      aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2; alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
      Together[{-alU aq, bq, beU - alU bq}]],
    True, {-(Q2 + s)/den, (Q2 + t)/den, 1}]];

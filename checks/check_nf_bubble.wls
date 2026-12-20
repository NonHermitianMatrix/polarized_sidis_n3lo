(* c01_nfbubble (2026-12-20, notes 245(i), checks of the final hats).  Checks of the O(alphaS^3) qq hat from the accepted O(alphaS^2) reference
   (Hqq_hat.m, our copy equal to the reference to 30 digits) and the one-loop quark bubble, no use of the O(alphaS^3) pipeline:
   (1) Nf^2 term: at s23>0 the only Nf^2 source is a quark bubble on the gluon that makes the unobserved q'q'bar pair (virtuality s23);
       transverse bubble -> factor |alphaS_eff/alphaS|^2 - 1 = (2 TF/(3 Pi)) (Log[s23/mu^2] - 5/3) per Nf (MSbar, Re part), so
       F[Nf^2, as3] = F[Nf, as2] (Log[s23] - 5/3)/(3 Pi).
   (2) cm2 Nf term: both photons on the q' loop; the only gluon has momentum p - k1, k^2 = s23 - Q^2 - s - t = -19/6:
       F[cm2 Nf, as3] = F[oCM2, as2] (Log[19/6] - 5/3)/(3 Pi).
   (3) Furry: no otherChargeMoment[1] in Hqq at as2, no cm1 Nf at as3.  (4) B independence of the as2 full function. *)
ref = Get["/u/scratch/r/rushil/detector_test/nlo2/hats_final/Hqq_hat.m"];
ours = Get["/u/scratch/r/rushil/detector_test/nnlo/hats_as3_all_clean.m"];
pt = {Q -> 1, mu -> 1, s -> 3, t -> -1/2, s23 -> 1/3, alphaS -> 1, eq -> 1};
rep = {LG -> Log, LI -> PolyLog, cPi -> Pi, cE -> EulerGamma, cL2 -> Log[2], cZ3 -> Zeta[3]};
slot[F_, sl_] := Total[KeyValueMap[#1[[1]] Lam^#1[[2]] #2 &, ref[F][sl][{1, 1}]]];
full[F_, b_] := Expand[N[((slot[F, "Regular"] + slot[F, "L0"]/s23 + slot[F, "L1"] Log[s23/B]/s23) /. {LP1 -> ref["LP1"], LP2 -> ref["LP2"]} /. Lam -> ref["Lam"]) /. rep /. pt /. B -> b, 50]];
Do[Module[{f1 = full[F, 1/2], f2 = full[F, 1/7], an, Dn = SUNN^3 (SUNN^2 - 1), fac1 = (Log[1/3] - 5/3)/(3 Pi), fac2 = (Log[19/6] - 5/3)/(3 Pi)},
   Print[F, ": symbols left ", Complement[Variables[f1], {SUNN, Nf, otherChargeMoment[1], otherChargeMoment[2]}], "; B-independence max ", N[Max[Abs[Flatten[CoefficientList[f1 - f2, {SUNN, Nf, otherChargeMoment[2]}]]]], 3],
     "; max Im ", N[Max[Abs[Im[Flatten[CoefficientList[f1, {SUNN, Nf, otherChargeMoment[2]}]]]]], 3], "; otherChargeMoment[1] present: ", ! FreeQ[f1, otherChargeMoment[1]]];
   f1 = Re[f1]; an = ours["hats"]["qq_UU"][F]["DtimesF"];
   Print["  as2 Nf coefficient at N=3: ", N[Coefficient[f1, Nf, 1] /. SUNN -> 3, 15], "   oCM2 coefficient: ", N[Coefficient[f1, otherChargeMoment[2], 1] /. SUNN -> 3, 15]];
   Do[Print["  N=", nn, "  Nf^2: ours ", N[Coefficient[an, Nf, 2]/Dn /. SUNN -> nn, 13], "  predicted ", N[fac1 Coefficient[f1, Nf, 1] /. SUNN -> nn, 13],
      "  |  cm2 Nf: ours ", N[Coefficient[Coefficient[an, cm2, 1], Nf, 1]/Dn /. SUNN -> nn, 13], "  predicted ", N[fac2 Coefficient[Coefficient[f1, otherChargeMoment[2], 1], Nf, 0] /. SUNN -> nn, 13],
      "  |  cm1 Nf ours ", Coefficient[Coefficient[an, cm1, 1], Nf, 1]], {nn, {3, 5, 2}}]], {F, {"F1", "F2"}}];
Print["done"];

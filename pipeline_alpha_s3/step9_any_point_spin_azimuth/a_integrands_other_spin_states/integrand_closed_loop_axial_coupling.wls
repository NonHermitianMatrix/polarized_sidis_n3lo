(* integrand_closed_loop_axial_coupling.wls: Integrands with one vector and one axial coupling on a closed quark loop (Z exchange). *)
(* z8_raw (2026-12-28) = integrand_azimuthal_and_lepton_spin + vector-axial coupling on a closed quark loop (see "z8" below).  Former header follows. *)
(* integrand_azimuthal_and_lepton_spin (2026-12-28) = two_loop_integrand_helicity for further components of the photon tensor; one script for the two-loop, one-loop and Born sets.
   env X194_LOOPS = 2 | 1 | 0 (input lists e40, e51, e52; output raw_, raw1_, raw0_<ch>_<spin><suf>/), X194_LABS = comma list of projections.
   PK, KK: photon indices (I slot, -I slot) -> (p, k), (k, k); any spin block of the former header.
   X81_SPIN = EI: photon helicity (polarized lepton) and helicity of the INCOMING parton, EO: of the DETECTED parton; labels EP, EK: the
     antisymmetric photon tensor e1^mu eY^nu - eY^mu e1^nu with e1 = p or k.  The photon takes the place of the second helicity leg of the block HH:
     Sum eY eY -> M = -g^(mu nu) + p^mu k^nu/(p.k) (mu photon, nu leg p; for leg k: p <-> k), the rest of the transverse projector gives the
     unpolarized leg times an antisymmetric tensor, which is odd under the mirror symmetry of the forward diagrams and drops.
     Quark leg p, with p Gam vI = 2 (p.Gam) vI + 2 (Gam.vI) p - vI Gam p, p_nu M = 0, vI_nu M = -uH and the mirror symmetry (comment at uH):
        raw = 2 Sum_t w_t (e1, Lam_t)[vI Gam_t p] + 2 (e1, uH)[p]          ((a, b) = (I slot, -I slot) of the photon).
     Gluon leg p:  raw = 2 Sum_t w_t { (vI, Lam_t; e1, Lam_t) - (vI, Lam_t; Lam_t, e1) }     (gluon; photon).   The other parton is unpolarized.  *)
(* two_loop_integrand_helicity (2026-12-23): FORM sorts after each vector substitution.  y42b_raw_hel: trace lines shared by the terms of a sum.  y42_raw_hel = two_loop_integrand_helicity with the second Contract done by FORM (dirac2, formProd): in the old path FeynCalc expanded the
   product of vertex brackets in Mathematica (profile of gg L22 2149: everything before it 3 s, this step hours). *)
(* two_loop_integrand_helicity (2026-12-23, notes 245(i), classes 3 and 5) = y30_raw_hel with the mirror-reduced blocks X81_SPIN = HS | HA (channel gg)
   and HM (channels gq, qg); see the comment at uH.  Two-loop set. *)
(* y30_raw_hel (2026-12-23, notes 245(i), class 3) = two_loop_integrand_linear_gluon with the helicity block HH for every channel (see the comment at hT). Two-loop set. *)
(* two_loop_integrand_linear_gluon (2026-12-23, notes 245(i)) = two_loop_integrand_per_diagram with the spin blocks LI, LO (linear polarization of the incoming / outgoing gluon,
   see the comment at gcombL).  Output raw_<ch>_<LI|LO>/.  Former header follows. *)
(* two_loop_integrand_per_diagram (2026-12-05, items 155-156): FAST per-diagram integrand for every channel and colour structure, UU or XX, in a
   basis-free form: for each diagram of e40_amps(_ch).m the loop denominators (momenta with multiplicity), the tree factor and,
   per projection G, PP, the numerator as a polynomial in the nine scalar products z = (l1.l1, l1.l2, l2.l2, l1.p, l1.q, l1.k,
   l2.p, l2.q, l2.k) with full colour (SUNN, Nf, cm1, cm2).  Shortcuts of x71 (projection before the trace, gluon indices into
   the chains, XX: no gamma5, spin as constants ca, cb, cc); no colour selection, no family map: families (P1-P3, hexagon
   families of item 155) are assigned afterwards on these small objects, with partial fractions where denominators are dependent.
   env: E40_CH (qq, qqbar, qg, gq, gg), X81_SPIN (UU | XX, XX only for qq), X81_ONLY = "{k..}" or dynamic (lock dir).
   output nnlo/raw_<ch>_<spin>/d####.m *)
$HistoryLength = 0; t00 = AbsoluteTime[]; nFall = 0; tF = <|"form" -> 0., "conv" -> 0., "fc" -> 0., "final" -> 0.|>;
SetAttributes[tAdd, HoldRest]; tAdd[k_, ex_] := Module[{r, tt}, {tt, r} = AbsoluteTiming[ex]; tF[k] += tt; r];
PrependTo[$Path, "/path/to/MathematicaApplications"]; $FeynCalcStartupMessages = False; Needs["FeynCalc`"];
here = "/path/to/workdir/detector_test/as3_step0"; odir = "/path/to/workdir/detector_test/nnlo/";
gate[name_, test_] := (If[!TrueQ[test], Print["FAIL: ", name]; Quit[1]]);
lm = {l1, l2}; ext = {pi, qi, ki}; labs = StringSplit[Environment["X194_LABS"], ","]; zones = {0, pi, pi + qi, pi + qi - ki};
DataType[ca, FCVariable] = True; DataType[cb, FCVariable] = True; DataType[cc, FCVariable] = True;
fwd = {qo -> qi, po -> pi, ko -> ki};
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2},
   {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
vecs = {pi, qi, ki};
dot[a_, b_] := Expand[(Coefficient[a, #] & /@ vecs) . gram . (Coefficient[b, #] & /@ vecs)];
ScalarProduct[pi, pi] = 0; ScalarProduct[ki, ki] = 0; ScalarProduct[qi, qi] = -Q2;
ScalarProduct[pi, qi] = (Q2 + s)/2; ScalarProduct[pi, ki] = (Q2 + s - s23 + t)/2;
ScalarProduct[qi, ki] = -(Q2 + t)/2;
ScalarProduct[pi, pi, Dimension -> D] = 0; ScalarProduct[ki, ki, Dimension -> D] = 0;
ScalarProduct[qi, qi, Dimension -> D] = -Q2; ScalarProduct[pi, qi, Dimension -> D] = (Q2 + s)/2;
ScalarProduct[pi, ki, Dimension -> D] = (Q2 + s - s23 + t)/2; ScalarProduct[qi, ki, Dimension -> D] = -(Q2 + t)/2;
linExt[x_] := FreeQ[x, l1 | l2] && Expand[x - Sum[Coefficient[x, v] v, {v, vecs}]] === 0;
fixExt[e_] := e /. Pair[Momentum[a_?linExt, ___], Momentum[b_?linExt, ___]] :> dot[a, b];
spv[x_, y_] := fixExt[Expand[ExpandScalarProduct[SPD[x, y]]]];
bq = (Q2 + s - s23 + t)/(Q2 + s); aq = (-(Q2 + t)/2 + bq Q2)/((Q2 + s)/2);
QE = (Q2^2 + Q2 s - 2 Q2 s23 + Q2 t - s t)/(2 (Q2 + s)); kT2 = (QE^2 - (Q2 + t)^2/4)/Q2;
alU = Together[(-(Q2 + t)/(2 QE))/kT2]; beU = 1/QE;
photonIndex[amp_, eps_] := Cases[amp, Pair[LorentzIndex[mu_, ___], Momentum[eps, ___]] :> mu, Infinity];
flavourWeight[n_] := Switch[n, 0, Nf, 1, 1 + cm1, 2, 1 + cm2];
loopWeight[amp_] := Module[{tr = Cases[amp, _DiracTrace, Infinity], ph},
   ph = {photonIndex[amp, Polarization[qi, I]], photonIndex[amp, Polarization[qo, -I]]};
   Times @@ (Function[tt, flavourWeight[Count[ph, mu_ /; ! FreeQ[tt, LorentzIndex[First[mu], ___]]]]] /@ tr)];
ch = Environment["E40_CH"] /. $Failed -> "qq";
closeQ[n_] := {SUNFIndex[ToExpression["Col" <> ToString[n + 3]]] -> SUNFIndex[ToExpression["Col" <> ToString[n]]]};
closeG[n_] := {SUNIndex[ToExpression["Glu" <> ToString[n + 3]]] -> SUNIndex[ToExpression["Glu" <> ToString[n]]]};
chData = <|"qq" -> {"q", "q"}, "qqbar" -> {"q", "q"}, "gq" -> {"g", "q"}, "qg" -> {"q", "g"}, "gg" -> {"g", "g"}|>;
gate["known channel " <> ch, KeyExistsQ[chData, ch]];
{typ2, typ3} = chData[ch];
colourClose = Join[If[typ2 === "q", closeQ[2], closeG[2]], If[typ3 === "q", closeQ[3], closeG[3]]];
average = If[typ2 === "q", 1/(2 SUNN), 1/((D - 2) (SUNN^2 - 1))];
(* external gluons: physical sum  sum eps^mu eps*^nu = -g^{mu nu} + (g^mu n^nu + n^mu g^nu)/(g.n), reference n = the other light-like
   leg, inserted BEFORE the trace (as the photon projections): eps -> index | g | n, three ordinary traces per gluon instead of one
   trace with two open vectors followed by DoPolarizationSums on the expanded result *)
gls = Join[If[typ2 === "g", {{pi, ki}}, {}], If[typ3 === "g", {{ki, pi}}, {}]];   (* {gluon momentum, reference} *)
pkS = (Q2 + s - s23 + t)/2;
gcomb[{g_, n_}, j_] := With[{nu = Symbol["nuG" <> ToString[j]]}, {
    {{Momentum[Polarization[g, I, ___], d___] :> LorentzIndex[nu, d], Momentum[Polarization[g, -I, ___], d___] :> LorentzIndex[nu, d]}, -1},
    {{Momentum[Polarization[g, I, ___], d___] :> Momentum[g, d], Momentum[Polarization[g, -I, ___], d___] :> Momentum[n, d]}, 1/pkS},
    {{Momentum[Polarization[g, I, ___], d___] :> Momentum[n, d], Momentum[Polarization[g, -I, ___], d___] :> Momentum[g, d]}, 1/pkS}}];
(* y20: linear polarization of ONE gluon leg (X81_SPIN = LI: the incoming gluon, LO: the outgoing gluon).  Its tensor is
   T = eX eX - eY eY = [(D-2) eX eX - Sigma_UU]/(D-3) (normal direction averaged over the D-3 dimensions orthogonal to p, q, k), and the
   Sigma_UU part is the UU result.  Here only the eX eX part: both polarization vectors of that gluon -> v = q + ca n (n = the other
   light-like leg; ca = -(q.g)/(n.g) kept as a label, so v.g = 0; the component along g drops by the Ward identity).  The factors
   1/(-v^2), (D-2)/(D-3) and the density normalisation are applied in the assembly.  The other gluon (gg) keeps its physical sum. *)
spinX = Environment["X81_SPIN"] /. $Failed -> "UU";
gcombL[{g_, n_}] := {{{Momentum[Polarization[g, I, ___], d___] :> Momentum[qi + ca n, d], Momentum[Polarization[g, -I, ___], d___] :> Momentum[qi + ca n, d]}, 1}};
linQ[{g_, n_}] := (spinX === "LI" && g === pi) || (spinX === "LO" && g === ki);
combos = {Flatten[#[[All, 1]]], Times @@ #[[All, 2]]} & /@ Tuples[MapIndexed[If[linQ[#1], gcombL[#1], gcomb[#1, #2[[1]]]] &, gls]];
(* y30: helicity on both legs (class 3), X81_SPIN = HH, every channel.  BMHV gamma5 with the reference axes: on a massless leg r,
   gamma5 rslash = i eXslash eYslash rslash (eX, eY the transverse axes of r); gluon helicity tensor = -i (eX eY - eY eX).  So no gamma5
   and no Levi-Civita tensor appears: each leg carries one eX and one eY, eX(in) = -vi/sqrt(-v^2), eX(out) = +vo/sqrt(-v^2) modulo the
   leg momentum (vi = q + ca k, vo = q + cb p), and the product of the two eY is the average over the D-3 dimensions orthogonal to p, q, k:
     eY^mu(out leg) eY^nu(in leg) -> [C^{mu nu} - vo^mu vi^nu/(-v^2)]/(D-3),  C = -g^{mu nu} + p^mu k^nu/(p.k)   (terms t = 1, 2).
   Raw insertion written here (constant factors i, 1/sqrt(-v^2), signs and the term vo vi are applied in the assembly):
     quark leg p:  u ubar -> vislash Gamma_in(t) pslash,   quark or antiquark leg k:  u ubar -> voslash Gamma_out(t) kslash,
     gluon leg p:  (eps, conjugate eps) -> (vi, Lambda_in(t)) - (Lambda_in(t), vi),   gluon leg k:  (vo, Lambda_out(t)) - (Lambda_out(t), vo),
     t = 1: Gamma_out = Gamma_in = gamma^nu (contracted), weight -1;  t = 2: Gamma_out = pslash, Gamma_in = kslash, weight 1/(p.k).
   Blocks, with the averages of UU in every Omega and one sign sigma per channel fixed at O(alphaS^2):
     quark-quark: HH = sigma [Raw/(-v^2) - UU]/(D-3)   (the term vo vi gives -UU);   gq, gg: HH = sigma (D-2) Raw/(2 (D-3) (-v^2));
     qg: HH = sigma Raw/((D-3) (-v^2)). *)
hT = 0;
gamO[t_] := If[t === 1, DiracGamma[LorentzIndex[nuH, D], D], DiracGamma[Momentum[pi, D], D]];
gamI[t_] := If[t === 1, DiracGamma[LorentzIndex[nuH, D], D], DiracGamma[Momentum[ki, D], D]];
lamO[t_] := If[t === 1, LorentzIndex[nuH, ##] &, Momentum[pi, ##] &];
lamI[t_] := If[t === 1, LorentzIndex[nuH, ##] &, Momentum[ki, ##] &];
insP[t_] := Sequence[DiracGamma[Momentum[qi + ca ki, D], D], gamI[t], DiracGamma[Momentum[pi, D], D]];
insK[t_] := Sequence[DiracGamma[Momentum[qi + cb pi, D], D], gamO[t], DiracGamma[Momentum[ki, D], D]];
spK = Spinor[Momentum[ki, ___] | -Momentum[ki, ___], ___]; spP = Spinor[Momentum[pi, ___], ___];
closeH[t_] := Switch[ch,
   "qq" | "qqbar", {DOT[spK, x___, spP] DOT[spP, y___, spK] :> DiracTrace[DOT[x, insP[t], y, insK[t]]],
     DOT[spP, x___, spP] DOT[spK, y___, spK] :> DiracTrace[DOT[x, insP[t]]] DiracTrace[DOT[y, insK[t]]]},
   "gq", {DOT[spK, y___, spK] :> DiracTrace[DOT[y, insK[t]]]},
   "qg", {DOT[spP, x___, spP] :> DiracTrace[DOT[x, insP[t]]]},
   _, {}];
polH[g_, c_, x_] := Momentum[Polarization[g, c, ___], d___] :> x[d];
glI[t_] := {{{polH[pi, I, Momentum[qi + ca ki, ##] &], polH[pi, -I, lamI[t]]}, 1}, {{polH[pi, I, lamI[t]], polH[pi, -I, Momentum[qi + ca ki, ##] &]}, -1}};
glO[t_] := {{{polH[ki, I, Momentum[qi + cb pi, ##] &], polH[ki, -I, lamO[t]]}, 1}, {{polH[ki, I, lamO[t]], polH[ki, -I, Momentum[qi + cb pi, ##] &]}, -1}};
If[spinX === "HH", combos = Flatten[Table[With[{t = tw[[1]], w = tw[[2]]},
      ({Flatten[#[[All, 1]]], w Times @@ #[[All, 2]], t} &) /@ Tuples[Join[If[typ2 === "g", {glI[t]}, {}], If[typ3 === "g", {glO[t]}, {}]]]], {tw, {{1, -1}, {2, 1/pkS}}}], 1]];
(* y34: mirror symmetry of the forward diagrams.  Exchanging the incoming and the outgoing legs of a forward diagram D gives a forward
   diagram D' of the same list with the same momenta along every line; three-gluon and ghost vertices change sign (odd in the momenta) and
   so does the colour factor (complex conjugate, (-1)^(number of f)), the Dirac strings are reversed.  Hence, summed over the diagrams,
     T[(a, b) of every gluon; rho of every quark leg] = T[(b, a); reversed gamma string of rho]    ((a, b) = (I slot, -I slot)).
   gg:  with S = 2 Sum_t w_t (vI, Lam_t; vO, Lam_t), A = 2 Sum_t w_t (vI, Lam_t; Lam_t, vO)  (slots (I, -I) of the incoming; of the outgoing
        gluon):  helicity raw of y30 = S - A,  R33 of y26 (class 5) = S + A.   X81_SPIN = HS: S, HA: A  (2 combinations each instead of 8).
   gq:  k.vO = 0 and k_nu C^(mu nu) = 0 give  k Gam vO -> -vO Gam k + 2 (Gam.vO) k,  vO_nu C^(mu nu) = -uH,  uH = q + ca k + cb p
        (orthogonal to p and k), so  raw of y30 = 2 Sum_t w_t (vI, Lam_t)[vO Gam_t k] + 2 (vI, uH)[k]  (3 combinations, one of them short,
        instead of 4); qg the same with the legs exchanged: 2 Sum_t w_t [vI Gam_t p](vO, Lam_t) + 2 [p](vO, uH).   X81_SPIN = HM. *)
uH = qi + ca ki + cb pi;
insP[0] = DiracGamma[Momentum[pi, D], D]; insK[0] = DiracGamma[Momentum[ki, D], D];
If[spinX === "HS" || spinX === "HA", combos = Table[With[{t = tw[[1]], w = tw[[2]]},
     {Join[glI[t][[1, 1]], glO[t][[If[spinX === "HS", 1, 2], 1]]], 2 w, t}], {tw, {{1, -1}, {2, 1/pkS}}}]];
If[spinX === "HM", combos = Join[Table[With[{t = tw[[1]], w = tw[[2]]}, {If[typ2 === "g", glI[t], glO[t]][[1, 1]], 2 w, t}], {tw, {{1, -1}, {2, 1/pkS}}}],
    {{If[typ2 === "g", {polH[pi, I, Momentum[qi + ca ki, ##] &], polH[pi, -I, Momentum[uH, ##] &]},
       {polH[ki, I, Momentum[qi + cb pi, ##] &], polH[ki, -I, Momentum[uH, ##] &]}], 2, 0}}]];
(* L22, L33 of two_loop_integrand_two_linear_gluons: both gluons of the channel gg linearly polarized *)
If[spinX === "L22", combos = {{{polH[pi, I, Momentum[qi + ca ki, ##] &], polH[pi, -I, Momentum[qi + ca ki, ##] &], polH[ki, I, Momentum[qi + cb pi, ##] &], polH[ki, -I, Momentum[qi + cb pi, ##] &]}, 1}}];
If[spinX === "L33", combos = Flatten[Table[{
      {{polH[ki, a, LorentzIndex[nuH, ##] &], polH[ki, -a, Momentum[qi + cb pi, ##] &], polH[pi, b, LorentzIndex[nuH, ##] &], polH[pi, -b, Momentum[qi + ca ki, ##] &]}, -1},
      {{polH[ki, a, Momentum[pi, ##] &], polH[ki, -a, Momentum[qi + cb pi, ##] &], polH[pi, b, Momentum[ki, ##] &], polH[pi, -b, Momentum[qi + ca ki, ##] &]}, 1/pkS}}, {a, {I, -I}}, {b, {I, -I}}], 2]];
(* y194: photon helicity blocks; combos per label because e1 is part of the photon insertion *)
isE = MemberQ[{"EI", "EO"}, spinX]; e1Of = <|"EP" -> pi, "EK" -> ki|>; polGQ = If[spinX === "EI", typ2, typ3];
phE[a_, b_] := {polH[qi, I, a], polH[qi, -I, b]};
e1f[lab_] := With[{v = e1Of[lab]}, Momentum[v, ##] &];
lamPh[t_] := If[spinX === "EI", lamO[t], lamI[t]];                      (* photon slot: t = 2 -> p for the leg p, k for the leg k *)
glE[t_] := If[spinX === "EI", glI[t], glO[t]][[1, 1]];                  (* helicity gluon: (v, Lam_t) in the slots (I, -I) *)
glU = gcomb[#, 1] & /@ Which[spinX === "EI" && typ3 === "g", {{ki, pi}}, spinX === "EO" && typ2 === "g", {{pi, ki}}, True, {}];   (* unpolarized gluon *)
combosE[lab_] := combosE[lab] = Module[{base},
   base = If[polGQ === "q",
      Append[Table[{phE[e1f[lab], lamPh[tw[[1]]]], 2 tw[[2]], tw[[1]]}, {tw, {{1, -1}, {2, 1/pkS}}}], {phE[e1f[lab], Momentum[uH, ##] &], 2, 0}],
      Flatten[Table[{{Join[glE[tw[[1]]], phE[e1f[lab], lamPh[tw[[1]]]]], 2 tw[[2]], tw[[1]]}, {Join[glE[tw[[1]]], phE[lamPh[tw[[1]]], e1f[lab]]], -2 tw[[2]], tw[[1]]}},
         {tw, {{1, -1}, {2, 1/pkS}}}], 1]];
   Flatten[Table[{Join[b[[1]], Flatten[u[[All, 1]]]], b[[2]] Times @@ u[[All, 2]], b[[3]]}, {b, base}, {u, Tuples[glU]}], 1]];
(* z8: one vector and one axial vector coupling on a closed quark loop that contains neither p nor k1 (Z exchange).  gamma5 = i N3 (p^q^k1) eYslash, N3 = 2 xh/P up to the sign,
   (p^q^k1)^nu = antisymmetrized product of four gamma matrices, written after the photon vertex of the slot -I:  G5[nu] below; the sum over eY is -g (the rest of the transverse projector drops
   by antisymmetry).  By charge conjugation the loop needs an odd number of gluons with a symmetric colour tensor: three, d_abc; other loops are skipped.  First appearance at this order: finite,
   independent of the gamma5 prescription.   WU: unpolarized partons, antisymmetric photon tensor (EP, EK);  WI, WO: incoming / detected parton with helicity, symmetric photon tensor;
   WH: both.  With X194_LOOPS = 0 the insertion is made on the open quark line (test against EI, UU). *)
isW = MemberQ[{"WU", "WI", "WO", "WH"}, spinX]; isWE = MemberQ[{"WU", "WH"}, spinX];
G5[nu_] := With[{r = DiracGamma[LorentzIndex[nu, D], D], p0 = DiracGamma[Momentum[pi, D], D], q0 = DiracGamma[Momentum[qi, D], D], k0 = DiracGamma[Momentum[ki, D], D]},
   (DOT[p0, q0, k0, r] - DOT[k0, q0, p0, r] - DOT[r, p0, q0, k0] + DOT[r, k0, q0, p0])/4];
wIns[amp_] := Module[{mu = Union[photonIndex[amp, Polarization[qi, I]]], nu = Union[photonIndex[amp, Polarization[qo, -I]]], tr, g5 = G5[If[spinX === "WH", nuW, nuH]]},
   If[Length[mu] != 1 || Length[nu] != 1, Throw[{"photon index", mu, nu}, "bad"]];
   If[Environment["X194_LOOPS"] =!= "0",
    tr = Select[Union[Cases[amp, DiracTrace[x_, ___] :> x, Infinity]], ! FreeQ[#, LorentzIndex[mu[[1]], ___]] && ! FreeQ[#, LorentzIndex[nu[[1]], ___]] &];
    If[tr === {} || AnyTrue[tr, Length[Cases[{#}, DiracGamma[LorentzIndex[__], ___], Infinity]] != 5 &], Return[0, Module]]];
   amp /. DiracGamma[LorentzIndex[nu[[1]], d___], e___] :> DOT[DiracGamma[LorentzIndex[nu[[1]], d], e], g5]];
gluU[l_] := {Flatten[#[[All, 1]]], Times @@ #[[All, 2]]} & /@ Tuples[MapIndexed[gcomb[#1, #2[[1]]] &, l]];
phW[lab_, nu_] := {{phE[e1f[lab], LorentzIndex[nu, ##] &], -1}, {phE[LorentzIndex[nu, ##] &, e1f[lab]], 1}};
combosW[lab_] := combosW[lab] = Which[
    spinX === "WU", Flatten[Table[{Join[a[[1]], u[[1]]], a[[2]] u[[2]], 0}, {a, phW[lab, nuH]}, {u, gluU[gls]}], 1],
    spinX === "WI", Flatten[Table[{Join[a[[1]], u[[1]]], -a[[2]] u[[2]], 1}, {a, If[typ2 === "g", glI[1], {{{}, 1}}]}, {u, gluU[If[typ3 === "g", {{ki, pi}}, {}]]}], 1],
    spinX === "WO", Flatten[Table[{Join[a[[1]], u[[1]]], -a[[2]] u[[2]], 1}, {a, If[typ3 === "g", glO[1], {{{}, 1}}]}, {u, gluU[If[typ2 === "g", {{pi, ki}}, {}]]}], 1],
    True, Flatten[Table[{Join[a[[1]], Flatten[u[[All, 1]]]], a[[2]] tw[[2]] Times @@ u[[All, 2]], tw[[1]]}, {tw, {{1, -1}, {2, 1/pkS}}}, {a, phW[lab, nuW]},
       {u, Tuples[Join[If[typ2 === "g", {glI[tw[[1]]]}, {}], If[typ3 === "g", {glO[tw[[1]]]}, {}]]]}], 2]];
(* closing rules with one polarized quark leg *)
plP = DiracGamma[Momentum[pi, D], D]; plK = DiracGamma[Momentum[ki, D], D];
closeE[t_] := With[{iP = If[MemberQ[{"EI", "WI"}, spinX], insP[t], Sequence[plP]], iK = If[MemberQ[{"EO", "WO"}, spinX], insK[t], Sequence[plK]]}, Switch[ch,
   "qq" | "qqbar", {DOT[spK, x___, spP] DOT[spP, y___, spK] :> DiracTrace[DOT[x, iP, y, iK]],
     DOT[spP, x___, spP] DOT[spK, y___, spK] :> DiracTrace[DOT[x, iP]] DiracTrace[DOT[y, iK]]},
   "gq", {DOT[spK, y___, spK] :> DiracTrace[DOT[y, iK]]},
   "qg", {DOT[spP, x___, spP] :> DiracTrace[DOT[x, iP]]},
   _, {}]];
zs = Array[z, 9]; fv = Array[fF, 9];          (* z = l1.l1, l1.l2, l2.l2, l1.p, l1.q, l1.k, l2.p, l2.q, l2.k *)
(* a momentum a l1 + b l2 + v squared, as {coefficients of z, constant} *)
sqv[m_] := Module[{a = Coefficient[m, l1], b = Coefficient[m, l2], v, vc},
   v = Expand[m - a l1 - b l2]; vc = Coefficient[v, #] & /@ ext;
   If[Expand[v - vc . ext] =!= 0, Throw[{"momentum not linear", m}, "bad"]];
   Expand[Join[{a^2, 2 a b, b^2}, 2 a vc, 2 b vc, {vc . gram . vc}]]];
bilv[x_, y_] := Expand[(sqv[x + y] - sqv[x] - sqv[y])/2];
plain[e_] := Expand[e /. Momentum[x_, ___] :> x];
(* a stored propagator: {form, momentum or None} ; denominator = mom^2 + sp + mm *)
propOf[FeynAmpDenominator[StandardPropagatorDenominator[mom_, sp_, mm_, {1, _}]]] := Module[{m = plain[mom], fq, fs},
   fq = If[m === 0, ConstantArray[0, 10], sqv[m]];
   fs = If[sp === 0, ConstantArray[0, 10], Module[{e = Expand[sp /. Pair[Momentum[x_, ___], Momentum[y_, ___]] :> pr[x, y]], tl},
       tl = If[Head[e] === Plus, List @@ e, {e}];
       Total[Function[term, With[{p = FirstCase[{term}, _pr, None, Infinity]},
            If[p === None, Throw[{"propagator not parsed", sp}, "bad"]]; (term/p) bilv[Expand[p[[1]]], Expand[p[[2]]]]]] /@ tl]]];
   If[! FreeQ[mm, Momentum | Pair], Throw[{"propagator not parsed", mm}, "bad"]];
   {Expand[fq + fs + Append[ConstantArray[0, 9], mm]], If[sp === 0 && mm === 0 && m =!= 0, m, None]}];
propOf[x_] := Throw[{"propagator not parsed", x}, "bad"];
loopPart[m_] := Coefficient[m, l1] l1 + Coefficient[m, l2] l2;
norm[m_] := Module[{a = Coefficient[m, l1], b = Coefficient[m, l2]}, If[a < 0 || (a == 0 && b < 0), Expand[-m], m]];
famForms[y2_, y3_] := Join[sqv[Expand[y2 - #]] & /@ zones, sqv[Expand[y3 - #]] & /@ zones, {sqv[Expand[y2 - y3]]}];
(* affine map of the loop momenta such that all the given denominators are family members *)
findMap[moms0_] := Module[{moms = norm /@ moms0, cl, reps, target},
   cl = GatherBy[moms, loopPart]; target = sqv /@ moms;
   reps = {loopPart[#[[1]]], Expand[#[[1]] - loopPart[#[[1]]]]} & /@ cl;
   Catch[Do[If[i != j, Do[Module[{y2 = Expand[s2 (reps[[i, 1]] + reps[[i, 2]]) + x2], y3 = Expand[s3 (reps[[j, 1]] + reps[[j, 2]]) + x3], ff},
         ff = famForms[y2, y3]; If[SubsetQ[ff, target], Throw[ff, "map"]]], {s2, {1, -1}}, {s3, {1, -1}}, {x2, zones}, {x3, zones}]],
      {i, Length[cl]}, {j, Length[cl]}]; $Failed, "map"]];
(* leading behaviour in N of a rational coefficient: {power, leading coefficient} *)
npow[c0_] := Module[{c = If[Head[c0] === Plus, Together[c0], c0], n, dd, a, b},
   n = Numerator[c]; dd = Denominator[c]; a = Exponent[n, SUNN]; b = Exponent[dd, SUNN];
   If[a - b >= 3, n = Expand[n]; dd = Expand[dd]; a = Exponent[n, SUNN]; b = Exponent[dd, SUNN]];
   {a - b, If[a - b >= 3, Coefficient[n, SUNN, a]/Coefficient[dd, SUNN, b], 0]}];
swap[a_] := a[[{5, 6, 7, 8, 1, 2, 3, 4, 9}]];
canon[a_] := With[{b = swap[a]}, If[OrderedQ[{a, b}], b, a]];
(* one family integral list for a stored integral: {{index vector, coefficient}, ..} *)
convert[forms_, ff_, inv_, idx_] := Module[{e = ConstantArray[0, 9], poly = 1, pos, m},
   Do[If[idx[[i]] != 0, pos = Position[ff, forms[[i]], {1}, 1];
     If[pos =!= {}, e[[pos[[1, 1]]]] += idx[[i]],
      If[idx[[i]] > 0, Throw[{"denominator outside the family", i, idx}, "bad"]];
      m = forms[[i, ;; 9]] . inv; poly = poly (m . fv + forms[[i, 10]] - m . ff[[All, 10]])^(-idx[[i]])]], {i, Length[idx]}];
   {canon[e - #[[1]]], #[[2]]} & /@ (List @@@ CoefficientRules[Expand[poly], fv])];
procFile[f_] := Catch[Module[{d = Get[f], tops, kept, pmax = -Infinity, hist = {}, acc, used, maps = <||>, cv},
    If[! AssociationQ[d], Throw[{"cannot load"}, "bad"]];
    If[d["Topologies"] === {}, Throw[{d["Index"], -Infinity, <||>, {}}, "bad"]];
    kept = Association[Table[lab -> Module[{c = d["Components"][lab], tl},
          tl = Which[c === 0, {}, Head[c] === Plus, List @@ c, True, {c}];
          DeleteCases[Function[term, Module[{g = FirstCase[{term}, _GLI, None, Infinity], pw},
               If[g === None || ! FreeQ[term/g, GLI], Throw[{"term without a single integral", f}, "bad"]];
               pw = npow[term/g]; pmax = Max[pmax, pw[[1]]]; If[pw[[1]] == 3, {g, pw[[2]]}, Nothing]]] /@ tl, Nothing]], {lab, labs}]];
    If[pmax > 3, Throw[{"power of N above 3", f, pmax}, "bad"]];
    used = Union[Flatten[Values[kept][[All, All, 1]]]];
    If[used === {}, Throw[{d["Index"], pmax, <||>, {}}, "bad"]];
    If[! FreeQ[Values[kept][[All, All, 2]], Nf | cm1 | cm2], Throw[{"flavour symbol at leading colour", f}, "bad"]];
    tops = Association[#[[1]] -> #[[2]] & /@ d["Topologies"]];
    Do[Module[{pr, gl = Select[used, #[[1]] === tn &], S, ff},
      (* topologies with fewer external momenta have fewer propagators (two-loop vertex times the pole 1/s23): same family *)
      If[MissingQ[tops[tn]] || AnyTrue[gl, Length[#[[2]]] != Length[tops[tn]] &], Throw[{"topology missing or index length", tn, f}, "bad"]];
      pr = propOf /@ tops[tn];
      S = Union[Flatten[Position[#[[2]], _?Positive, {1}] & /@ gl]];
      If[MemberQ[pr[[S, 2]], None], Throw[{"denominator without a momentum", tn, f}, "bad"]];
      ff = findMap[pr[[S, 2]]];
      If[ff === $Failed, Throw[{"no map to the planar family", tn, f, pr[[S, 2]]}, "bad"]];
      maps[tn] = {pr[[All, 1]], ff, Inverse[ff[[All, ;; 9]]]}], {tn, Union[used[[All, 1]]]}];
    cv = Association[# -> convert[maps[#[[1]]][[1]], maps[#[[1]]][[2]], maps[#[[1]]][[3]], #[[2]]] & /@ used];
    acc = Association[Table[lab -> Map[Together[Total[#]] &,
          GroupBy[Flatten[Function[gc, {#[[1]], gc[[2]] #[[2]]} & /@ cv[gc[[1]]]] /@ kept[lab], 1], First -> Last]], {lab, labs}]];
    {d["Index"], pmax, DeleteCases[#, 0] & /@ acc, {}}], "bad"];


selfPair = DOT[Spinor[Momentum[pi, ___], ___], x___, Spinor[Momentum[pi, ___], ___]] DOT[Spinor[Momentum[ki, ___] | -Momentum[ki, ___], ___], y___, Spinor[Momentum[ki, ___] | -Momentum[ki, ___], ___]] :>
   0 /; AllTrue[{x, y}, oneGamma] && OddQ[Length[{x}]] && OddQ[Length[{y}]];
oneGamma[e_] := AllTrue[If[Head[e] === Plus, List @@ e, {e}], Length[Cases[{#}, _DiracGamma, Infinity]] == 1 && FreeQ[#, DiracGamma[5 | 6 | 7, ___] | DOT] &];
closeF = DOT[Spinor[Momentum[ki, ___] | -Momentum[ki, ___], ___], x___, Spinor[Momentum[pi, ___], ___]] DOT[Spinor[Momentum[pi, ___], ___], y___, Spinor[Momentum[ki, ___] | -Momentum[ki, ___], ___]] :>
   -DiracTrace[DOT[x, DiracGamma[Momentum[ki - cb qi, D], D], DiracGamma[Momentum[pi, D], D], y,
      DiracGamma[Momentum[ca pi + cc qi, D], D], DiracGamma[Momentum[ki, D], D]]];
proj = <|"G" -> {LorentzIndex[muP, ##] &, LorentzIndex[muP, ##] &}, "PP" -> {Momentum[pi, ##] &, Momentum[pi, ##] &},
   "PK" -> {Momentum[pi, ##] &, Momentum[ki, ##] &}, "KP" -> {Momentum[ki, ##] &, Momentum[pi, ##] &}, "KK" -> {Momentum[ki, ##] &, Momentum[ki, ##] &}|>;
(* the mirror symmetry exchanges the two photon slots as well: with a helicity or transversity insertion (not mirror symmetric by itself, and
   used in the reduced forms HM, HS, HA) the label PK is the symmetric combination (PK + KP)/2; for UU, LI, LO, L22, L33 PK = KP in the sum *)
numF[amp_, "PK"] := (numF0[amp, "PK"] + numF0[amp, "KP"])/2 /; MemberQ[{"HH", "HM", "HS", "HA", "XX", "WI", "WO"}, spinX];
numF[amp_, lab_] := numF0[amp, lab];
numF0[amp_, lab_] := Module[{a = If[isW, wIns[amp], amp], w = If[isW, 1, loopWeight[amp]], r = If[isE || isWE, None, proj[lab]]},
   If[a === 0, Return[0, Module]];
   If[! isE && ! isWE, a = a /. {Momentum[Polarization[qi, I, ___], d___] :> r[[1]][d], Momentum[Polarization[qo, -I, ___], d___] :> r[[2]][d]}];
   a = a /. fwd /. colourClose;
   a = SUNSimplify[a, Explicit -> True, SUNNToCACF -> False];
   gate["no open colour index", FreeQ[a, SUNIndex | SUNFIndex]];
   a = Contract[average w a];
   Total[Function[cb0, Block[{hT = If[Length[cb0] > 2, cb0[[3]], 0]}, cb0[[2]] dirac2[a /. cb0[[1]]]]] /@ Which[isE, combosE[lab], isW, combosW[lab], True, combos]]];
(* v3 (2026-12-06, item 162): the D-dimensional traces and index contractions in FORM (FeynCalc's Contract[DiracSimplify[..]]
   took 20-85 s per polarization combination of a gg diagram, FORM milliseconds).  Every term = scalar x traces x pairs;
   scalars -> placeholder symbols, gamma slots -> vectors (p, q, k, l1, l2; linear combinations -> auxiliary vectors substituted
   after the traces) or D-dimensional indices; the result comes back in the z variables.  Anything unexpected -> $Failed, and
   dirac falls back to the FeynCalc path. *)
formBin = "/path/to/form";   (* direct; buffers set in the file *)
lMax = ToExpression[Environment["X81_LMAX"] /. $Failed -> "14"];      (* longest gamma string traced in FORM ((n-1)!! terms); longer ones (merged XX traces) go to FeynCalc *)
fdir = FileNameJoin[{Environment["TMPDIR"] /. $Failed -> "/tmp", "x81form_" <> ToString[$ProcessID]}] <> "/"; Quiet[CreateDirectory[fdir]];
fCount = 0;
basicV = <|pi -> "p", qi -> "q", ki -> "k", l1 -> "l1", l2 -> "l2"|>;
symOK[c_] := FreeQ[c, DiracTrace | DiracGamma | Pair | Momentum | LorentzIndex | DOT | Spinor | SUNIndex | SUNFIndex | Polarization | Eps];
nFailPrint = 0;
fail[what_, e_] := (If[nFailPrint < 6, nFailPrint++; Print["      FORM path not applicable (", what, "): ", InputForm[Short[e, 3]]]]; Throw[$Failed, "form"]);
formTrace[a0_] := Catch[Module[{a, terms, cfs = <||>, vdef = <||>, ids = <||>, vecN, idxN, slot, trStr, trStr0, pairStr, termStr, body,
     nL = 0, file, res, txt, val, vsyms},
    (* a linear combination of p, q, k, l1, l2 with polynomial coefficients -> basic vector name or auxiliary vector *)
    vecN[x_] := With[{e = Expand[x]}, If[KeyExistsQ[basicV, e], basicV[e],
        If[! KeyExistsQ[vdef, e], Module[{tl = If[Head[e] === Plus, List @@ e, {e}], strs},
           strs = Function[tm, Module[{v = Select[Keys[basicV], ! FreeQ[tm, #] &], c},
               If[Length[v] != 1, fail["vector", tm]]; c = tm/v[[1]];
               If[! FreeQ[c, Alternatives @@ Keys[basicV]] || ! PolynomialQ[c, Variables[c]] || ! FreeQ[c, Complex], fail["vector coefficient", c]];
               "(" <> ToString[c, InputForm] <> ")*" <> basicV[v[[1]]]]] /@ tl;
           vdef[e] = {"V" <> ToString[Length[vdef] + 1], StringRiffle[strs, " + "]}]]; vdef[e][[1]]]];
    idxN[mu_] := (If[! KeyExistsQ[ids, mu], ids[mu] = "i" <> ToString[Length[ids] + 1]]; ids[mu]);
    slot[DiracGamma[Momentum[x_, D], D]] := vecN[x];
    slot[DiracGamma[LorentzIndex[mu_, D], D]] := idxN[mu];
    slot[c_ DiracGamma[Momentum[x_, D], D]] /; symOK[c] := vecN[c x];
    slot[e_Plus] /; AllTrue[List @@ e, MatchQ[#, DiracGamma[Momentum[_, D], D] | (c_ DiracGamma[Momentum[_, D], D] /; symOK[c])] &] :=
      vecN[Total[(List @@ e) /. {c_ DiracGamma[Momentum[x_, D], D] :> c x, DiracGamma[Momentum[x_, D], D] :> x}]];
    slot[e_] := Throw[{"slot", e}, "slot"];
    pairStr[Pair[LorentzIndex[m1_, D], LorentzIndex[m2_, D]]] := "d_(" <> idxN[m1] <> "," <> idxN[m2] <> ")";
    pairStr[Pair[LorentzIndex[m_, D], Momentum[x_, D]]] := vecN[x] <> "(" <> idxN[m] <> ")";
    pairStr[Pair[Momentum[x_, D], LorentzIndex[m_, D]]] := vecN[x] <> "(" <> idxN[m] <> ")";
    pairStr[Pair[Momentum[x_, D], Momentum[y_, D]]] := vecN[x] <> "." <> vecN[y];
    pairStr[e_] := fail["pair", e];
    (* factors outside the Dirac structure: scalar part and pair strings *)
    splitF[fs_] := Module[{sc = 1, strs = {}},
      Do[Which[
         Head[f] === Power && Head[f[[1]]] === Pair && IntegerQ[f[[2]]] && f[[2]] > 0, strs = Join[strs, ConstantArray[pairStr[f[[1]]], f[[2]]]],
         Head[f] === Pair, AppendTo[strs, pairStr[f]],
         symOK[f], sc = sc f,
         True, fail["factor", f]], {f, fs}]; {sc, strs}];
    (* one trace argument -> list of {scalar, pair strings, slot string} *)
    trStr0[e_] := Function[tm, Module[{fs = If[Head[tm] === Times, List @@ tm, {tm}], g, sp},
         g = Select[fs, ! FreeQ[#, DiracGamma] &];
         If[Length[g] != 1, Throw[{"gamma factors", tm}, "slot"]];
         sp = splitF[Select[fs, FreeQ[#, DiracGamma] &]];
         If[Head[g[[1]]] === DOT && Length[g[[1]]] > lMax, fail["string longer than " <> ToString[lMax], Length[g[[1]]]]];
         {sp[[1]], sp[[2]], StringRiffle[slot /@ If[Head[g[[1]]] === DOT, List @@ g[[1]], {g[[1]]}], ","]}]] /@ If[Head[e] === Plus, List @@ e, {e}];
    (* FeynCalc's DOT is Dot (Flat): a hand-made flattening rule turned -(a.b) into (-a).(-b) (sign error, found on gg 1023);
       now the argument is only expanded; DotSimplify (scalars out, sums expanded) when a slot is not a single gamma *)
    trStr[x_] := Module[{r = Catch[trStr0[Expand[x]], "slot"]},
      If[! (Head[r] === List && AllTrue[r, Length[#] == 3 && StringQ[#[[3]]] &]), r = Catch[trStr0[Expand[DotSimplify[x, Expanding -> True]]], "slot"]];
      If[Head[r] === List && AllTrue[r, Length[#] == 3 && StringQ[#[[3]]] &], r, fail[r[[1]], r[[2]]]]];
    a = Expand[a0 /. {SMP["e"] -> 1, SMP["g_s"] -> 1}];
    If[a === 0, Throw[0, "form"]];
    terms = If[Head[a] === Plus, List @@ a, {a}];
    termStr[tm_] := Module[{fs = If[Head[tm] === Times, List @@ tm, {tm}], trs, sp},
      (* shortest trace first: after it and a .sort, identical remainders merge before the long trace is taken *)
      trs = SortBy[Cases[fs, DiracTrace[x_, ___] :> x], Max[0, Cases[{#}, d_DOT :> Length[d], Infinity]] &];
      sp = splitF[Select[fs, Head[#] =!= DiracTrace &]];
      nL = Max[nL, Length[trs]];
      Function[combo, Module[{c = sp[[1]] Times @@ combo[[All, 1]]},
         If[! symOK[c], fail["coefficient", c]];
         {c, StringRiffle[Join[sp[[2]], Flatten[combo[[All, 2]]], MapIndexed["g_(" <> ToString[#2[[1]]] <> "," <> #1[[3]] <> ")" &, combo]], "*"]}]] /@
       Tuples[trStr /@ trs]];
    (* identical structures (pairs x gamma strings) with different coefficients: one term with the summed coefficient, so FORM
       traces each distinct string once (gg 1493: 150 terms, the same 12-gamma string up to 16 times) *)
    body = StringRiffle[KeyValueMap[Function[{st, c}, (If[! KeyExistsQ[cfs, c], cfs[c] = "cf" <> ToString[Length[cfs] + 1]]; cfs[c]) <>
         If[st === "", "", "*" <> st]], DeleteCases[GroupBy[Flatten[termStr /@ terms, 1], Last -> First, Total], 0]], " + "];
    If[body === "", Throw[0, "form"]];
    vsyms = Complement[Union[Cases[Keys[vdef], _Symbol, Infinity]], Keys[basicV]];
    If[! AllTrue[vsyms, StringMatchQ[ToString[#], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &], fail["symbol name", vsyms]];
    fCount++; file = fdir <> "t" <> ToString[fCount] <> ".frm";
    Export[file, StringJoin[
       "#: WorkSpace 100000000\n#: LargeSize 400000000\n#: SmallSize 40000000\n#: SmallExtension 60000000\n#: TermsInSmall 400000\n#: ScratchSize 100000000\n#: HideSize 50000000\n#: MaxTermSize 400000\n",
       "#-\nOff Statistics;\nSymbols D;\nDimension D;\n",
       "Vectors p,q,k,l1,l2" <> StringJoin["," <> # & /@ Values[vdef][[All, 1]]] <> ";\n",
       If[Length[ids] > 0, "Indices " <> StringRiffle[Values[ids], ","] <> ";\n", ""],
       "Symbols z1,...,z9,Q2,s,t,s23" <> StringJoin["," <> ToString[#] & /@ DeleteCases[vsyms, D | Q2 | s | t | s23]] <> StringJoin["," <> # & /@ Values[cfs]] <> ";\n",

       "Local F = " <> body <> ";\n.sort\n",
       StringJoin[Table["tracen," <> ToString[j] <> ";\n.sort\n", {j, nL}]],
       StringJoin[("id " <> #[[1]] <> " = " <> #[[2]] <> ";\n") & /@ Values[vdef]],
       "id l1.l1 = z1; id l1.l2 = z2; id l2.l2 = z3; id l1.p = z4; id l1.q = z5; id l1.k = z6; id l2.p = z7; id l2.q = z8; id l2.k = z9;\n",
       "id p.p = 0; id k.k = 0; id q.q = -Q2; id p.q = Q2/2+s/2; id p.k = Q2/2+s/2-s23/2+t/2; id q.k = -Q2/2-t/2;\n",
       "Format Mathematica;\nPrint;\n.end\n"], "Text"];
    res = tAdd["form", RunProcess[{formBin, "-q", file}]];
    If[TrueQ[formDebug], Print["      FORM terms: ", InputForm[terms], "\n      cfs: ", InputForm[cfs], "\n      vdef: ", InputForm[vdef], "\n      body: ", body, "\n      out: ", res["StandardOutput"]]];
    If[res["ExitCode"] =!= 0, fail["FORM error", StringTake[res["StandardOutput"] <> res["StandardError"], UpTo[400]]]];
    txt = StringReplace[res["StandardOutput"], WhitespaceCharacter -> ""];
    txt = StringReplace[txt, StartOfString ~~ "F=" -> ""]; txt = StringTrim[txt, ";"];
    If[! StringFreeQ[txt, "F="] || StringContainsQ[txt, "_"], fail["output", StringTake[txt, UpTo[300]]]];
    If[Environment["X81_KEEPFRM"] =!= $Failed, CopyFile[file, Environment["X81_KEEPFRM"] <> "/t" <> ToString[fCount] <> "_" <> ToString[Round[res["StandardOutput"] // StringLength]] <> ".frm"]];
    DeleteFile[file];
    val = Quiet[ToExpression[txt]] /. Table[Symbol["z" <> ToString[j]] -> z[j], {j, 9}];
    If[! FreeQ[val, $Failed | Null], fail["parse", StringTake[txt, UpTo[300]]]];
    Expand[val /. KeyValueMap[Symbol[#2] -> #1 &, cfs]]], "form"];
zIds = "id l1.l1 = z1; id l1.l2 = z2; id l2.l2 = z3; id l1.p = z4; id l1.q = z5; id l1.k = z6; id l2.p = z7; id l2.q = z8; id l2.k = z9;\n";
kIds = "id p.p = 0; id k.k = 0; id q.q = -Q2; id p.q = Q2/2+s/2; id p.k = Q2/2+s/2-s23/2+t/2; id q.k = -Q2/2-t/2;\n";
formProd[a0_] := Catch[Module[{a, terms, cfs = <||>, vdef = <||>, ids = <||>, vecN, idxN, slot, trStr, trStr0, pairStr, termStr, body, cfN, toF, nLines,
     nL = 0, file, res, txt, val, vsyms},
    (* a linear combination of p, q, k, l1, l2 with polynomial coefficients -> basic vector name or auxiliary vector *)
    vecN[x_] := With[{e = Expand[x]}, If[KeyExistsQ[basicV, e], basicV[e],
        If[! KeyExistsQ[vdef, e], Module[{tl = If[Head[e] === Plus, List @@ e, {e}], strs},
           strs = Function[tm, Module[{v = Select[Keys[basicV], ! FreeQ[tm, #] &], c},
               If[Length[v] != 1, fail["vector", tm]]; c = tm/v[[1]];
               If[! FreeQ[c, Alternatives @@ Keys[basicV]] || ! PolynomialQ[c, Variables[c]] || ! FreeQ[c, Complex], fail["vector coefficient", c]];
               "(" <> ToString[c, InputForm] <> ")*" <> basicV[v[[1]]]]] /@ tl;
           vdef[e] = {"V" <> ToString[Length[vdef] + 1], StringRiffle[strs, " + "]}]]; vdef[e][[1]]]];
    idxN[mu_] := (If[! KeyExistsQ[ids, mu], ids[mu] = "i" <> ToString[Length[ids] + 1]]; ids[mu]);
    slot[DiracGamma[Momentum[x_, D], D]] := vecN[x];
    slot[DiracGamma[LorentzIndex[mu_, D], D]] := idxN[mu];
    slot[c_ DiracGamma[Momentum[x_, D], D]] /; symOK[c] := vecN[c x];
    slot[e_Plus] /; AllTrue[List @@ e, MatchQ[#, DiracGamma[Momentum[_, D], D] | (c_ DiracGamma[Momentum[_, D], D] /; symOK[c])] &] :=
      vecN[Total[(List @@ e) /. {c_ DiracGamma[Momentum[x_, D], D] :> c x, DiracGamma[Momentum[x_, D], D] :> x}]];
    slot[e_] := Throw[{"slot", e}, "slot"];
    pairStr[Pair[LorentzIndex[m1_, D], LorentzIndex[m2_, D]]] := "d_(" <> idxN[m1] <> "," <> idxN[m2] <> ")";
    pairStr[Pair[LorentzIndex[m_, D], Momentum[x_, D]]] := vecN[x] <> "(" <> idxN[m] <> ")";
    pairStr[Pair[Momentum[x_, D], LorentzIndex[m_, D]]] := vecN[x] <> "(" <> idxN[m] <> ")";
    pairStr[Pair[Momentum[x_, D], Momentum[y_, D]]] := vecN[x] <> "." <> vecN[y];
    pairStr[e_] := fail["pair", e];
    (* factors outside the Dirac structure: scalar part and pair strings *)
    splitF[fs_] := Module[{sc = 1, strs = {}},
      Do[Which[
         Head[f] === Power && Head[f[[1]]] === Pair && IntegerQ[f[[2]]] && f[[2]] > 0, strs = Join[strs, ConstantArray[pairStr[f[[1]]], f[[2]]]],
         Head[f] === Pair, AppendTo[strs, pairStr[f]],
         symOK[f], sc = sc f,
         True, fail["factor", f]], {f, fs}]; {sc, strs}];
    (* one trace argument -> list of {scalar, pair strings, slot string} *)
    trStr0[e_] := Function[tm, Module[{fs = If[Head[tm] === Times, List @@ tm, {tm}], g, sp},
         g = Select[fs, ! FreeQ[#, DiracGamma] &];
         If[Length[g] != 1, Throw[{"gamma factors", tm}, "slot"]];
         sp = splitF[Select[fs, FreeQ[#, DiracGamma] &]];
         If[Head[g[[1]]] === DOT && Length[g[[1]]] > lMax, fail["string longer than " <> ToString[lMax], Length[g[[1]]]]];
         {sp[[1]], sp[[2]], StringRiffle[slot /@ If[Head[g[[1]]] === DOT, List @@ g[[1]], {g[[1]]}], ","]}]] /@ If[Head[e] === Plus, List @@ e, {e}];
    (* FeynCalc's DOT is Dot (Flat): a hand-made flattening rule turned -(a.b) into (-a).(-b) (sign error, found on gg 1023);
       now the argument is only expanded; DotSimplify (scalars out, sums expanded) when a slot is not a single gamma *)
    trStr[x_] := Module[{r = Catch[trStr0[Expand[x]], "slot"]},
      If[! (Head[r] === List && AllTrue[r, Length[#] == 3 && StringQ[#[[3]]] &]), r = Catch[trStr0[Expand[DotSimplify[x, Expanding -> True]]], "slot"]];
      If[Head[r] === List && AllTrue[r, Length[#] == 3 && StringQ[#[[3]]] &], r, fail[r[[1]], r[[2]]]]];
    (* y42: the factored expression goes to FORM as it is (sums as brackets); FORM multiplies out, contracts the indices and traces.
       Integers and rationals literally, other scalar factors as coefficient symbols; one trace line per DiracTrace. *)
    cfN[c_] := If[IntegerQ[c] || Head[c] === Rational, "(" <> ToString[c, InputForm] <> ")", (If[! KeyExistsQ[cfs, c], cfs[c] = "cf" <> ToString[Length[cfs] + 1]]; cfs[c])];
    (* trace lines: terms of a sum share their lines, factors of a product get consecutive ones (one tracen pass per line) *)
    nLines[e_Plus] := Max[nLines /@ (List @@ e)];
    nLines[e_Times] := Total[nLines /@ (List @@ e)];
    nLines[Power[b0_, n_Integer]] := n nLines[b0];
    nLines[_DiracTrace] := 1;
    nLines[_] := 0;
    toF[e_Plus, b_] := "(" <> StringRiffle[toF[#, b] & /@ (List @@ e), " + "] <> ")";
    toF[e_Times, b_] := Module[{fs = List @@ e, sc, bb = b, strs},
      sc = Select[fs, symOK];
      strs = Table[With[{s0 = toF[f, bb]}, bb += nLines[f]; s0], {f, Select[fs, ! symOK[#] &]}];
      StringRiffle[Join[If[sc === {}, {}, {cfN[Times @@ sc]}], strs], "*"]];
    toF[Power[b0_, n_Integer], b_] /; n > 0 && ! symOK[b0] := If[nLines[b0] > 0, fail["power of a trace", n], "(" <> toF[b0, b] <> ")^" <> ToString[n]];
    toF[e_Pair, b_] := pairStr[e];
    toF[DiracTrace[x_, ___], b_] :=
      "(" <> StringRiffle[(cfN[#[[1]]] <> StringJoin[("*" <> #) & /@ #[[2]]] <> "*g_(" <> ToString[b + 1] <> "," <> #[[3]] <> ")") & /@ trStr[x], " + "] <> ")";
    toF[c_, b_] /; symOK[c] := cfN[c];
    toF[e_, b_] := fail["factor", e];
    a = a0 /. {SMP["e"] -> 1, SMP["g_s"] -> 1};
    If[a === 0, Throw[0, "form"]];
    nL = nLines[a]; body = toF[a, 0];
    If[body === "", Throw[0, "form"]];
    vsyms = Complement[Union[Cases[Keys[vdef], _Symbol, Infinity]], Keys[basicV]];
    If[! AllTrue[vsyms, StringMatchQ[ToString[#], RegularExpression["[A-Za-z][A-Za-z0-9]*"]] &], fail["symbol name", vsyms]];
    fCount++; file = fdir <> "t" <> ToString[fCount] <> ".frm";
    Export[file, StringJoin[
       "#: WorkSpace 100000000\n#: LargeSize 400000000\n#: SmallSize 40000000\n#: SmallExtension 60000000\n#: TermsInSmall 400000\n#: ScratchSize 100000000\n#: HideSize 50000000\n#: MaxTermSize 400000\n",
       "#-\nOff Statistics;\nSymbols D;\nDimension D;\n",
       "Vectors p,q,k,l1,l2" <> StringJoin["," <> # & /@ Values[vdef][[All, 1]]] <> ";\n",
       If[Length[ids] > 0, "Indices " <> StringRiffle[Values[ids], ","] <> ";\n", ""],
       "Symbols z1,...,z9,Q2,s,t,s23" <> StringJoin["," <> ToString[#] & /@ DeleteCases[vsyms, D | Q2 | s | t | s23]] <> StringJoin["," <> # & /@ Values[cfs]] <> ";\n",

       "Local F = " <> body <> ";\n.sort\n",
       StringJoin[Table["tracen," <> ToString[j] <> ";\n.sort\n", {j, nL}]],
       (* y42c: one auxiliary vector at a time, scalar products set and sorted after each (measured on two inputs of the
          comparison runs: 69.5 s -> 1.5 s and more than 4 min -> 5.4 s, same output) *)
       StringJoin[("id " <> #[[1]] <> " = " <> #[[2]] <> ";\n" <> zIds <> kIds <> ".sort\n") & /@ Values[vdef]],
       zIds, kIds,
       "Format Mathematica;\nPrint;\n.end\n"], "Text"];
    res = tAdd["form", RunProcess[{formBin, "-q", file}]];
    If[TrueQ[formDebug], Print["      FORM terms: ", InputForm[terms], "\n      cfs: ", InputForm[cfs], "\n      vdef: ", InputForm[vdef], "\n      body: ", body, "\n      out: ", res["StandardOutput"]]];
    If[res["ExitCode"] =!= 0, fail["FORM error", StringTake[res["StandardOutput"] <> res["StandardError"], UpTo[400]]]];
    txt = StringReplace[res["StandardOutput"], WhitespaceCharacter -> ""];
    txt = StringReplace[txt, StartOfString ~~ "F=" -> ""]; txt = StringTrim[txt, ";"];
    If[! StringFreeQ[txt, "F="] || StringContainsQ[txt, "_"], fail["output", StringTake[txt, UpTo[300]]]];
    If[Environment["X81_KEEPFRM"] =!= $Failed, CopyFile[file, Environment["X81_KEEPFRM"] <> "/t" <> ToString[fCount] <> "_" <> ToString[Round[res["StandardOutput"] // StringLength]] <> ".frm"]];
    DeleteFile[file];
    val = Quiet[ToExpression[txt]] /. Table[Symbol["z" <> ToString[j]] -> z[j], {j, 9}];
    If[! FreeQ[val, $Failed | Null], fail["parse", StringTake[txt, UpTo[300]]]];
    Expand[val /. KeyValueMap[Symbol[#2] -> #1 &, cfs]]], "form"];
useForm = Environment["X81_FORM"] =!= "0";
(* y42: Contract is not called; the factored product (after the first Contract a single term) is closed and handed to FORM. *)
dirac2[a0_] := Module[{a = a0, r},
   Which[spinX === "XX", a = a /. closeF /. selfPair; Null,
    MemberQ[{"HH", "HM", "WH"}, spinX] && ch =!= "gg", With[{rl = closeH[hT]}, a = a /. rl; Null],
    (isE || MemberQ[{"WI", "WO"}, spinX]) && ch =!= "gg", With[{rl = closeE[hT]}, a = a /. rl; Null],
    True, a = FermionSpinSum[a]];
   If[useForm && FreeQ[a, Spinor], r = tAdd["conv", formProd[a]]; If[r =!= $Failed, Return[r, Module]]];
   nOld++; dirac[Contract[a0]]];
nOld = 0;
dirac[a0_] := Module[{a = a0, r},
   Which[spinX === "XX", a = a /. closeF /. selfPair; If[! FreeQ[a, Spinor], a = Expand[a] /. closeF /. selfPair],
    MemberQ[{"HH", "HM", "WH"}, spinX] && ch =!= "gg", With[{rl = closeH[hT]}, a = a /. rl; If[! FreeQ[a, Spinor], a = Expand[a] /. rl]],
    (isE || MemberQ[{"WI", "WO"}, spinX]) && ch =!= "gg", With[{rl = closeE[hT]}, a = a /. rl; If[! FreeQ[a, Spinor], a = Expand[a] /. rl]],
    True, a = FermionSpinSum[a]];
   gate["spinor chains closed", FreeQ[a, Spinor]];
   If[useForm, r = tAdd["conv", formTrace[a]]; If[r =!= $Failed, Return[r, Module]]; nFall++];
   tAdd["fc", Module[{b = a},
   a = a /. DiracTrace[x_] :> DiracTrace[x, DiracTraceEvaluate -> True];
   a = Contract[DiracSimplify[a]];
   If[! FreeQ[a, LorentzIndex], a = Contract[Expand[a]]];
   gate["traces and indices done", FreeQ[a, DiracTrace | DiracGamma | LorentzIndex | Polarization | Eps]];
   ExpandScalarProduct[a] /. {SMP["e"] -> 1, SMP["g_s"] -> 1}]]];
zRule = {Pair[Momentum[l1, ___], Momentum[l1, ___]] -> z[1], Pair[Momentum[l1, ___], Momentum[l2, ___]] -> z[2],
   Pair[Momentum[l2, ___], Momentum[l1, ___]] -> z[2], Pair[Momentum[l2, ___], Momentum[l2, ___]] -> z[3],
   Pair[Momentum[l1, ___], Momentum[pi, ___]] -> z[4], Pair[Momentum[l1, ___], Momentum[qi, ___]] -> z[5], Pair[Momentum[l1, ___], Momentum[ki, ___]] -> z[6],
   Pair[Momentum[l2, ___], Momentum[pi, ___]] -> z[7], Pair[Momentum[l2, ___], Momentum[qi, ___]] -> z[8], Pair[Momentum[l2, ___], Momentum[ki, ___]] -> z[9],
   Pair[Momentum[pi, ___], Momentum[l1, ___]] -> z[4], Pair[Momentum[qi, ___], Momentum[l1, ___]] -> z[5], Pair[Momentum[ki, ___], Momentum[l1, ___]] -> z[6],
   Pair[Momentum[pi, ___], Momentum[l2, ___]] -> z[7], Pair[Momentum[qi, ___], Momentum[l2, ___]] -> z[8], Pair[Momentum[ki, ___], Momentum[l2, ___]] -> z[9]};
(* one diagram -> raw form *)
rawDiag[k_] := Catch[Catch[Module[{amp = all[[k, "Amp"]], den, rest, props, tree, loop, res = <||>},
    den = Cases[{amp}, _FeynAmpDenominator, Infinity] /. fwd;
    rest = amp /. _FeynAmpDenominator -> 1;
    gate["denominators factor out", FreeQ[rest, FeynAmpDenominator | PropagatorDenominator | StandardPropagatorDenominator]];
    props = FeynAmpDenominatorSplit[ToSFAD[Times @@ den]];
    props = Flatten[If[Head[#] === Power, ConstantArray[#[[1]], #[[2]]], #] & /@ If[Head[props] === Times, List @@ props, {props}]];
    gate["denominator factors are single propagators", AllTrue[props, Head[#] === FeynAmpDenominator &]];
    props = propOf /@ props;
    tree = Select[props, #[[1, ;; 9]] === ConstantArray[0, 9] &];
    loop = Select[props, #[[1, ;; 9]] =!= ConstantArray[0, 9] &];
    gate["every loop denominator a pure square", ! MemberQ[loop[[All, 2]], None]];
    Do[Module[{n = numF[rest, lab]},
       res[lab] = If[n === 0, {}, tAdd["final", Module[{p = Expand[n /. zRule]},
          gate["no scalar product left", FreeQ[p, Pair | Momentum]];
          DeleteCases[{#[[1]], Together[#[[2]]]} & /@ CoefficientRules[p, Array[z, 9]], {_, 0}]]]]], {lab, labs}];
    <|"den" -> Sort[norm /@ loop[[All, 2]]], "tree" -> Together[Times @@ (1/#[[1, 10]] & /@ tree)], "num" -> res|>], "bad"], "x81"];

(* check (X81_CHECK=1, qq): raw -> P1, leading colour, against x71 (XX, nnlo/p1xx) or m03 procFile on the stored UU file (as3_step0/gli3) *)
toP1LC[r_] := Module[{moms = DeleteDuplicates[r["den"]], ff, inv, e, zsub},
   ff = findMap[moms]; If[ff === $Failed, Return[$Failed]];
   inv = Inverse[ff[[All, ;; 9]]]; e = ConstantArray[0, 9];
   Do[e[[First[First[Position[ff, sqv[m], {1}, 1]]]]] += 1, {m, r["den"]}];
   zsub = Thread[Array[z, 9] -> inv . (Array[fF, 9] - ff[[All, 10]])];
   Association[Table[lab -> Module[{p = Expand[Total[(#[[2]] Times @@ (Array[z, 9]^#[[1]])) & /@ r["num"][lab]] /. zsub]},
       If[p === 0, <||>, DeleteCases[Merge[{canon[e - #[[1]]] -> Together[r["tree"] Coefficient[Expand[#[[2]], SUNN], SUNN, 3]]} & /@
          CoefficientRules[p, Array[fF, 9]], Total], 0]]], {lab, labs}]]];

gate["spin block and channel", isE || (isW && ch =!= "gg") || spinX === "UU" || (spinX === "XX" && MemberQ[{"qq", "qqbar"}, ch]) || (MemberQ[{"L22", "L33"}, spinX] && ch === "gg") || (spinX === "LI" && typ2 === "g") || (spinX === "LO" && typ3 === "g") || spinX === "HH" || (MemberQ[{"HS", "HA"}, spinX] && ch === "gg") || (spinX === "HM" && MemberQ[{"gq", "qg"}, ch])];
Print["channel ", ch, ", spin ", spinX, ", labels ", labs, ": polarization combinations per diagram ", Which[isE, Length[combosE[labs[[1]]]], isW, Length[combosW[labs[[1]]]], True, Length[combos]]];
nLoops = Environment["X194_LOOPS"]; {inp, outp} = Switch[nLoops, "2", {"e40_amps", "raw_"}, "1", {"e51_amps1", "raw1_"}, "0", {"e52_amps0", "raw0_"}];
all = Get[FileNameJoin[{here, If[ch === "qq", inp <> ".m", inp <> "_" <> ch <> ".m"]}]];
pdir = odir <> outp <> ch <> "_" <> spinX <> (Environment["X81_DIRSUF"] /. $Failed -> "") <> "/";
cmpdir = Environment["X81_CMPDIR"];   (* compare with the raw file of an earlier run *) If[! DirectoryQ[pdir], CreateDirectory[pdir]];
out[k_] := pdir <> "d" <> IntegerString[k, 10, 4] <> ".m";
dyn = Environment["X81_ONLY"] === $Failed;
mine = If[dyn, SortBy[Range[Length[all]], -all[[#, "Rank"]] &], ToExpression[Environment["X81_ONLY"]]];
If[dyn, Quiet[CreateDirectory[pdir <> "lock"]]];
tStart = AbsoluteTime[]; tStop = ToExpression[Environment["XX_TSTOP"] /. $Failed -> "10^9"];
claim[k_] := ! dyn || (AbsoluteTime[] - tStart < tStop && Quiet[CreateDirectory[pdir <> "lock/" <> ToString[k]]] =!= $Failed);
Do[If[! FileExistsQ[out[k]] && claim[k], Module[{t1 = AbsoluteTime[], r},
     r = rawDiag[k];
     If[! AssociationQ[r], Print["  diagram ", k, ": FAILED ", InputForm[Short[r, 6]]]; Put[<|"Index" -> k, "failed" -> r|>, out[k]],
      Put[Join[<|"Index" -> k|>, r], out[k]];
      Print["  diagram ", k, ": ", Round[AbsoluteTime[] - t1, 0.1], " s, monomials ", Length /@ r["num"], ", loop lines ", Length[r["den"]],
       ", maxmem ", Round[MaxMemoryUsed[]/10.^9, 0.1], " GB; cumulative s ", Round[#, 0.1] & /@ tF];
      If[StringQ[cmpdir] && FileExistsQ[odir <> cmpdir <> "/d" <> IntegerString[k, 10, 4] <> ".m"], Module[{o = Get[odir <> cmpdir <> "/d" <> IntegerString[k, 10, 4] <> ".m"], dif},
         dif = Table[Module[{a1 = Association[Rule @@@ o["num"][lab]], a2 = Association[Rule @@@ r["num"][lab]]},
             Count[Together[Lookup[a1, Key[#], 0] - Lookup[a2, Key[#], 0]] & /@ Union[Keys[a1], Keys[a2]], x_ /; x =!= 0]], {lab, labs}];
         Print["    CMP with ", cmpdir, ": den ", o["den"] === r["den"], ", tree ", Together[o["tree"] - r["tree"]] === 0, ", differing monomials ", dif,
          If[dif === {0, 0} && o["den"] === r["den"], "  PASS", "  FAIL"]]]];
      If[Environment["X81_CHECK"] === "1" && ch === "qq", Module[{mine1 = toP1LC[r], ref, dif},
        ref = If[spinX === "XX", With[{f = odir <> "p1xx/d" <> IntegerString[k, 10, 4] <> ".m"}, If[FileExistsQ[f], Get[f], $Failed]],
          With[{f = here <> "/gli3/g" <> IntegerString[k, 10, 4] <> ".wl"}, If[FileExistsQ[f], procFile[f][[3]], $Failed]]];
        If[mine1 === $Failed || ref === $Failed, Print["    CHECK skipped (no P1 map or no reference)"],
         dif = Table[Module[{ks = Union[Keys[mine1[lab]], Keys[ref[lab]]]},
             Count[Together[Lookup[mine1[lab], ks, 0] - Lookup[ref[lab], ks, 0]], x_ /; x =!= 0]], {lab, labs}];
         Print["    CHECK raw -> P1 (leading colour) against ", If[spinX === "XX", "x71", "stored UU + m03"], ": ", dif, If[dif === {0, 0}, "  PASS", "  FAIL"]]]]]]]], {k, mine}];
Print["done; diagrams/combinations through the old path (Contract in Mathematica): ", nOld, "; FeynCalc fallbacks (FORM path not applicable): ", nFall, "  [", Round[AbsoluteTime[] - t00], " s]"];

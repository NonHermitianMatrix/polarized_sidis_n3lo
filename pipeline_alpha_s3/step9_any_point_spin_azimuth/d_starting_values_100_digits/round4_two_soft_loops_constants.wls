(* round4_two_soft_loops_constants.wls: Round 4: exact constants of the regions with two soft loops. *)
(* round4_two_soft_loops_constants (2026-12-26): the rows of keyval/rho/<fam>_sl.m that are stored as 40-digit numbers.  They are the right-hand sides of
   the double-soft region rows (class -4, k = -2; type N4 of region_eikonal_soft_kite.m), which specRhsF (fast_region_right_hand_side.m) built as
     Series[ nrm X J2 ],  nrm = Sin[Pi aexp]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) |spv|^(-4 eps) spv^-2,  aexp = -2 - 4 eps,
     X = sign hard Gamma[1 + 2 eps] Gamma[2 + 4 eps] Gamma[-2 eps]^2 (A-i0)^(2 eps) (B-i0)^(2 eps) (C-i0)^(-1 - 2 eps),
   with J2(eps) taken as a numerical polynomial (allch_e/n4_J2.m, 40 digits).  J2 is known exactly (soft_kite_function_J2.wls, allch_e/n4_J2_words.m):
     J2 = Bc^2 Beta(1+eps, 1+3eps) - 2 Bc T1 + T2,  Bc = Gamma(-eps)^2/Gamma(-2eps),  T1, T2 = series of words G(w; 1) with letters 0, 1.
   So every such row is  q R^eps Gf(eps) J2(eps)  with Gf the Gamma and sine factor above, q a rational number and R = (A B/C)^2/spv^4 a
   rational number.  q and R are read off the two lowest stored orders (rationals of small height) and the formula is then checked
   against all higher stored orders with the stored J2 numbers (fixed tolerance 10^-30); only then the rows are written, exact in words,
   to keyval/rho/<fam>_sl.j2x.m (the stored file is not touched).   usage: round4_two_soft_loops_constants.wls <fam> *)
$HistoryLength = 0; odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]];
inexP = (NumberQ[#] && Precision[#] =!= Infinity &);
jw = Get[odir <> "allch_e/n4_J2_words.m"]; jn = Get[odir <> "allch_e/n4_J2.m"]; NJ = jn["NJ"]; T1w = jw["T1"]; T2w = jw["T2"];
gW[aa_Association] := Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, aa]];
bcS = Series[Gamma[-eps]^2/Gamma[-2 eps], {eps, 0, NJ + 1}];
gpS = Series[Gamma[-eps]^4/Gamma[-2 eps]^2 Gamma[1 + eps] Gamma[1 + 3 eps]/Gamma[2 + 4 eps], {eps, 0, NJ}];
cX = Association[Table[kq -> (SeriesCoefficient[gpS, kq] - 2 Sum[SeriesCoefficient[bcS, iq] If[KeyExistsQ[T1w, kq - iq], gW[T1w[kq - iq]], 0], {iq, -1, kq + 1}] +
      If[KeyExistsQ[T2w, kq], gW[T2w[kq]], 0]), {kq, -2, NJ}]];
cN = Association[Rule @@@ jn["c"]];
Print[fam, ": J2 through eps^", NJ, "; exact lowest coefficients ", InputForm[{cX[-2], cX[-1], cX[0]}], "; stored ", InputForm[N[{cN[-2], cN[-1], cN[0]}, 20]],
  "; words in the exact series ", Length[Union[Cases[Values[cX], _G1, Infinity]]], ", longest ", Max[Length[#[[1]]] & /@ Union[Cases[Values[cX], _G1, Infinity]]]];
Gf = Sin[Pi (-2 - 4 eps)]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Gamma[1 + 2 eps] Gamma[2 + 4 eps] Gamma[-2 eps]^2;
gfS = Series[Gf, {eps, 0, NJ + 1}]; gLow = gfS[[4]]/gfS[[6]];
gfc[jq_] := gfc[jq] = SeriesCoefficient[gfS, jq];
If[gLow != -1, Print["STOP y147: lowest order of the Gamma factor is ", gLow]; Exit[5]];
(* W = Gf J2 from eps^-3; exact (wX) and with the stored J2 numbers (wN) *)
wX[bq_] := wX[bq] = Sum[gfc[bq - kq] cX[kq], {kq, -2, Min[NJ, bq + 1]}];
wN[bq_] := wN[bq] = Sum[N[gfc[bq - kq], 60] cN[kq], {kq, -2, Min[NJ, bq + 1]}];
rho = Get[odir <> "keyval/rho/" <> fam <> "_sl.m"];
numKeys = Select[Keys[rho], NumberQ[rho[#]] && inexP[rho[#]] &];
otherInex = Select[Keys[rho], ! NumberQ[rho[#]] && ! FreeQ[rho[#], _?inexP] &];
If[otherInex =!= {}, Print["STOP y147: rows with inexact numbers that are not pure numbers: ", Length[otherInex]]; Exit[5]];
rowIdx = Union[numKeys[[All, 1, 3]]];
Print["rows stored as numbers: ", rowIdx, " (", Length[numKeys], " values)"];
rhoNew = rho; Rall = {}; worst = 0;
Do[Module[{ks = SortBy[Select[numKeys, #[[1, 3]] === ri &], #[[1, 4]] &], ords, sv, qv, kap, Rr, Lg, exRow, numRow, dev},
   ords = ks[[All, 1, 4]]; sv = rho /@ ks;
   If[ords =!= Range[First[ords], Last[ords]] || Length[ords] - 4 > NJ, Print["STOP y147: orders of row ", ri, ": ", ords]; Exit[5]];
   qv = Rationalize[sv[[1]]/wN[-3], 10^-30];
   kap = sv[[2]]/sv[[1]] - wN[-2]/wN[-3];
   Rr = Rationalize[Exp[kap], 10^-25];
   If[! (Head[qv] === Rational || IntegerQ[qv]) || ! (Head[Rr] === Rational || IntegerQ[Rr]) || Max[Abs[Numerator[qv]], Denominator[qv]] > 10^8 || Max[Numerator[Rr], Denominator[Rr]] > 10^8 ||
      ! TrueQ[Abs[N[Log[Rr], 60] - kap] <= 10^-30],
     Print["STOP y147: row ", ri, ": no rational q, R of small height: ", InputForm[{qv, Rr, N[kap, 30]}]]; Exit[6]];
   AppendTo[Rall, Rr];
   (* stored order o <-> eps^(o - First[ords] - 3) *)
   exRow[nq_] := qv Sum[Lg^aq/aq! wX[nq - aq], {aq, 0, nq + 3}];
   numRow[nq_] := qv Sum[N[Log[Rr], 60]^aq/aq! wN[nq - aq], {aq, 0, nq + 3}];
   dev = Table[Abs[numRow[oi - 4] - sv[[oi]]]/Max[1, Abs[sv[[oi]]]], {oi, Length[ords]}];
   worst = Max[worst, Max[dev]];
   Print["  row ", ri, ": q = ", InputForm[qv], ", R = ", InputForm[Rr], "; orders ", ords, "; |formula - stored|/max(1, |stored|) per order ", InputForm[N[dev, 3]], "; marks ", Round[Precision /@ sv]];
   If[! TrueQ[Max[dev] <= 10^-30], Print["STOP y147: the formula does not reproduce the stored row ", ri]; Exit[6]];
   Do[rhoNew[ks[[oi]]] = Expand[exRow[oi - 4] /. Lg -> Log[Rr]], {oi, Length[ords]}]], {ri, rowIdx}];
If[Length[Union[Rall]] != 1, Print["note: several values of R in this family: ", InputForm[Union[Rall]]]];
If[! FreeQ[Values[rhoNew], _?inexP], Print["STOP y147: inexact numbers left"]; Exit[6]];
Print["all rows reproduced; largest deviation ", InputForm[N[worst, 3]], "; R = ", InputForm[Union[Rall]], "; LeafCount of a new row at its highest order ", LeafCount[rhoNew[Last[SortBy[numKeys, #[[1, 4]] &]]]],
  "; exact constants ", InputForm[Union[Cases[rhoNew /@ numKeys, (PolyGamma | Log | PolyLog | Zeta)[__] | Pi | EulerGamma, Infinity]]]];
Put[rhoNew, odir <> "keyval/rho/" <> fam <> "_sl.j2x.m.tmp"]; RenameFile[odir <> "keyval/rho/" <> fam <> "_sl.j2x.m.tmp", odir <> "keyval/rho/" <> fam <> "_sl.j2x.m", OverwriteTarget -> True];
Print["done -> keyval/rho/", fam, "_sl.j2x.m (", FileByteCount[odir <> "keyval/rho/" <> fam <> "_sl.j2x.m"], " bytes; stored file ", FileByteCount[odir <> "keyval/rho/" <> fam <> "_sl.m"], ")"];

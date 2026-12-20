(* x113_gblock (2026-12-07, notes item 177, step 1 of the graded rational frame).
   For every diagonal block of the discontinuity subsystem (Kfam/<fam><suf>_b0.m): an eps-form in the graded rational frame,
     h_b = T(s23) h~_b,   h~_b' = (eps At(s23) - C) h~_b,   C = diag(chi_i/2 dlog R),   T, At rational in s23.
   rational block: blockT (Libra) or balRoute (x99m), chi = 0.
   root block (one radicand R): normS in s23, Euler variable y (s23 = sub(y), w = sqrt R = k + y (s23 - s0)), balY, FactorOut or
     FactorDependence (the x99v route), giving T_b(y); Galois ybar = (-w - k)/(s23 - s0): Cg = T_b(ybar)^-1 T_b(y) is constant,
     its +-1 eigenvectors V give the parities chi, and T = T_b V diag(w^chi) is ybar-invariant, i.e. rational in s23.
   Every block is checked exactly: T^-1 (B T - T') + C = eps At with At free of eps.
   Output Kfam/<fam><suf>_gblk.m: list of <|"idx", "type", "R", "chi", "T", "At"|>.   usage: eps_form_per_block.wls <fam> <suf> *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
Get[odir <> "eps_form_library.m"];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
d = Get[odir <> "Kfam/" <> fam <> suf <> "_b0.m"]; Bs = d["Bs"]; n = Length[Bs];
NewDSystem[ds, s23 -> Bs, Print -> False];
inds = EntangledBlocksIndices[ds];
stamp[fam, suf, ": ", n, " masters, ", Length[inds], " blocks, sizes ", Tally[Length /@ inds]];
(* exact check of a block result; returns At or $Failed *)
chkBlock[m_, T_, chi_, R_] := Module[{X, C},
   C = If[R === None, 0 IdentityMatrix[Length[m]], DiagonalMatrix[chi Together[D[R, s23]/(2 R)]]];
   X = Together[(Inverse[T] . (m . T - D[T, s23]) + C)/eps];
   If[Union[Flatten[Together[D[X, eps]]]] === {0}, Factor[X], $Failed]];
(* sigma-invariant rational function of y -> rational function of s23 (y = (W - k)/(s23 - s0), W^2 = R) *)
toS[e_, R_, k_, s0_] := Module[{t = Together[e /. y -> (W - k)/(s23 - s0)], nu, de, dc, nr, dr},
   nu = PolynomialRemainder[Expand[Numerator[t]], W^2 - R, W]; de = PolynomialRemainder[Expand[Denominator[t]], W^2 - R, W];
   dc = de /. W -> -W;
   nr = PolynomialRemainder[Expand[nu dc], W^2 - R, W]; dr = PolynomialRemainder[Expand[de dc], W^2 - R, W];
   If[! FreeQ[dr, W] || Together[Coefficient[nr, W, 1]] =!= 0, $Failed, Together[(nr /. W -> 0)/dr]]];
rootBlock[m_, R_] := Module[{r, Ts, ms, sub, s0, k, w, my, Tf = IdentityMatrix[Length[m]], bf, pairs, sqs, den, Ty, my2, okb, bb, tr, t, Tb,
    ybar, Cg, vp, vm, V, chi, Ty2, Trat, At},
   r = TimeConstrained[normS[m, R], 900, $Failed];
   If[! ListQ[r] || ! MatrixQ[r[[1]]], Return[{"normS failed", $Failed}]]; {Ts, ms} = r;
   sub = eulerSubReg[R, y, Union[linPts[ms, s23], {1, -2, 5, -3}]];
   If[sub === $Failed, Return[{"no regular rational point on w^2 = R", $Failed}]];
   s0 = Limit[sub, y -> Infinity]; k = Sqrt[R /. s23 -> s0]; w = Together[k + y (sub - s0)];
   If[Together[w^2 - (R /. s23 -> sub)] =!= 0, Return[{"Euler parametrization check failed", $Failed}]];
   my = Together[(ms /. s23 -> sub) D[sub, y]];
   If[! FuchsianQ[my, y], NewDSystem[bf, y -> my, Print -> False];
    With[{tf = Quiet[CheckAbort[Fuchsify[bf, y], $Failed]]}, If[MatrixQ[tf], Transform[bf, tf, Print -> False]; Tf = tf; my = Together[bf[y]]]]];
   den = First[Select[FactorList[Numerator[Together[R /. s23 -> sub]]], ! FreeQ[#[[1]], y] && EvenQ[#[[2]]] &]][[1]];
   sqs = Select[linPts[ms, s23], sqQ[R, #] &];
   pairs = Table[Union[y /. Solve[Numerator[Together[sub - p]] == 0, y]], {p, sqs}];
   With[{rb = TimeConstrained[balY[my, den, pairs], 900, $Failed]}, If[ListQ[rb], {Ty, my2, okb} = rb, {Ty, my2, okb} = {IdentityMatrix[Length[m]], my, False}]];
   NewDSystem[bb, y -> my2, Print -> False];
   If[! okb, With[{tq = TimeConstrained[Quiet[CheckAbort[Rookie[bb, y, eps, Join[{den}, monicLin[Denominators[bb], y], {1/y}]], $Failed]], 600, $Failed]},
      If[MatrixQ[tq], Transform[bb, tq, Print -> False]; Ty = Together[Ty . tq]; okb = True]]];
   t = If[okb, TimeConstrained[factorOut[bb, y], 600, $Failed], $Failed];
   If[okb && ! MatrixQ[t], t = TimeConstrained[factorS[bb[y], y], 600, $Failed]];
   If[! MatrixQ[t], Return[{"no eps-form in y (balances ok: " <> ToString[okb] <> ")", $Failed}]];
   Tb = Together[(Ts /. s23 -> sub) . Tf . Ty . t];
   ybar = Together[(-w - k)/(sub - s0)];
   Cg = Together[Inverse[Tb /. y -> ybar] . Tb];
   If[! FreeQ[Cg, y], Return[{"Galois matrix not constant", $Failed}]];
   vp = NullSpace[Cg - IdentityMatrix[Length[m]]]; vm = NullSpace[Cg + IdentityMatrix[Length[m]]];
   If[Length[vp] + Length[vm] =!= Length[m], Return[{"Galois matrix not diagonalizable", $Failed}]];
   V = Transpose[Join[vp, vm]]; chi = Join[ConstantArray[0, Length[vp]], ConstantArray[1, Length[vm]]];
   Trat = Map[toS[#, R, k, s0] &, Together[Tb . V . DiagonalMatrix[w^chi]], {2}];
   If[! FreeQ[Trat, $Failed], Return[{"T not rational in s23", $Failed}]];
   At = chkBlock[m, Trat, chi, R];
   If[At === $Failed, {"check failed", $Failed}, {"ok", <|"type" -> "root", "R" -> R, "chi" -> chi, "T" -> Trat, "At" -> At|>}]];
out = {}; nfail = 0;
Do[Module[{ii = inds[[kb]], m, rads, t, res, tb = AbsoluteTime[]},
   m = Together[Bs[[ii, ii]]];
   rads = radicands[m];
   res = Which[
     rads === {},
     t = TimeConstrained[blockT[m, s23], 600, $Failed]; If[! MatrixQ[t], t = TimeConstrained[balRoute[m, s23], 300, $Failed]];
     If[MatrixQ[t], With[{At = chkBlock[m, Together[t], ConstantArray[0, Length[ii]], None]},
       If[At === $Failed, {"rational: check failed", $Failed}, {"ok", <|"type" -> "rational", "R" -> None, "chi" -> ConstantArray[0, Length[ii]], "T" -> Together[t], "At" -> At|>}]],
      {"rational: no eps-form", $Failed}],
     Length[rads] == 1, rootBlock[m, First[rads]],
     True, {"radicands " <> ToString[InputForm[rads]], $Failed}];
   If[res[[2]] === $Failed, nfail++; AppendTo[out, <|"idx" -> ii, "type" -> "failed", "why" -> res[[1]], "rads" -> rads|>],
    AppendTo[out, Join[<|"idx" -> ii|>, res[[2]]]]];
   stamp["block ", kb, " ", ii, ": ", res[[1]], If[res[[2]] =!= $Failed, " " <> res[[2]]["type"] <> If[res[[2]]["R"] =!= None, " " <> ToString[InputForm[res[[2]]["R"]]] <> " chi " <> ToString[res[[2]]["chi"]], ""], ""],
    " (", Round[AbsoluteTime[] - tb], " s)"]], {kb, Length[inds]}];
Put[out, odir <> "Kfam/" <> fam <> suf <> "_gblk.m"];
stamp["blocks: ", Length[inds], "; failed ", nfail, "; by type ", Tally[#["type"] & /@ out]];

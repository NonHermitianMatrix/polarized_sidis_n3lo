(* x152g_gframe (2026-12-14, notes item 242(u)) = x152e without the partial-fraction normal form.  pf2 (x152e) and pfQ (x152f) both run
   Apart in s23 with eps symbolic; the frames carry mixed (s23, eps) denominator factors (apparent points moving with eps), where that is a
   bivariate problem: x152f did not finish one 9214-leaf entry of F24 in 20 min.  Nothing needs partial fractions: every entry is kept as a
   reduced fraction N/D (Together); the pole order at s23 = 0 is -(ord0 N - ord0 D) (valuation, additive, exact without factoring), the eps
   valuation likewise; Lee's step needs only Laurent coefficients at 0, computed from the coefficient lists of N and D (a_m = (n_m -
   Sum_j d_j a_(m-j))/d_0).  Same rational functions, so the same frame as x152e. *)
(* x152e_gframe = x152d without the pf-versus-pf2 comparison; a failed block needs a flag frame or a flag4 frame (x152b), not both. *)
(* x152d_gframe = x152c with one Apart per entry in the partial-fraction normal form (pf2), checked against pf on 20 entries (notes item 202). *)
(* x152c_gframe = x152_gframe with each block inverse computed once and stage stamps in the frame assembly (notes item 202). *)
(* x152_gframe (2026-12-08, notes item 194) = x120_gframe with two changes:
   (1) a failed block with a step-4 frame Kfam/<fam><suf>_flag4_<idx>.m (shear4.py: shearing J_R = J~_R/s23 of the rows with 1/s23^2, then the
       balance (1-P) + s23 P of the residue eigenvalue 1 - 2 eps) uses it instead of the flag frame: Fuchsian at 0, R_0 nilpotent (F25, F84, F145);
   (2) Lee's Sylvester step (Ma0 + m) tau - tau Mb0 = C by a Jordan sweep when Mb0 (or Ma0) is eps times a rational constant matrix (goff9/geform
       blocks): Mb0 = eps V J V^-1, sigma = tau V, column k: (Ma0 + m - eps J_kk) sigma_k = (C V)_k + eps J_(k-1,k) sigma_(k-1); rows likewise for Ma0.
       Generic Solve otherwise (x120: 6 x 98 unknowns timed out after 1 h, F25). The solution is checked exactly at one rational eps. *)
(* x120_gframe (2026-12-08, notes items 184(d), 185): the FAMILY frame with the failed diagonal blocks replaced by their flag frames
   (blkgen.py + flagexp.py -> Kfam/<fam><suf>_flag_<i1>_<i2>_..m: rational T of the block in the twisted convention, Rc), all n0 masters
   of the discontinuity subsystem (no restriction to the part below the failed blocks).  Then goff9's Lee Fuchsification of every
   off-diagonal pair (unchanged code), NO constant step (the flag blocks keep their eps^0 parts: the residue at 0 is R0 + eps R1 + ..,
   R0 nilpotent), and block-level eps shifts (longest path on the block DAG) so that no entry has a negative power of eps.
   Output Kfam/<fam><suf>_gframe.m = <|"T", "M", "Rc", "S" -> Range[n0], "blocks", "pairs", "shift", "pole0"|>:
     f = T h~,  h~' = M h~  (M rational in s23 and eps, C = 1/2 dlog Rc already inside M); masters = diag(1/c) f as in x110zf.
   usage: x120_gframe.wls <fam> <suf> *)
(* x113_goff9 = x113_goff8 + Kfam/<fam>_sl_gblk2y.m (x114y). *)
(* x113_goff7 (2026-12-08, notes item 178(h)): x113_goff6 with algebraic numbers reduced before the rationality tests (x114t found
   that Together leaves exact residues at the roots of a quadratic radicand in unreduced radicals, F34 {4,30,37,38,40}):
   Q_i = (2/deg R_i) sum over all roots of the residue, RootReduce entrywise (manifestly rational when the residues agree);
   the quadratic-point local step and the forbidden-residue step reduce their coefficients with RootReduce before the test.
   x113_goff6 (2026-12-07, notes item 178(g)): x113_goff5 with two fixes found in its logs: (1) in the graded step at infinity the
   unknown matrix U has 0 where the exponent is not an integer, and Solve[..., Flatten[U]] got 0 as a variable, returned unevaluated,
   and sylvM produced garbage (ReplaceAll::reps, then Dot::rect); now only the uu/uq symbols are variables and a non-rule answer of
   Solve is a failure; (2) pf dropped no terms that Expand/Apart turn into 0, and canon[0] gave the key s23^-Infinity.
   x113_goff5: x113_goff4 with all block arithmetic in partial-fraction normal form in s23.
   An entry is sum_key c_key(eps) key, key = s23^j / prod f^k (f irreducible in s23, monic, possibly eps-dependent linear; j < deg f
   or a polynomial term), c_key Together-ed in eps only.  goff4 combined each entry into one fraction after every step, and the
   numerator swelled with every new letter (F87 pair {18,2}: 1.3k -> 77k -> 36M leaves, 1100 s for one Sylvester step); the pf form
   of a Fuchsian block is a few terms per letter, and Lee's local steps only read Laurent/Taylor coefficients.
   Same mathematics as goff4 (notes item 178(g)): per off-diagonal pair, in Lee's order,
   (i) infinity, graded: g_ij = deg Y_ij + (d_i - d_j)/2 <= -1 (d = deg R^chi), t_ij = D_ij s^(G+1-(d_i-d_j)/2),
       MaH.D - D.MbH - (G+1-(d_i-d_j)/2) D = -Ycoef (non-resonant: eps(l-l') - (G+1));
   (ii) finite points of pole order p >= 2 (rational, eps-dependent, quadratic via a root and its conjugate):
       (Ma0 + m) tau_m - tau_m Mb0 = -(Y_{-(m+1)} + sum_{k>m} (Ma_{k-m} tau_k - tau_k Mb_{k-m}));
       at eps-dependent points the residue must vanish (integrals regular there);
   (iii) forbidden residues (row not odd under f, column odd under f) at the roots of f: t = tau(s), deg tau < deg f.
   Constant step by elimination (item 178(f).2), done per pf key: X = sum_key key tc^-1 B_key tc.
   The global ansatz fallback of goff..goff4 is dropped (it timed out on every pair where it was needed).
   Final check exact at three rational points (s23, eps): Bs T - T' = T (eps At - C), det T != 0.
   chi is taken from Rc (x114j writes "chi" -> Boole[# =!= 1] & /@ Rc, which parses as a map of rules: last component only).
   Input: Kfam/<fam><suf>_b0.m (Bs), _gblk.m (x113_gblock), _gblk2.m (x114j/x114k, replaces failed blocks).
   Output Kfam/<fam><suf>_geform.m = <|"T", "At", "Rc", "chi", "S", ...|>:  h = T h~,  h~' = (eps At - C) h~,  C = diag(1/2 dlog Rc).
   usage: x113_goff7.wls <fam> <suf> *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; suf = args[[2]];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m"];
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
monic[f_] := Expand[f/Coefficient[f, s23, Exponent[f, s23]]];
facsOf[x_] := Union[monic /@ Select[Union[Flatten[FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[{x}]]], ! FreeQ[#, s23] && FreeQ[#, eps] &]];
togA[x_] := Together[x, Extension -> Automatic];
(* ---- partial-fraction normal form ---- *)
pfTerms[e_] := If[Head[e] === Plus, List @@ e, {e}];
nf[g_] := Together[g/Coefficient[g, s23, Exponent[g, s23]]];
canon[t_] := Module[{fl = Select[FactorList[Denominator[t]], ! FreeQ[#[[1]], s23] &], key},
   key = s23^Exponent[Numerator[t], s23]/(Times @@ (nf[#[[1]]]^#[[2]] & /@ fl));
   {key, Together[t/key]}];
pf[e_] := If[e === 0, 0, Total[KeyValueMap[#2 #1 &, DeleteCases[
      Merge[Rule @@@ (canon /@ DeleteCases[Flatten[pfTerms[Expand[Apart[#, s23], s23]] & /@ DeleteCases[pfTerms[Expand[e, s23]], 0]], 0]), Together[Total[#]] &], 0]]]];
(* x152d: one Apart per entry.  pf expands the numerator into monomials and calls Apart on each monomial / D, refactoring the same
   bivariate D(s23, eps) once per monomial (pfM of the assembled Bt: > 1 h).  The partial-fraction normal form is unique, so Apart of the
   whole fraction, then the same monomial split and key merge, gives the same result. *)
pfOld[e_] := pf[e];
pf2[e_] := If[e === 0, 0, Total[KeyValueMap[#2 #1 &, DeleteCases[
      Merge[Rule @@@ (canon /@ DeleteCases[pfTerms[Expand[Apart[Together[e], s23], s23]], 0]), Together[Total[#]] &], 0]]]];
togE[e_] := If[e === 0, 0, Together[e]];
pfM[m_] := Map[togE, m, {2}];   (* x152g: reduced fractions, no partial fractions *)
pfPoles[e_] := Module[{as = Association[]}, If[e =!= 0, Do[Do[If[! FreeQ[fe[[1]], s23], With[{k = nf[fe[[1]]]}, as[k] = Max[Lookup[as, k, 0], fe[[2]]]]],
      {fe, FactorList[Denominator[t]]}], {t, pfTerms[e]}]]; as];
pfPolesM[x_] := Merge[pfPoles /@ Flatten[x], Max];
(* exact degree at infinity if >= lmin, else -Infinity *)
degIpf[e_, lmin_] := If[e === 0, -Infinity, Module[{U, ser},
    U = Max[(Exponent[Numerator[#], s23] - Exponent[Denominator[#], s23]) & /@ pfTerms[e]];
    If[U < lmin, Return[-Infinity, Module]];
    ser = Series[e /. s23 -> 1/ww, {ww, 0, -lmin}];
    Do[If[Together[SeriesCoefficient[ser, -l]] =!= 0, Return[l, Module]], {l, U, lmin, -1}]; -Infinity]];
lcInfE[e_, l_] := If[e === 0 || ! IntegerQ[l], 0, Together[SeriesCoefficient[e /. s23 -> 1/ww, {ww, 0, -l}]]];
(* x152g: Laurent coefficient of s23^o at s23 = 0 from the coefficient lists of numerator and denominator *)
frac[e_] := If[Head[e] === Plus, Together[e], e];
lc0[e_, o_] := lc0[e, o] = Module[{t = frac[e], nl, dl, vN, vD, m, a},
   nl = CoefficientList[Numerator[t], s23]; dl = CoefficientList[Denominator[t], s23];
   vN = LengthWhile[nl, # === 0 &]; vD = LengthWhile[dl, # === 0 &]; m = o - (vN - vD);
   If[m < 0, 0, nl = Drop[nl, vN]; dl = Drop[dl, vD]; a = ConstantArray[0, m + 1];
    Do[a[[i + 1]] = togA[(If[i < Length[nl], nl[[i + 1]], 0] - Sum[If[j < Length[dl], dl[[j + 1]] a[[i - j + 1]], 0], {j, 1, i}])/dl[[1]]], {i, 0, m}];
    a[[m + 1]]]];
lcPE[e_, pt_, o_] := If[e === 0, 0, If[pt === 0, lc0[e, o], togA[SeriesCoefficient[e /. s23 -> pt + zz, {zz, 0, o}]]]];
lcP[x_, pt_, o_] := Map[lcPE[#, pt, o] &, x, {2}];
(* goff7: rational function of s23 with algebraic coefficients -> numerator and denominator coefficients RootReduce-d *)
rrE[e_] := If[e === 0, 0, With[{t = Together[e]}, Together[Collect[Numerator[t], {s23, eps}, RootReduce]/Collect[Denominator[t], {s23, eps}, RootReduce]]]];
rrM[x_] := Map[rrE, x, {2}];
(* ---- input ---- *)
Bs = Get[odir <> "Kfam/" <> fam <> suf <> "_b0.m"]["Bs"]; n0 = Length[Bs];
gb = Get[odir <> "Kfam/" <> fam <> suf <> "_gblk.m"];
If[FileExistsQ[odir <> "Kfam/" <> fam <> suf <> "_gblk2.m"], With[{g2 = Get[odir <> "Kfam/" <> fam <> suf <> "_gblk2.m"]},
   gb = Map[Function[g, With[{h = SelectFirst[g2, #["idx"] === g["idx"] &, None]}, If[g["type"] === "failed" && h =!= None, h, g]]], gb];
   stamp["merged ", Length[g2], " blocks of gblk2"]]];
Do[If[FileExistsQ[odir <> "Kfam/" <> fam <> suf <> fx], With[{g3 = Get[odir <> "Kfam/" <> fam <> suf <> fx]},   (* x116 twin transfers, x114w step A, x114x eigen step *)
   gb = Map[Function[g, With[{h = SelectFirst[g3, #["idx"] === g["idx"] &, None]}, If[g["type"] === "failed" && h =!= None, h, g]]], gb];
   stamp["merged ", Length[g3], " blocks of ", fx]]], {fx, {"_gblk3.m", "_gblk2w.m", "_gblk2x.m", "_gblk2y.m"}}];
With[{gf = odir <> "Kfam/" <> fam <> suf <> "_geform.m"}, If[FileExistsQ[gf], With[{g = Get[gf]}, If[g["At"] =!= None && g["S"] =!= {},
    gb = Prepend[Select[gb, ! SubsetQ[g["S"], #["idx"]] &], <|"idx" -> g["S"], "type" -> "geform", "T" -> g["T"], "At" -> g["At"], "Rc" -> g["Rc"]|>];
    stamp["goff9 subsystem used as one block: ", Length[g["S"]], " masters"]]]]];
fail = Select[gb, #["type"] === "failed" &][[All, "idx"]];
flagF[ix_] := odir <> "Kfam/" <> fam <> suf <> "_flag_" <> StringRiffle[ToString /@ ix, "_"] <> ".m";
flagF4[ix_] := odir <> "Kfam/" <> fam <> suf <> "_flag4_" <> StringRiffle[ToString /@ ix, "_"] <> ".m";
miss = Select[fail, ! FileExistsQ[flagF[#]] && ! FileExistsQ[flagF4[#]] &];   (* x152e: the raw-block step-4 frame alone suffices *)
If[miss =!= {}, stamp["flag frames missing for failed blocks ", miss]; Exit[2]];
gb = Map[If[#["type"] === "failed", If[FileExistsQ[flagF4[#["idx"]]], stamp["step-4 frame (shear + balance) for ", #["idx"]]; Get[flagF4[#["idx"]]], Get[flagF[#["idx"]]]], #] &, gb];
stamp["failed blocks replaced by flag frames: ", fail];
S = Range[n0]; n = n0; K = Length[gb]; idx = gb[[All, "idx"]];
Rc = ConstantArray[1, n];
Do[If[KeyExistsQ[gb[[b]], "Rc"], Rc[[gb[[b, "idx"]]]] = gb[[b, "Rc"]],
   Do[If[gb[[b, "chi"]][[i]] == 1, Rc[[gb[[b, "idx"]][[i]]]] = gb[[b, "R"]]], {i, Length[gb[[b, "idx"]]]}]], {b, K}];
chi = Boole[# =!= 1] & /@ Rc;
Cd = Together[D[Rc, s23]/(2 Rc)]; Rcm = If[# === 1, 1, monic[#]] & /@ Rc;
T = ConstantArray[0, {n, n}]; Do[T[[idx[[b]], idx[[b]]]] = gb[[b, "T"]], {b, K}]; T = pfM[T];
Bt = ConstantArray[0, {n, n}];
(* x152c: the inverse frame of each block once (x152 recomputed Inverse[T_a] for every coupled pair: hours for the 34-master goff9 block) *)
TinvB[b_] := TinvB[b] = With[{tt = AbsoluteTiming[Together[Inverse[gb[[b, "T"]]]]]},
    If[tt[[1]] > 5, stamp["   inverse frame of block ", idx[[b]], ": ", Round[tt[[1]]], " s, leaves ", LeafCount[tt[[2]]]]]; tt[[2]]];
Do[Bt[[idx[[b]], idx[[b]]]] = If[gb[[b, "type"]] === "flag", Together[TinvB[b] . (Bs[[idx[[b]], idx[[b]]]] . gb[[b, "T"]] - D[gb[[b, "T"]], s23])],
    eps gb[[b, "At"]] - DiagonalMatrix[Cd[[idx[[b]]]]]], {b, K}];
stamp["diagonal blocks transformed"];
Do[If[a =!= b && Union[Flatten[Bs[[idx[[a]], idx[[b]]]]]] =!= {0},
   With[{tt = AbsoluteTiming[Together[TinvB[a] . Bs[[idx[[a]], idx[[b]]]] . gb[[b, "T"]]]]}, Bt[[idx[[a]], idx[[b]]]] = tt[[2]];
    If[tt[[1]] > 10, stamp["   off-diagonal ", {idx[[a]], idx[[b]]}, ": ", Round[tt[[1]]], " s, leaves ", LeafCount[tt[[2]]]]]]], {a, K}, {b, K}];
stamp["off-diagonal blocks transformed; leaves of Bt ", LeafCount[Bt]];

Do[Bt[[idx[[b]], idx[[b]]]] = pfM[Bt[[idx[[b]], idx[[b]]]]], {b, K}];   (* x152g: off-diagonal blocks are reduced fractions from the assembly *)
stamp["Bt as reduced fractions"];
dep = Flatten[Table[If[a =!= b && Union[Flatten[Bt[[idx[[a]], idx[[b]]]]]] =!= {0}, b -> a, Nothing], {a, K}, {b, K}]];
ord = TopologicalSort[Graph[Range[K], dep]]; pos = Association[Thread[ord -> Range[K]]];
stamp[fam, suf, ": ", n, " masters, ", K, " blocks, ", Length[dep], " coupled pairs; odd components ", Total[chi], " (radicands ", Union[DeleteCases[Rcm, 1]], ")"];
(* ---- pole order at s23 = 0 of a block (Lee's local step only at s23 = 0; other points are not needed for step 4) ---- *)
(* x152g: pole order at s23 = 0 from the s23 valuation of numerator and denominator *)
ord0[e_] := With[{t = frac[e]}, Exponent[Numerator[t], s23, Min] - Exponent[Denominator[t], s23, Min]];
p0[x_] := Max[Append[-ord0 /@ DeleteCases[Flatten[x], 0], 0]];
diagBad = Select[Range[K], p0[Bt[[idx[[#]], idx[[#]]]]] >= 2 &];
stamp["diagonal blocks with a pole of order >= 2 at s23 = 0: ", idx[[diagBad]]];
(* ---- Lee's local reduction of one off-diagonal block ---- *)
sylvM[lhs_, R_, mask_, U_] := Module[{eqs, sol},
   eqs = Flatten[MapThread[If[#3, #1 - #2, Nothing] &, {lhs, R, mask}, 2]];
   If[eqs === {}, Return[0 U]];
   sol = Quiet[Solve[eqs == 0, Cases[Flatten[U], _uu]]];
   If[! ListQ[sol] || sol === {} || ! ListQ[sol[[1]]], $Failed, togA[U /. sol[[1]] /. uu[__] -> 0]]];
(* x152: Jordan sweep for an eps-form residue (eps times a rational constant matrix) *)
epsConstJ[M_] := With[{B1 = Together[M/eps]}, If[M =!= 0 M && FreeQ[B1, eps] && FreeQ[B1, s23], With[{jd = Quiet[JordanDecomposition[B1]]},
     If[ListQ[jd] && AllTrue[Flatten[jd], Element[#, Rationals] &], jd, None]], None]];
sylvF[Ma0_, Mb0_, m_, C_, U_] := Module[{na = Length[C], nb = Length[C[[1]]], jb, ja, V, J, Cv, sg, W, Kk, Cw, rh, res},
   jb = epsConstJ[Mb0]; ja = If[jb === None, epsConstJ[Ma0], None];
   res = Which[
     MatrixQ[Mb0] && (Mb0 === 0 Mb0), Transpose[Table[LinearSolve[Ma0 + m IdentityMatrix[na], Transpose[C][[k]]], {k, nb}]],
     jb =!= None, {V, J} = jb; Cv = C . V; sg = ConstantArray[0, {nb, na}];
      Do[sg[[k]] = Together[LinearSolve[Ma0 + (m - eps J[[k, k]]) IdentityMatrix[na], Transpose[Cv][[k]] + If[k > 1, eps J[[k - 1, k]] sg[[k - 1]], 0]]], {k, nb}];
      Together[Transpose[sg] . Inverse[V]],
     ja =!= None, {W, Kk} = ja; Cw = Inverse[W] . C; sg = ConstantArray[0, {na, nb}];
      Do[rh = Cw[[k]] - If[k < na, eps Kk[[k, k + 1]] sg[[k + 1]], 0];
       sg[[k]] = Together[LinearSolve[Transpose[(m + eps Kk[[k, k]]) IdentityMatrix[nb] - Mb0], rh]], {k, na, 1, -1}];
      Together[W . sg],
     True, sylvM[(Ma0 + m IdentityMatrix[na]) . U - U . Mb0, C, ConstantArray[True, {na, nb}], U]];
   If[res === $Failed, Return[$Failed]];
   If[Union[Flatten[Together[((Ma0 + m IdentityMatrix[na]) . res - res . Mb0 - C) /. eps -> 3/17]]] =!= {0}, Print["x152 sylvF: check failed"]; Return[$Failed]];
   togA[res]];
locT[Y_, Ma_, Mb_, pt_, p_] := Module[{na = Length[Y], nb = Length[Y[[1]]], XL, MaL, MbL, tau = Association[], U},
   XL[m_] := XL[m] = lcP[Y, pt, -m]; MaL[j_] := MaL[j] = lcP[Ma, pt, j - 1]; MbL[j_] := MbL[j] = lcP[Mb, pt, j - 1];
   Do[U = Array[uu, {na, nb}];
    tau[m] = sylvF[MaL[0], MbL[0], m, -(XL[m + 1] + Sum[MaL[k - m] . tau[k] - tau[k] . MbL[k - m], {k, m + 1, p - 1}]), U];
    If[tau[m] === $Failed, Return[$Failed, Module]], {m, p - 1, 1, -1}];
   Sum[tau[m]/(s23 - pt)^m, {m, 1, p - 1}]];
locPair[a_, b_] := Module[{ia = idx[[a]], ib = idx[[b]], Ma, Mb, tt, Y, p, t1, app},
   Ma = Bt[[ia, ia]]; Mb = Bt[[ib, ib]]; Y = Bt[[ia, ib]]; tt = ConstantArray[0, {Length[ia], Length[ib]}];
   app[x_] := (tt = pfM[tt + x]; Y = pfM[Y + Ma . x - x . Mb - D[x, s23]]);
   Do[p = p0[Y]; If[p <= 1, Break[]]; t1 = locT[Y, Ma, Mb, 0, p];
    If[t1 === $Failed, Return[{"pole order " <> ToString[p] <> " at 0 not reduced", tt}, Module]]; app[t1], {20}];
   {If[p0[Y] <= 1, "local: Fuchsian", "local: not Fuchsian at 0"], tt}];
(* T -> T (1 + E_ab tt) on h; Bt -> (1 - E tt)(Bt (1 + E tt) - E tt'), only rows/columns that change *)
upd[a_, b_, tt_] := Module[{ia = idx[[a]], ib = idx[[b]], rs, cs},
   rs = Select[Range[n], Union[T[[#, ia]]] =!= {0} &]; T[[rs, ib]] = pfM[T[[rs, ib]] + T[[rs, ia]] . tt];
   rs = Select[Range[n], Union[Bt[[#, ia]]] =!= {0} &]; Bt[[rs, ib]] = pfM[Bt[[rs, ib]] + Bt[[rs, ia]] . tt];
   cs = Select[Range[n], Union[Bt[[ib, #]]] =!= {0} &]; Bt[[ia, cs]] = pfM[Bt[[ia, cs]] - tt . Bt[[ib, cs]]];
   Bt[[ia, ib]] = pfM[Bt[[ia, ib]] - D[tt, s23]]];
pairs = SortBy[Flatten[Table[If[pos[b] < pos[a], {a, b}, Nothing], {a, K}, {b, K}], 1], {pos[#[[1]]] - pos[#[[2]]], pos[#[[1]]]} &];
log = {};
Do[Module[{a = pr[[1]], b = pr[[2]], ia, ib, r, tb = AbsoluteTime[]},
   ia = idx[[a]]; ib = idx[[b]];
   If[Union[Flatten[Bt[[ia, ib]]]] === {0}, Continue[]];
   If[p0[Bt[[ia, ib]]] <= 1, AppendTo[log, {a, b, "Fuchsian"}]; Continue[]];
   r = TimeConstrained[locPair[a, b], 3600, {"time-out (local)", $Failed}];
   AppendTo[log, {a, b, r[[1]]}];
   stamp["pair ", {a, b}, " ", {Length[ia], Length[ib]}, ": ", r[[1]], " (", Round[AbsoluteTime[] - tb], " s)"];
   If[MatrixQ[r[[2]]], upd[a, b, r[[2]]]]], {pr, pairs}];
nfF = Select[log, #[[3]] =!= "Fuchsian" && #[[3]] =!= "local: Fuchsian" &];
stamp["Fuchsification: ", Count[log, {_, _, "Fuchsian"}], " pairs already Fuchsian, ", Count[log, {_, _, "local: Fuchsian"}], " made Fuchsian, failed ", nfF];
(* ---- block-level eps shifts: h~_a -> eps^sig_a h~_a, Bt_ab -> eps^(sig_b - sig_a) Bt_ab; sig_a = min(0, min_b (sig_b + v_ab)) in topological order ---- *)
ordE[x_] := If[x === 0, Infinity, With[{t = frac[x]}, Exponent[Numerator[t], eps, Min] - Exponent[Denominator[t], eps, Min]]];   (* x152g: no re-Together *)
vab[a_, b_] := Min[Append[Map[ordE, Flatten[Bt[[idx[[a]], idx[[b]]]]]], Infinity]];
sig = Association[];
Do[sig[a] = Min[0, Min[Append[Table[If[b =!= a && pos[b] < pos[a], sig[b] + vab[a, b], Infinity], {b, K}], Infinity]]], {a, ord}];
If[Min[Table[vab[b, b], {b, K}]] < 0, stamp["negative eps power inside a diagonal block: ", Select[Range[K], vab[#, #] < 0 &]]];
sv = ConstantArray[0, n]; Do[sv[[idx[[b]]]] = sig[b], {b, K}];
T = pfM[Table[T[[i, j]] eps^sv[[j]], {i, n}, {j, n}]]; Bt = pfM[Table[Bt[[i, j]] eps^(sv[[j]] - sv[[i]]), {i, n}, {j, n}]];
stamp["eps shifts ", Tally[sv], "; lowest eps power in M: ", Min[Map[ordE, Flatten[Bt]]]];
(* ---- pole order at s23 = 0 (step 4 needs Fuchsian there) ---- *)
pole0 = p0[Bt];
stamp["pole order of M at s23 = 0: ", pole0];
(* ---- final check, exact at rational points: Bs T - T' = T M ---- *)
Module[{pts, ok = True, dT = D[T, s23], sub, Tv},
  pts = Take[Select[{{2/7, 1/13}, {-5/3, 3/17}, {11/9, -2/19}, {13/7, 5/23}, {-1/9, -3/29}, {17/5, 7/31}},
     FreeQ[Quiet[{Bs, T, dT, Bt} /. {s23 -> #[[1]], eps -> #[[2]]}], ComplexInfinity | Indeterminate] &], UpTo[3]];
  Do[sub = {s23 -> p[[1]], eps -> p[[2]]}; Tv = Together[T /. sub];
   ok = ok && Det[Tv] =!= 0 && Union[Flatten[Together[(Bs /. sub) . Tv - Together[dT /. sub] - Tv . Together[Bt /. sub]]]] === {0}, {p, pts}];
  stamp["final check at ", Length[pts], " rational points (s23, eps): ", ok]; If[! ok || Length[pts] < 3, Print["CHECK FAILED"]; Exit[3]]];
Put[<|"T" -> T, "M" -> Bt, "Rc" -> Rc, "S" -> S, "blocks" -> idx, "pairs" -> log, "shift" -> sv, "pole0" -> pole0|>, odir <> "Kfam/" <> fam <> suf <> "_gframe.m"];
stamp["done"];

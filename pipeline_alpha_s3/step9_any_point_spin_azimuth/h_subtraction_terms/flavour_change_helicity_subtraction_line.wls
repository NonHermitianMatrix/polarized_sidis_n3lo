(* flavour_change_helicity_subtraction_line.wls: One line integral. *)
(* flavour_change_helicity_subtraction_line = helicity_subtraction_line (2026-12-27): HELICITY block of q -> q' (qp) and q -> qbar' (qpb), q' another flavour.  Labels: r = e_q'/e_q; one-loop and counterterm files
   cm1 = r, cm2 = r^2; two-loop family sums cc = r (ca, cb are the spin constants of the helicity set).  Former header follows. *)
(* helicity_subtraction_line (2026-12-23) = y35_ctline with every one-loop coefficient file already on the line (K1fc4_HH_<line>.m, K1fc_q_HH_<line>.m,
   K1fc_gg_HH_<line>.m of helicity_one_loop_at_point), and an exit if the kernel library was not read.  Former header follows. *)
(* y35_ctline (2026-12-23, notes 245(i), class 3) = subtraction_line_more_digits / linear_gluon_subtraction_line for the helicity blocks HH of all channels.  Changes:
   kernel table = helicity kernels at leading order (aS/(4 pi)); the eps term of the quark-quark entry, 2 CF 4 eps (1-x) (first-order
   helicity restoration), is the separate regular kernel "z<-z" = 2 CF 4 (1-x), which the combination helicity_subtraction_terms takes with the weight eps;
   one-loop coefficients of the block: K1fc4_HH.m (qq, qqbar, gq, qg; y31_K1), K1fc_gg_HH_<line>.m (gg; helicity_one_loop_gg), K1fc_q_HH.m (flavour
   sums qall, allq with the channel signs inside; one_loop_coefficients_helicity_flavour_sums); sign = sign of the unpolarized channel times the channel sign of helicity_signs.m.
   Former header follows. *)
(* linear_gluon_subtraction_line (2026-12-23, notes 245(i), class 4) = subtraction_line_more_digits for the linear-gluon blocks, env CTSET = LI | LO: the one-loop
   coefficients are those of the block (K1fc4_<set>.m of one_loop_coefficients_linear_gluon, K1fc_gg_<set>_<line>.m of linear_gluon_one_loop_gg) and the kernel table has the
   linear gluon kernel "gL<-gL" = 4 CA (-1 + [1/(1-x)]_+) + b0 delta(1-x) (splitting_kernels_linear_gluon.m header).  Nothing else changed. *)
(* subtraction_line (2026-12-24, notes 245(i)): the line convolution of x220k (= x471b_ctline) without the expansion into words.
   Same integrand, groups, residue rule at y = 0 and delta(s23) part; changed: the y integration of each eps coefficient is done by
   tanh-sinh quadrature.  Per group with end-point exponent y^(-a eps) (a = 1; a = 2 for the soft box):
     Int_0^Y y^(-a eps) [kerR T](y) dy = Sum_nodes [ kr T + kA (T - T(Y))/(Y - y) - P-part/y ] + FP of the P-part - P/(a eps),
   T = y^(-a eps) w e(v) pref0 Sum_j K_j C_j, P = Res_(y=0) of kerR T y^(a eps) (simple poles only, checked).
   G2: PolyLog of the rational argument; G3: G(letters(y, rb); 1) with rb = Sqrt[b2(y)] numeric (no Euler substitution, no fibration).
   omega_2 at the point is T(Y) summed over the groups (no w2G.m needed).
   usage as x220k: line kernel channel projection; env CTDIR (inputs), CTOUT (output directory), CTPT = s,t,s23.
   output $CTOUT/ctl/<line>_<kernel>_<channel>_<projection>.m:
     <|"ords" -> -3..1, "total" -> numbers times colour monomials, "w2" -> T(Y) (sign of the channel included), "conv" -> ..|> *)
$HistoryLength = 0; odir = Environment["CTDIR"]; wdir = Environment["CTOUT"]; $MaxExtraPrecision = 4000;
(* x528 = x520 with a digits argument: env CTDIG = requested digits (default 38).  Working precision dg + 60 (at least 120); range of the
   tanh-sinh variable from Pi Sinh[tmax] = (dg + 25) Log[10] (end pieces below 10^-dg including the powers of logarithms); step halved from
   1/8 until 17 (8 h)^-1 >= dg + 5 (measured with x520: 1e-17..1e-22 at h = 1/8, 1e-35..1e-42 at h = 1/16), at least down to 1/32. *)
dg = ToExpression[Environment["CTDIG"] /. $Failed -> "38"];
wp = Max[120, dg + 60]; tmax = Ceiling[ArcSinh[(dg + 25) Log[10]/Pi], 1/8]; mmax = Max[5, 3 + Ceiling[Log2[(dg + 5)/17]]];
Print["digits ", dg, ": working precision ", wp, ", tmax ", tmax, ", smallest step 1/", 2^mmax];
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
{ln, kern, ch, prj} = Take[$CommandLine, -4];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"];
{sv, tv, mv} = ToExpression["{" <> Environment["CTPT"] <> "}"]; kin0 = {sv, tv, mv};
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>;
kt = <|"u<-u" -> {2 kCF, Function[x, -1 - x], 2, 3/2}, "z<-z" -> {2 kCF, Function[x, 4 (1 - x)], 0, 0}, "g<-u" -> {2 kCF, Function[x, 2 - x], 0, 0},
   "u<-g" -> {1, Function[x, 2 x - 1], 0, 0}, "g<-g" -> {1, Function[x, 4 kCA (1 - 2 x)], 4 kCA, kb0}|>;
{kcol, kr, kA, kB} = kt[kern]; setN = Environment["CTSET"];
sigH = Get[odir <> "helicity_signs.m"];
sgn = Switch[ch, "gq", -1, "gg", ToExpression[Environment["X220_SGG"] /. $Failed -> "1"], _, 1] If[MemberQ[{"qall", "allq", "qp", "qpb"}, ch], 1, sigH[ch]];
kfile = Switch[ch, "qp" | "qpb", "K1fc_qo_HH_" <> ln <> ".m", "gg", "K1fc_gg_HH_" <> ln <> ".m", "qall" | "allq", "K1fc_q_HH_" <> ln <> ".m", _, "K1fc4_HH_" <> ln <> ".m"]; Print["K from ", kfile, ", sign ", sgn];
If[! MemberQ[{1, -1}, sgn], Print["FAIL: sign"]; Exit[1]];
If[! NumericQ[(kCA + kCF + kb0) /. {SUNN -> 3, Nf -> 5}], Print["FAIL: kernel library not loaded"]; Exit[1]];
Kall = Get[odir <> kfile]["K"][ch][prj];
ords = Range[-3, 1]; del = I/10^60;
ecoef[e_, o_ : ords] := With[{se = Series[e, {eps, 0, Max[o]}]}, If[Head[se] === SeriesData, Table[SeriesCoefficient[se, n], {n, o}], Table[If[n == 0, se, 0], {n, o}]]];
(* ======== line ======== *)
If[ln === "in",
  x0 = -tv/(mv - tv); vv = x0 + y; kinL = {vv (sv + 1) - 1, tv, vv (mv - tv) + tv}; wr = vv^(nxz[prj][[1]] - 1); lvC = 0; lvD = 0;
  pref0 = 9 Exp[EulerGamma eps] Gamma[1 - eps]/Gamma[2 - 2 eps] Exp[-eps Log[mv - tv]]; denB = 1,
  x0 = (sv - mv)/sv; vv = x0 + y; kinL = {sv, (tv + 1)/vv - 1, sv - (sv - mv)/vv}; wr = vv^(nxz[prj][[2]] - 2); lvC = 3; lvD = 2;
  pref0 = 9 Exp[EulerGamma eps] Gamma[1 - eps]/Gamma[2 - 2 eps] Exp[-eps Log[sv]]; denB = vv];
Yv = 1 - x0; kerR = kr[vv] + kA/(1 - vv);
If[Together[kinL[[3]] /. y -> 0] =!= 0 || Together[(kinL /. y -> Yv) - kin0] =!= {0, 0, 0}, Print["FAIL: line kinematics"]; Exit[1]];
Kl = Association[KeyValueMap[#1 -> Together[sgn #2 /. {s -> kinL[[1]], t -> kinL[[2]], s23 -> kinL[[3]]}] &, Kall]];
stamp[ln, " ", kern, " ", ch, " ", prj, ": x0 = ", x0, ", Y = ", Yv, ", masters ", Length[Kl]];
(* pole order of a rational function of x at 0 *)
ordAt0[e_, x_] := Module[{tg = Together[e], f}, f[p_] := Module[{q = p, k = 0}, If[q === 0, Return[-Infinity]]; While[(q /. x -> 0) === 0, q = Cancel[q/x]; k++]; k];
   f[Denominator[tg]] - f[Numerator[tg]]];
(* ======== cut masters ======== *)
cutKeys = Select[Keys[Kl], ListQ[#] && MemberQ[#, 1] && MemberQ[#, 8] && VectorQ[#, IntegerQ] &];
massless[i_] := TrueQ[Simplify[cdat[i, kin0][[3]]]];
grp = GroupBy[cutKeys, Which[Length[#] == 2, "G1", Length[#] == 4 && AllTrue[Complement[#, {1, 8}], massless], "G2", True, "G3"] &];
Print["groups: ", InputForm[grp]];
(* orientation signs along the line: a(y) must not vanish on [0, Y] *)
sgnL[aexpr_] := Module[{rt = If[FreeQ[Numerator[Together[aexpr]], y], {}, Select[y /. Solve[Numerator[Together[aexpr]] == 0, y, Reals], 0 <= # <= Yv &]]},
   If[rt =!= {}, Print["FAIL: orientation changes along the line ", aexpr, " at ", rt]; Exit[1]];
   Sign[aexpr /. y -> Yv/2]];
nK = 3;                                                                  (* K_j through eps^nK *)
(* x217c: only the bubble {1,8} has a coefficient with an eps pole (simple, all channels); its cut is exactly 1, so no deeper cut expansion is needed *)
kE[key_] := kE[key] = With[{se = Series[Kl[key], {eps, 0, nK}]}, If[Head[se] =!= SeriesData, Kl[key],
     If[se[[4]] < If[Length[key] == 2, -1, 0], Print["FAIL: eps pole of order ", -se[[4]], " in K ", key]; Exit[1]]; Normal[se]]];
kEc[key_] := kEc[key] = Table[Coefficient[kE[key], eps, k], {k, -1, nK}];
(* ======== entries {name, a, key, rational prefactor, eps-series of the function at a node, the same at y = 0} ======== *)
ent = {};
If[KeyExistsQ[grp, "G1"], AppendTo[ent, {"G1 " <> ToString[grp["G1"][[1]]], 1, grp["G1"][[1]], 1, Function[yq, 1], 1}]];
If[KeyExistsQ[grp, "G2"], Do[Module[{xs = Complement[key, {1, 8}], ax, ay, sx, sy, c, w, wn, wd, pre, iw, lw0},
     ax = Together[cdat[xs[[1]], kinL][[1]]]; ay = Together[cdat[xs[[2]], kinL][[1]]]; sx = sgnL[ax]; sy = sgnL[ay];
     c = Together[sx sy (ax ay - bbC[xs[[1]], xs[[2]], kinL])]; ax = sx ax; ay = sy ay; w = Together[1 - 2 ax ay/c];
     pre = -sx sy (1 - 2 eps)/(eps c);
     {wn, wd} = {Numerator[w], Denominator[w]} /. y -> 0;
     Which[wn === 0 && wd =!= 0,
      With[{w1 = w}, AppendTo[ent, {"G2 " <> ToString[key], 1, key, pre,
         Function[yq, With[{wv = N[w1 /. y -> yq, wp]}, 1 - Sum[eps^k PolyLog[k, wv], {k, 1, 4}]]], 1}]],
      wd === 0 && wn =!= 0,
      iw = Together[1/w];
      (* hard part: Li_k(1/w)/(1/w) is regular at y = 0, the factor 1/w goes to the rational prefactor *)
      With[{w1 = iw}, AppendTo[ent, {"G2 " <> ToString[key] <> " hard", 1, key, Together[pre iw],
         Function[yq, With[{wv = N[w1 /. y -> yq, wp]}, -eps Sum[(-eps)^k PolyLog[k + 1, wv]/wv, {k, 0, 3}]]], -eps Sum[(-eps)^k, {k, 0, 3}]}]];
      lw0 = Together[-y w /. y -> 0];
      If[! TrueQ[lw0 > 0], Print["FAIL: soft box, -y w at 0 = ", lw0]; Exit[1]];
      With[{w1 = Together[-y w]}, AppendTo[ent, {"G2 " <> ToString[key] <> " soft", 2, key, pre,
         Function[yq, With[{lv = Log[N[w1 /. y -> yq, wp]]}, Normal[Series[Gamma[1 - eps] Gamma[1 + eps], {eps, 0, 5}]] Sum[(eps lv)^k/k!, {k, 0, 5}]]],
         Normal[Series[Gamma[1 - eps] Gamma[1 + eps] Exp[eps Log[lw0]], {eps, 0, 5}]]}]],
      True, Print["FAIL: G2 master ", key, " with w(0) = ", wn/wd]; Exit[1]]], {key, grp["G2"]}]];
(* ======== G3: one massive corner; directly in y ======== *)
(* one-line formulas with inverse letters rho = 1/t (rho = 0: the letter is at infinity and drops out) *)
lineConst[al1_, lm_, n_] := Module[{t, Eh, E1},
   Eh = expEw[Join[lm, {{1, al1}}], n, t]; E1 = expEw[lm, n + 1, t] /. G[w_, t] :> G[w, 1] /. G[{}, 1] -> 1;
   Expand[gReg[E1/(al1 eps) - (Eh /. G[w_, t] :> G[Prepend[w, 1], 1]) + E1 Sum[(al1 eps)^k G[ConstantArray[1, k + 1], 1], {k, 0, n}]]]];
zeroQ[r_] := TrueQ[Together[r] === 0];
triB[sg_, rp_, rm_, n_] := sg (1 - 2 eps) Which[
    ! zeroQ[rp] && ! zeroQ[rm], With[{tp = 1/rp, tm = 1/rm}, lineInt[{{tp tm/(tp - tm), tp}, {-tp tm/(tp - tm), tm}}, 0, -2, {{tp, 1}, {tm, 1}}, n + 1]],
    zeroQ[rm], lineInt[{{-1/rp, 1/rp}}, 0, -2, {{1/rp, 1}}, n + 1],
    True, lineInt[{{-1/rm, 1/rm}}, 0, -2, {{1/rm, 1}}, n + 1]];
boxB[sxy_, c_, ax_, rp_, rm_, n_] := Module[{lm = (({1/#, 1} &) /@ Select[{rp, rm}, ! zeroQ[#] &])},
   sxy (1 - 2 eps) If[zeroQ[ax - c], lineConst[-2, lm, n + 1]/ax, lineInt[{{1/(c - ax), ax/(ax - c)}}, -1, -2, lm, n + 1]]];
(* cut of a G3 master along the line (root symbol rb) or at y = 0 (at0 = True) *)
cut3[key_, n_, at0_] := Module[{xs = Complement[key, {1, 8}], kk = If[at0, kinL /. y -> 0, kinL], rbv, a, sg, xm, ym, ax, ay, sx, sy, c},
   rbv = If[at0, c0/(denB /. y -> 0), rb];
   If[Length[xs] == 1,
    a = Together[cdat[xs[[1]], kk][[1]]]; sg = sgnL[cdat[xs[[1]], kinL][[1]]]; a = sg a;
    triB[sg, 1 - a - rbv, 1 - a + rbv, n],
    {xm, ym} = If[massless[xs[[1]]], xs, Reverse[xs]];
    ax = Together[cdat[xm, kk][[1]]]; ay = Together[cdat[ym, kk][[1]]];
    sx = sgnL[cdat[xm, kinL][[1]]]; sy = sgnL[cdat[ym, kinL][[1]]];
    c = Together[sx sy (ax ay - bbC[xm, ym, kk])]; ax = sx ax; ay = sy ay;
    boxB[sx sy, c, ax, 1 - ay - rbv, 1 - ay + rbv, n]]];
trunc[e_, n_] := Sum[Coefficient[e, eps, k] eps^k, {k, -1, n}];
g3k = Lookup[grp, "G3", {}];
If[g3k =!= {}, Module[{b2s, Qy, q0, q1, q2},
   b2s = Union[Together[cdat[#, kinL][[2]]] & /@ Select[Flatten[Complement[#, {1, 8}] & /@ g3k], ! massless[#] &]];
   If[Length[b2s] != 1, Print["FAIL: more than one root ", InputForm[b2s]]; Exit[1]];
   b2L = b2s[[1]];
   Qy = Together[b2L denB^2];
   If[! PolynomialQ[Qy, y] || Exponent[Qy, y] != 2, Print["FAIL: Q(y) ", Qy]; Exit[1]];
   {q0, q1, q2} = CoefficientList[Qy, y]; c0 = Sqrt[q0];
   If[! (Element[c0, Rationals] && c0 > 0), Print["FAIL: Q(0) not a square ", q0]; Exit[1]];
   cutsY = Association[Table[key -> trunc[Expand[cut3[key, 1, False]], 1], {key, g3k}]];
   cuts0 = Association[Table[key -> trunc[Expand[cut3[key, 2, True]], 2], {key, g3k}]];
   If[! FreeQ[{cutsY, cuts0}, Lreg], Print["FAIL: Lreg left in the cuts"]; Exit[1]];
   cuts0 = Association[Table[key -> gN[cuts0[key], wp], {key, g3k}]];
   Print["G3: Q(y) = ", Qy, ", words along the line ", Length[Union[Cases[Values[cutsY], G[_List, 1], Infinity]]]];
   Do[With[{k1 = key}, AppendTo[ent, {"G3 " <> ToString[key], 1, key, 1, Function[yq, g3at[yq][k1]], cuts0[key]}]], {key, g3k}]]];
g3at[yq_] := g3at[yq] = With[{yn = N[yq, wp]}, AssociationThread[g3k, gN[(cutsY /@ g3k) /. {y -> yn, rb -> Sqrt[N[b2L /. y -> yq, wp]]}, wp]]];
regs = Union[ent[[All, 2]]];
Print["entries: ", InputForm[ent[[All, 1 ;; 2]]]];
(* ======== residues at y = 0: P[a][j] = eps^j coefficient of Res_(y=0) [kerR T y^(a eps)] ======== *)
rres[en_] := Module[{R = Together[y Kl[en[[3]]] en[[4]]]},
   If[R === 0, 0, If[ordAt0[Together[R /. eps -> 3/17], y] > 0, Print["FAIL: pole of order > 1 at y = 0 in ", en[[1]]]; Exit[1]];
    Together[R /. y -> 0]]];
Pres = Association[Table[a -> Module[{e, se},
      e = Sum[If[en[[2]] == a, With[{r = rres[en]}, If[r === 0, 0, Normal[Series[r, {eps, 0, 4}]] en[[6]]]], 0], {en, ent}];
      If[e === 0, Association[Table[j -> 0, {j, -8, 2}]],
       se = Series[((wr kerR) /. y -> 0) Exp[lvC eps Log[x0]] pref0 e, {eps, 0, 2}];
       Association[Table[j -> Expand[N[SeriesCoefficient[se, j], wp]], {j, -8, 2}]]]], {a, regs}]];
stamp["residues at y = 0"];
(* ======== T at a node: <|a -> eps^-3..1 coefficients|> ======== *)
prefN = N[Normal[Series[pref0, {eps, 0, 6}]], wp];
cf[e_] := Table[Coefficient[e, eps, k], {k, ords}];
Tnode[yq_] := Module[{yn = N[yq, wp], lv = Log[N[x0 + yq, wp]]},
   Association[Table[a -> cf[Expand[(wr /. y -> yq) prefN Sum[((lvC lv - a Log[yn]) eps)^n/n!, {n, 0, 6}]
         Sum[If[en[[2]] == a, (Sum[kEc[en[[3]]][[k + 2]] eps^k, {k, -1, nK}] /. y -> yq) (en[[4]] /. y -> yq) en[[5]][yq], 0], {en, ent}]]], {a, regs}]]];
Do[kEc[en[[3]]], {en, ent}];
TY = Tnode[Yv];
stamp["T at the point"];
(* node of the tanh-sinh rule on (0, Y): weight times the regular integrand, summed over the groups *)
gfun[tau_] := Module[{ex = Exp[Pi Sinh[N[tau, wp + 30]]], yq, wgt, T, ly},
   yq = SetPrecision[Yv ex/(1 + ex), Infinity]; wgt = N[Yv Pi Cosh[tau] ex/(1 + ex)^2, wp];
   T = Tnode[yq]; ly = Log[N[yq, wp]];
   Expand[wgt Sum[kr[x0 + yq] T[a] + kA (T[a] - TY[a])/(Yv - yq)
       - Table[Sum[(-a)^k/k! ly^k Pres[a][i - k], {k, 0, i + 4}], {i, ords}]/yq, {a, regs}]]];
ncpu = ToExpression[Environment["SLURM_CPUS_PER_TASK"] /. $Failed -> "1"];
If[ncpu > 1, LaunchKernels[ncpu]; DistributeDefinitions["Global`"]];
pmap[f_, l_] := If[ncpu > 1, ParallelMap[f, l, Method -> "FinestGrained"], f /@ l];
lev = {}; acc = 0 ords;
Do[Module[{h = 1/2^m, taus},
   taus = If[m == 3, Range[-Floor[tmax/h], Floor[tmax/h]] h, Select[Range[-Floor[tmax/h], Floor[tmax/h]], OddQ] h];
   acc = Expand[acc + Total[pmap[gfun, taus]]]; AppendTo[lev, h acc];
   stamp["quadrature level h = ", h, ", new nodes ", Length[taus]]], {m, 3, mmax}];
fpP = Sum[Table[Sum[(-a)^k/k! Pres[a][i - k] Log[N[Yv, wp]]^(k + 1)/(k + 1), {k, 0, i + 4}] - Pres[a][i + 1]/a, {i, ords}], {a, regs}];
w2pt = Expand[Total[Values[TY]]];
mx[e_] := Max[Append[Abs[Flatten[(Last /@ CoefficientRules[Expand[# SUNN^8], {SUNN, Nf, cm1, cm2}]) & /@ e]], 0]];
conv = {mx[lev[[-2]] - lev[[-3]]], mx[lev[[-1]] - lev[[-2]]], mx[lev[[-1]]]};
Print["quadrature: max difference of the last three levels (h = 1/", 2^(mmax - 2), ", 1/", 2^(mmax - 1), ", 1/", 2^mmax, "), |value| over orders and colour monomials: ", InputForm[N[conv, 6]]];
(* ======== delta(s23) part: hard parts of the masters whose coefficient has the pole ======== *)
beta = Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps]; cG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
gramL0 = gramK[kinL /. y -> 0];
d2[i_, j_] := With[{vc = cubeV[[i]] - cubeV[[j]]}, Expand[vc . gramL0 . vc]];
FT[z_] := 1 - Sum[eps^k PolyLog[k, z], {k, 1, 7}];
hardA[key_] := Module[{n = Length[key], ds, nz, pairs, diag, M2, S, T, U},
   ds = Association[Flatten[Table[{key[[a]], key[[b]]} -> d2[key[[a]], key[[b]]], {a, n}, {b, a + 1, n}], 1]];
   nz = Select[ds, # =!= 0 &];
   Which[key === {1, 8}, 0,
    n == 2, beta Exp[-eps Log[-(First[Values[ds]] + del)]],
    n == 3 && Length[nz] == 2, With[{m1 = Values[nz][[1]] + del, m2 = Values[nz][[2]] + del}, -cG/eps^2 (Exp[-eps Log[-m1]] - Exp[-eps Log[-m2]])/((-m1) - (-m2))],
    n == 3 && Length[nz] == 1, -cG/eps^2 Exp[(-1 - eps) Log[-(Values[nz][[1]] + del)]],
    n == 4 && Length[nz] == 3, pairs = Keys[nz];
     diag = Select[Subsets[pairs, {2}], Intersection @@ # === {} &];
     If[Length[diag] != 1, Print["FAIL: no one-mass box pattern for ", key, " ", InputForm[ds]]; Exit[1]];
     {S, T} = (nz[#] + del) & /@ diag[[1]]; M2 = nz[First[Complement[pairs, diag[[1]]]]] + del; U = M2 - S - T;
     2 cG/(eps^2 S T) (Exp[-eps Log[-S]] FT[-U/T] + Exp[-eps Log[-T]] FT[-U/S] - Exp[-eps Log[-M2]] FT[-U M2/(S T)]),
    True, Print["FAIL: no hard-part formula for ", key, ", distances at y = 0 ", InputForm[ds]]; Exit[1]]];
pord = Association[# -> ordAt0[Kl[#] /. eps -> 3/17, y] & /@ Keys[Kl]];
pkeys = Keys[Select[pord, # > 0 &]];
Print["coefficients with a pole at y = 0 (order): ", InputForm[Select[pord, # > 0 &]]];
If[Max[Append[Values[pord], 0]] > 1, Print["FAIL: pole of order > 1 at y = 0"]; Exit[1]];
(* simple poles and y-independent hard parts: Res_{y=0}[g K H] = g(0) H Res K, with Res K = (y K)|_{y=0} exact in eps *)
FanR = Sum[With[{h = hardA[key]}, If[h === 0, 0, Together[(y Kl[key]) /. y -> 0] h]], {key, pkeys}];
dl = ecoef[-9 Exp[EulerGamma eps] ((wr kerR) /. y -> 0) x0^(lvD eps) FanR];
reCol[e_] := Total[(Times @@ ({SUNN, Nf, cm1, cm2}^#1)) ReD[#2] & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]]/SUNN^8;
dl = reCol /@ dl;
stamp["delta part"];
dlN = dl /. ReD[x_] :> Re[N[x, wp]];
(* ======== assembly ======== *)
total = Chop[Expand[kcol (lev[[-1]] + fpP + (kA Log[N[1 - x0, wp]] + kB) w2pt + dlN)], 10^-(dg + 15)]; w2pt = Chop[w2pt, 10^-(dg + 15)];
Quiet[CreateDirectory[wdir <> "ctl"]];
Put[<|"ords" -> ords, "total" -> total, "w2" -> w2pt, "conv" -> conv|>, wdir <> "ctl/" <> StringRiffle[{ln, StringReplace[kern, "<-" -> "_"], ch, prj}, "_"] <> ".m"];
colN[e_] := Association[Rule @@@ (({#1, N[#2, 16]} &) @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}])];
Print["omega_2 at the point eps^", Min[ords], "..", Max[ords], ": ", InputForm[colN /@ w2pt]];
Print["total eps^", Min[ords], "..", Max[ords], " (SUNN^8 times, monomials in SUNN, Nf, cm1, cm2): ", InputForm[colN /@ total]];
stamp["done"];

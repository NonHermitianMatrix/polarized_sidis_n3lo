(* export_line_integrand.wls: writes the integrand of one line as exact rational functions *)
(* x529_dump (2026-12-31): the integrand of one counterterm line as exact rational functions of y, for the closed-form integration in Python (ct_exact/).
   Same head as subtraction_line_more_digits (line kinematics, coefficients K_j on the line, groups) and same delta(s23) part; nothing is integrated.
   output $CTOUT/dump/<line>_<kernel>_<channel>_<projection>.txt, readable by Python:
     K[key] = list over eps^-1..3 of {monomial (powers of SUNN times SUNN^8, Nf, cm1, cm2): (numerator, denominator)}, coefficient lists in y;
     delta = delta(s23) part per order and monomial (90 digits). *)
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
kt = <|"u<-u" -> {2 kCF, Function[x, -1 - x], 2, 3/2}, "g<-u" -> {2 kCF, Function[x, pgqF[x]], 0, 0}, "u<-g" -> {1, Function[x, pqgF[x]], 0, 0}, "g<-g" -> {1, Function[x, 4 kCA (1/x - 2 + x - x^2)], 4 kCA, kb0}|>;
{kcol, kr, kA, kB} = kt[kern];
sgn = Switch[ch, "gq", -1, "gg", ToExpression[Environment["X220_SGG"] /. $Failed -> "1"], _, 1];
kfile = Switch[ch, "gg", "K1fc_gg_" <> ln <> ".m", "qall" | "allq", "K1fc_q.m", _, "K1fc4.m"]; Print["K from ", kfile, ", sign ", sgn];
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
Print["poles checked"];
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

(* ======== output ======== *)
is[q_] := If[Head[q] === Rational, "Q(" <> ToString[Numerator[q]] <> "," <> ToString[Denominator[q]] <> ")", ToString[q]];
ls[l_] := "[" <> StringRiffle[l, ","] <> "]";
rat[e_] := With[{tg = Together[e]}, "(" <> ls[is /@ CoefficientList[Numerator[tg], y]] <> "," <> ls[is /@ CoefficientList[Denominator[tg], y]] <> ")"];
monS[m_] := "(" <> StringRiffle[ToString /@ m, ","] <> ")";
colS[e_, f_] := Module[{tg = Together[e SUNN^8], nu, de}, If[tg === 0, Return["{}"]]; nu = Numerator[tg]; de = Denominator[tg];
   If[! FreeQ[de, SUNN | Nf | cm1 | cm2], Print["FAIL: colour in the denominator ", FactorList[de]]; Exit[1]];
   "{" <> StringRiffle[(monS[#1] <> ":" <> f[#2/de]) & @@@ CoefficientRules[nu, {SUNN, Nf, cm1, cm2}], ","] <> "}"];
num[x_] := "'" <> ToString[NumberForm[N[x, 90], 90, ExponentFunction -> (Null &), NumberPadding -> {"", ""}]] <> "'";
o = OpenWrite[wdir <> "dump/" <> StringRiffle[{ln, StringReplace[kern, "<-" -> "_"], ch, prj}, "_"] <> ".txt", PageWidth -> Infinity];
WriteString[o, "{'line':'", ln, "','kern':'", kern, "','x0':", is[x0], ",'point':", ls[is /@ kin0], ",'proj':'", prj, "','K':{"];
Do[WriteString[o, monS[key], ":", ls[colS[#, rat] & /@ kEc[key]], ","], {key, cutKeys}];
WriteString[o, "},'delta':", ls[colS[#, num] & /@ dlN], "}\n"]; Close[o];
stamp["dump written"];

(* todd_subtraction_terms.wls: T-odd terms: sum. *)
(* todd_subtraction_terms (2026-12-24) = y56_ctT with the i0 of the hard integrals on the time-like invariants only (function sh).  With the same
   shift on all invariants the two box terms FT[-U/S], FT[-U M2/(S T)] (arguments > 1 when T > M2) land on opposite sides of their cut;
   their imaginary parts, which cancel exactly on the same side, then add up: Im of the box (s, t) wrong, a 1/eps pole left in the PP
   projection of gq.  Real parts (all T-even scripts) do not depend on the side.  Former header follows. *)
(* y56_ctT (2026-12-24, notes: T-odd counterterm): counterterm of the T-odd blocks at a point with s23 > 0.
   At O(alphaS^2) a T-odd pair has only the one-loop term omega_2^T = delta(s23) w^T(s, t; eps), so every counterterm line is one product,
   kernel at the fixed x0 times the delta part of y35_ctline at the end point y = 0 of the line (no line integral):
     L = kcol Coeff_eps[ -9 e^(gamma eps) (wr kerR)|_(y=0) x0^(lvD eps) Sum_keys (y K_key)|_(y=0) hardA(key) ],  with  -eta Im  in place of Re,
     K_key = sgn pf Kraw/m2: Kraw = left/right weighted one-loop coefficients on the line (set TMc of y56_map1, helicity_one_loop_at_point: sum over the
     diagrams of sigma_D HM_D), pf/m2 and sgn = the constants of the helicity block of the source channel (gq: (1-eps)/(1-2 eps), -sigH;
     qg: 1/(1-2 eps), +sigH), m2 = -v^2 = -(s t + s23)/(1+s+t-s23) at the point.
   Lines (target: line kernel source weight):
     gq   {4,3}: in gL<-gL gq 1, out u<-u gq 1, out z<-z gq eps;      gg43 {4,3}: out g<-u gq 2 (1 + cm2);
     qg   {3,4}: in u<-u qg 1, in z<-z qg eps, out gL<-gL qg 1;       gg34 {3,4}: in u<-g qg 2 (1 + cm2)
   (the qg source vanishes at eps^0; its lines are kept so that an eps term would not be lost).   CT = -(1/eps) Sum weight L, stored as CT/9.
   eta = env CTETA (default 1): overall sign of w^T, to be fixed by the reference (one-loop Hgq {4,3}).  Printed for that: w^T and the
   unpolarized Born term at the two end points, F1 and F2 at eps^0.
   env CTDIR (Kraw_TMc_in.m, Kraw_TMc_out.m, helicity_signs.m, born_fc.m, splitting_kernels.m), CTOUT (ct9.m), CTPT = s,t,s23, CTDIG (digits, default 38). *)
$HistoryLength = 0; odir = Environment["CTDIR"]; wdir = Environment["CTOUT"]; $MaxExtraPrecision = 4000;
dg = ToExpression[Environment["CTDIG"] /. $Failed -> "38"]; wp = Max[120, dg + 60]; eta = ToExpression[Environment["CTETA"] /. $Failed -> "1"];
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
Get[odir <> "splitting_kernels.m"];
If[! NumericQ[(kCA + kCF + kb0) /. {SUNN -> 3, Nf -> 5}], Print["FAIL: kernel library not loaded"]; Exit[1]];
If[! MemberQ[{1, -1}, eta], Print["FAIL: eta"]; Exit[1]];
{sv, tv, mv} = ToExpression["{" <> Environment["CTPT"] <> "}"];
sigH = Get[odir <> "helicity_signs.m"]; bU = Get[odir <> "born_fc.m"];
cubeV = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 1, 0}, {1, 0, -1}, {0, 1, -1}, {1, 1, -1}};
gramK[{s_, t_, s23_}] := {{0, (1 + s)/2, (1 + s - s23 + t)/2}, {(1 + s)/2, -1, -(1 + t)/2}, {(1 + s - s23 + t)/2, -(1 + t)/2, 0}};
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>; projs = {"G", "PP"};
(* kernels at x < 1: kcol (kr[x] + kA/(1 - x)), leading order in aS/(4 pi) *)
kt = <|"u<-u" -> {2 kCF, Function[x, -1 - x], 2}, "z<-z" -> {2 kCF, Function[x, 4 (1 - x)], 0}, "g<-u" -> {2 kCF, Function[x, 2 - x], 0},
   "u<-g" -> {1, Function[x, 2 x - 1], 0}, "gL<-gL" -> {1, Function[x, -4 kCA], 4 kCA}|>;
ords = Range[-3, 1]; del = I/10^(dg + 40); sh[x_] := If[x > 0, x + del, x];
ecoef[e_] := With[{se = Series[e, {eps, 0, 1}]}, If[Head[se] === SeriesData, If[se[[4]] < -3 se[[6]], Print["FAIL: pole below eps^-3"]; Exit[1]]; Table[SeriesCoefficient[se, n], {n, ords}], Table[If[n == 0, se, 0], {n, ords}]]];
ordAt0[e_, x_] := Module[{tg = Together[e], f}, f[p_] := Module[{q = p, k = 0}, If[q === 0, Return[-Infinity]]; While[(q /. x -> 0) === 0, q = Cancel[q/x]; k++]; k];
   f[Denominator[tg]] - f[Numerator[tg]]];
m2 = -(sv tv + mv)/(1 + sv + tv - mv);
(* the two lines: end point y = 0 (s23' = 0), jacobian d s23'/d y there *)
lineD = <|"in" -> With[{x0 = -tv/(mv - tv)}, <|"x0" -> x0, "kin0" -> {x0 (sv + 1) - 1, tv, 0}, "lvD" -> 0, "jac" -> mv - tv, "wr" -> Function[p, x0^(nxz[p][[1]] - 1)]|>],
   "out" -> With[{x0 = (sv - mv)/sv}, <|"x0" -> x0, "kin0" -> {sv, (tv + 1)/x0 - 1, 0}, "lvD" -> 2, "jac" -> (sv - mv)/x0^2, "wr" -> Function[p, x0^(nxz[p][[2]] - 2)]|>]|>;
Do[With[{x0 = lineD[ln]["x0"]}, If[! (0 < x0 < 1), Print["FAIL: x0 outside (0, 1) on the line ", ln]; Exit[1]]], {ln, {"in", "out"}}];
(* hard parts of the masters at the end point (y35_ctline, delta part): closed in eps, complex through s' + i0 *)
beta = Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps]; cG = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
FT[z_] := 1 - Sum[eps^k PolyLog[k, z], {k, 1, 7}];
hardA[key_, g0_] := Module[{n = Length[key], ds, nz, pairs, diag, M2, S, T, U, d2},
   If[! VectorQ[key, IntegerQ], Print["FAIL: master with raised indices has a pole at the end point: ", InputForm[key]]; Exit[1]];
   d2[i_, j_] := With[{vc = cubeV[[i]] - cubeV[[j]]}, Expand[vc . g0 . vc]];
   ds = Association[Flatten[Table[{key[[a]], key[[b]]} -> d2[key[[a]], key[[b]]], {a, n}, {b, a + 1, n}], 1]];
   nz = Select[ds, # =!= 0 &];
   Which[key === {1, 8}, 0,
    n == 2, beta Exp[-eps Log[-sh[First[Values[ds]]]]],
    n == 3 && Length[nz] == 2, With[{m1 = sh[Values[nz][[1]]], m2x = sh[Values[nz][[2]]]}, -cG/eps^2 (Exp[-eps Log[-m1]] - Exp[-eps Log[-m2x]])/((-m1) - (-m2x))],
    n == 3 && Length[nz] == 1, -cG/eps^2 Exp[(-1 - eps) Log[-sh[Values[nz][[1]]]]],
    n == 4 && Length[nz] == 3, pairs = Keys[nz];
     diag = Select[Subsets[pairs, {2}], Intersection @@ # === {} &];
     If[Length[diag] != 1, Print["FAIL: no one-mass box pattern for ", key, " ", InputForm[ds]]; Exit[1]];
     {S, T} = sh[nz[#]] & /@ diag[[1]]; M2 = sh[nz[First[Complement[pairs, diag[[1]]]]]]; U = M2 - S - T;
     2 cG/(eps^2 S T) (Exp[-eps Log[-S]] FT[-U/T] + Exp[-eps Log[-T]] FT[-U/S] - Exp[-eps Log[-M2]] FT[-U M2/(S T)]),
    True, Print["FAIL: no hard-part formula for ", key, ", distances at y = 0 ", InputForm[ds]]; Exit[1]]];
(* Sum_keys (y K_key)|_(y=0) hardA(key) for a line, a source channel and a projection *)
Kraw = Association[# -> Get[odir <> "Kraw_TMc_" <> # <> ".m"]["K"] & /@ {"in", "out"}];
fan[ln_, src_, p_] := fan[ln, src, p] = Module[{Kl, pord, pkeys, g0 = gramK[lineD[ln]["kin0"]], sgn, pf},
   sgn = If[src === "gq", -1, 1] sigH[src]; pf = If[src === "gq", (1 - eps)/(1 - 2 eps), 1/(1 - 2 eps)];
   If[! MemberQ[{1, -1}, sgn], Print["FAIL: sign of ", src]; Exit[1]];
   Kl = Lookup[Lookup[Kraw[ln], src <> "_HM", <||>], p, <||>];
   pord = Association[# -> ordAt0[Kl[#] /. eps -> 3/17, y] & /@ Keys[Kl]]; pkeys = Keys[Select[pord, # > 0 &]];
   Print["  ", ln, " ", src, " ", p, ": masters ", Length[Kl], ", with a pole at y = 0: ", InputForm[pkeys]];
   If[Max[Append[Values[pord], 0]] > 1, Print["FAIL: pole of order > 1 at y = 0"]; Exit[1]];
   sgn pf/m2 Sum[With[{h = hardA[key, g0]}, If[h === 0, 0, (Together[y Kl[key]] /. y -> 0) h]], {key, pkeys}]];
(* colour monomials with -eta Im of the coefficient *)
imCol[e_] := Total[(Times @@ ({SUNN, Nf, cm1, cm2}^#1)) (-eta) Im[N[#2, wp]] & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]]/SUNN^8;
reCol[e_] := Total[(Times @@ ({SUNN, Nf, cm1, cm2}^#1)) Re[N[#2, wp]] & @@@ CoefficientRules[Expand[e SUNN^8], {SUNN, Nf, cm1, cm2}]]/SUNN^8;
ser[l_] := Sum[l[[i]] eps^(ords[[i]]), {i, Length[l]}];
lineL[{ln_, kern_, src_, w_}, p_] := Module[{kcol, kr, kA, x0 = lineD[ln]["x0"], f = fan[ln, src, p]},
   {kcol, kr, kA} = kt[kern];
   If[f === 0, 0, w kcol ser[imCol /@ ecoef[-9 Exp[EulerGamma eps] lineD[ln]["wr"][p] (kr[x0] + kA/(1 - x0)) Exp[lineD[ln]["lvD"] eps Log[x0]] f]]]];
spec = <|"gq" -> {{"in", "gL<-gL", "gq", 1}, {"out", "u<-u", "gq", 1}, {"out", "z<-z", "gq", eps}},
   "gg43" -> {{"out", "g<-u", "gq", 2 (1 + cm2)}},
   "qg" -> {{"in", "u<-u", "qg", 1}, {"in", "z<-z", "qg", eps}, {"out", "gL<-gL", "qg", 1}},
   "gg34" -> {{"in", "u<-g", "qg", 2 (1 + cm2)}}|>;
(* the one-loop T-odd function itself at the two end points, and the unpolarized Born term there (for the sign against the reference) *)
sB = <|"qq" -> 1, "qg" -> 1, "gq" -> -1|>;
fmapAt[R_, s0_] := With[{xh = 1/(1 + s0)}, <|"F1" -> Expand[-1/2 R["G"] + 2 xh^2 R["PP"]], "F2" -> Expand[12 xh^3 R["PP"] - xh R["G"]]|>];
colN[e_] := Association[Rule @@@ (({MapAt[# - 8 &, #1, 1], N[#2, 20]} &) @@@ CoefficientRules[Expand[Chop[e, 10^-(dg + 10)] SUNN^8], {SUNN, Nf, cm1, cm2}])];
wT = <||>;
Do[Module[{k0 = lineD[ln]["kin0"], cT, born, fT, fB},
   cT = Association[Table[p -> With[{f = fan[ln, src, p]}, If[f === 0, ConstantArray[0, Length[ords]], imCol /@ ecoef[-9 Exp[EulerGamma eps] lineD[ln]["jac"] f]]], {p, projs}]];
   born = Association[Table[p -> reCol[Normal[Series[9 I sB[src] bU[src][p] /. {s -> k0[[1]], t -> k0[[2]]}, {eps, 0, 0}]] /. eps -> 0], {p, projs}]];
   fT = Table[fmapAt[Association[Table[p -> cT[p][[i]], {p, projs}]], k0[[1]]], {i, Length[ords]}]; fB = fmapAt[born, k0[[1]]];
   wT[{src, ln}] = <|"point" -> k0[[1 ;; 2]], "wT" -> cT, "F" -> fT, "bornUU" -> fB|>;
   Print["one-loop T-odd function, source ", src, ", end point of the line ", ln, ": (s, t) = ", InputForm[k0[[1 ;; 2]]]];
   Print["   orders eps^-3..-1 (must vanish), largest |coefficient|: ", N[Max[Abs[Flatten[Table[Values[colN[cT[p][[i]]]], {p, projs}, {i, 1, 3}]]], 0], 3]];
   Print["   eps^0: F1 = ", InputForm[colN[fT[[4]]["F1"]]], "   F2 = ", InputForm[colN[fT[[4]]["F2"]]]];
   Print["   eps^1: F1 = ", InputForm[colN[fT[[5]]["F1"]]], "   F2 = ", InputForm[colN[fT[[5]]["F2"]]]];
   Print["   Born UU (eps^0): F1 = ", InputForm[colN[fB["F1"]]], "   F2 = ", InputForm[colN[fB["F2"]]]]], {src, {"gq", "qg"}}, {ln, {"in", "out"}}];
stamp["one-loop functions"];
ctv = <||>;
Do[Module[{L, ct},
   L = Total[lineL[#, p] & /@ spec[ch]];
   ct = Expand[-L/eps];
   ctv[{ch, p}] = Table[{k, Expand[Chop[Coefficient[ct, eps, k]/9, 10^-(dg + 12)]]}, {k, -4, 0}];
   Print[ch, " ", p, ": CT/9 eps^-4..0 per monomial: ", InputForm[(colN[#[[2]]] &) /@ ctv[{ch, p}]]]], {ch, Keys[spec]}, {p, projs}];
Put[<|"CT9" -> ctv, "eta" -> eta, "wT" -> wT, "point" -> {sv, tv, mv}|>, wdir <> "ct9.m"];
stamp["done"];

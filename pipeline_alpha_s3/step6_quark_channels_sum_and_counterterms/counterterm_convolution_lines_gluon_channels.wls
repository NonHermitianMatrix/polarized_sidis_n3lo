(* x220k_ctline (2026-12-19, notes 245(i)) = x220c with the gg K already on the line curve (K1fc_gg_in.m / K1fc_gg_out.m of x212k, functions
   of y, eps; the substitution s, t, s23 -> line then acts trivially) and at the point (K1fc_gg_pt.m).  Other channels as x220c. *)
(* x220c_ctline (2026-12-19, notes 245(h); built on x220i, the version that produced ctl/): for the gluon-channel counterterms: kernel g<-g added
   (P_gg = 4 CA [r + 1/(1-x)_+] + b0 delta, colour inside A and B), channels gg (K1fc_gg.m) and qall, allq (K1fc_q.m) with omega_2 and cuts
   from w2Gg.m (x217g); sign of the gg objects from env X220_SGG (default 1, from the kappa of x217g); gq times -1 as before.
   x220i_ctline = x220h writing the exact result before the numerical printout, $MaxExtraPrecision raised (x223b).
   x220h_ctline = x220g with the delta(s23) part by the residue rule before the eps expansion.
   x220g_ctline = x220e with the fibration forming a sub-word only if its dlog coefficient is nonzero.
   x220e_ctline = x220b + Hermite reduction of repeated irreducible denominators (bubble coefficient) + constant-orientation fix.
   x220b_ctline = x220_ctline with the simple eps pole of the bubble coefficient allowed (x217c).
   x220_ctline (2026-12-14, notes item 242(o)): one line convolution of omega_2 for the full-colour counterterm, in closed form.
   usage: x220_ctline.wls line kernel channel projection     line in|out, kernel u<-u|g<-u|u<-g, channel of omega_2, projection G|PP
   L = Int_{x0}^1 dv [r(v) + A/(1-v)_+ + B delta(1-v)] F(v),  F(v) = w(v) omega_2(line(v))   (colour factor of the kernel outside),
   omega_2 = 9 e^(gamma eps) s23^-eps Gamma(1-eps)/Gamma(2-2eps) Sum_j K_j C_j + delta(s23) part   (x217a2 normalization, item 242(m)),
   gq: K and omega_1 times -1 (item 242(m)).  Line kinematics and weights as m57 (item 150): in  p -> v p, out  k -> k/v; y = v - x0.
   Groups of cut masters (item 242(l)):
     G1  bubble {0,P}: C = 1;
     G2  two massless corners: C = -sX sY (1-2eps)/(eps c) 2F1(1,-eps;1-eps;w), w = 1 - 2 aX aY/c; w(0) = 0: 1 - Sum eps^k Li_k(w);
         w(0) = infinity (soft box): connection formula, region y^(-2 eps) with 1/w-words; Li_n(u(y)) as words in y;
     G3  one massive corner (triangle {0,q,P}, four boxes): one-line formulas of x217 with t_pm = 1/(1 - a -+ b), b = sqrt(Q(y))/den,
         Euler substitution sqrt(Q) = c0 + y zeta (Q(0) = c0^2 since b = |q.P| at s23 = 0), xi = zeta_e - zeta;
         G(letters(zeta); 1) -> words in xi by the total differential (fibration), boundary values at y = 0 with rational letters.
   Integration: termwise Hadamard finite part at y = 0 (xi = 0) plus -Res/eps (-Res/(2 eps) for y^(-2 eps)), shuffle regularization
   at the upper end; the plus prescription subtracts A F(1)/(1-v) in the variable of each group (zero in y, explicit in xi).
   delta part: -Re Res_{y=0} [w e(v) ker(v) 9 e^(gamma eps) Sum_j K_j A_j], A_j the masters analytic at s23 = 0 (plain normalization).
   output nnlo/ctl/<line>_<kernel>_<channel>_<projection>.m: <|"cut" -> eps^-3..1, "delta" -> eps^-3..1, "F1" -> .., "num" -> ..|> *)
$HistoryLength = 0; odir = "/u/scratch/r/rushil/detector_test/nnlo/"; $MaxExtraPrecision = 4000;
t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
{ln, kern, ch, prj} = Take[$CommandLine, -4];
Get[odir <> "splitting_kernels.m"]; Get[odir <> "multiple_polylog_library.m"];
{sv, tv, mv} = {3, -1/2, 1/3}; kin0 = {sv, tv, mv};
nxz = <|"G" -> {0, 0}, "PP" -> {-2, 0}|>;
kt = <|"u<-u" -> {2 kCF, Function[x, -1 - x], 2, 3/2}, "g<-u" -> {2 kCF, Function[x, pgqF[x]], 0, 0}, "u<-g" -> {1, Function[x, pqgF[x]], 0, 0}, "g<-g" -> {1, Function[x, 4 kCA (1/x - 2 + x - x^2)], 4 kCA, kb0}|>;
{kcol, kr, kA, kB} = kt[kern];
sgn = Switch[ch, "gq", -1, "gg", ToExpression[Environment["X220_SGG"] /. $Failed -> "1"], _, 1];
kfile = Switch[ch, "gg", "K1fc_gg_" <> ln <> ".m", "qall" | "allq", "K1fc_q.m", _, "K1fc4.m"];
wfile = If[MemberQ[{"gg", "qall", "allq"}, ch], "w2Gg.m", "w2G.m"]; Print["K from ", kfile, ", omega_2 and cuts from ", wfile, ", sign ", sgn];
Kall = Get[odir <> kfile]["K"][ch][prj];
Kpt0 = If[ch === "gg", Get[odir <> "K1fc_gg_pt.m"]["K"][ch][prj], Association[KeyValueMap[#1 -> (#2 /. {s -> sv, t -> tv, s23 -> mv}) &, Kall]]];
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
(* ======== integrator: FP Int_0^Yv R(x) log^k(x) G(w; x) dx in the variable y (words GY[w] = G(w; Yv)) ======== *)
GY[{}] = 1;
sh[a_List, {}] := {a}; sh[{}, b_List] := {b};
sh[a_List, b_List] := sh[a, b] = Join[Prepend[#, First[a]] & /@ sh[Rest[a], b], Prepend[#, First[b]] & /@ sh[a, Rest[b]]];
fmul[f_, g_] := Merge[Flatten[KeyValueMap[Function[{kf, cf}, KeyValueMap[Function[{kg, cg}, Thread[({kf[[1]] + kg[[1]], #} & /@ sh[kf[[2]], kg[[2]]]) -> cf cg]], g]], f]], Total];
fpow[f_, 0] := <|{0, {}} -> 1|>; fpow[f_, n_] := fmul[f, fpow[f, n - 1]];
valY[k_, w_] := k! Total[GY /@ sh[ConstantArray[0, k], w]];
gTay[w_, N_] := gTay[w, N] = Module[{inner, a = First[w], d},
   inner = If[Length[w] == 1, Join[{1}, ConstantArray[0, N]], Join[{0}, gTay[Rest[w], N]]];
   If[a === 0, Table[If[j == 0, 0, inner[[j + 1]]/j], {j, 1, N}],
    d = Table[-Sum[inner[[i + 1]] a^(-(m - i) - 1), {i, 0, m}], {m, 0, N - 1}];
    Table[d[[j]]/j, {j, 1, N}]]];
cn[e_] := If[NumericQ[e] && Element[e, Algebraics] =!= False, RootReduce[e], Together[e]];
(* partial fractions over Q; repeated irreducible factors of degree > 1 by Hermite steps; simple poles at their roots *)
pfX[R_, x_] := Module[{terms = If[Head[#] === Plus, List @@ #, {#}] &[Apart[Together[R], x]], out = {}},
   Do[Module[{nu = Numerator[Together[T]], de = Denominator[Together[T]], fl, f, m, cst},
      fl = Select[FactorList[de], ! FreeQ[#[[1]], x] &];
      Which[fl === {}, AppendTo[out, {"poly", Expand[T]}],
       Length[fl] > 1, Print["FAIL: Apart left a product ", T]; Exit[1],
       True, {f, m} = fl[[1]]; cst = Together[de/f^m];
        If[Exponent[f, x] == 1, AppendTo[out, {"pole", cn[-Coefficient[f, x, 0]/Coefficient[f, x, 1]], m, Together[nu/cst/Coefficient[f, x, 1]^m]}],
         If[m > 1,
          (* Hermite step over Q: A f + B f' = nu/cst, T = d/dx[-B/((m-1) f^(m-1))] + (A + B'/(m-1))/f^(m-1) *)
          Module[{eg = PolynomialExtendedGCD[f, D[f, x], x], A, B},
           A = Expand[eg[[2, 1]] nu/cst/eg[[1]]]; B = Expand[eg[[2, 2]] nu/cst/eg[[1]]];
           AppendTo[out, {"herm", Together[-B/((m - 1) f^(m - 1))], Together[(A + D[B, x]/(m - 1))/f^(m - 1)]}]],
         If[Exponent[nu, x] >= Exponent[f, x], Print["FAIL: improper irrational term ", T]; Exit[1]];
         Do[With[{a = RootReduce[Root[Function[Evaluate[x], Evaluate[f]], j]]}, AppendTo[out, {"pole", a, 1, (nu/cst /. x -> a)/(D[f, x] /. x -> a)}]], {j, Exponent[f, x]}]]]]], {T, terms}];
   out];
(* the integrator proper; Y is passed explicitly (two variables per job) *)
dispatch[R_, k_, w_, Yx_] := Total[Function[pc, Which[pc[[1]] === "herm", byParts[pc[[2]] - (pc[[2]] /. xx -> 0), 0, k, w, Yx] + dispatch[pc[[3]], k, w, Yx],
      pc[[1]] === "poly",
      Total[Function[{j, cj}, cj ipow[j, k, w, Yx]] @@@ Select[MapIndexed[{#2[[1]] - 1, #1} &, CoefficientList[pc[[2]], xx]], #[[2]] =!= 0 &]],
      True, pc[[4]] If[pc[[2]] === 0, If[pc[[3]] == 1, i1[0, k, w], ineg[pc[[3]], k, w, Yx]], If[pc[[3]] == 1, i1[pc[[2]], k, w], ishift[pc[[2]], pc[[3]], k, w, Yx]]]]] /@ pfX[R, xx]];
i1[a_, k_, w_] := k! Total[GY[Prepend[#, a]] & /@ sh[ConstantArray[0, k], w]];
dF[k_, w_] := Join[If[k > 0, {{k/xx, k - 1, w}}, {}], If[w =!= {}, {{1/(xx - First[w]), k, Rest[w]}}, {}]];
byParts[A_, A0bnd_, k_, w_, Yx_] := (A /. xx -> Yx) valY[k, w] - A0bnd - Total[dispatch[A #[[1]], #[[2]], #[[3]], Yx] & /@ dF[k, w]];
ipow[j_, k_, w_, Yx_] := ipow[j, k, w, Yx] = byParts[xx^(j + 1)/(j + 1), 0, k, w, Yx];
ishift[a_, n_, k_, w_, Yx_] := ishift[a, n, k, w, Yx] = byParts[((xx - a)^(1 - n) - (-a)^(1 - n))/(1 - n), 0, k, w, Yx];
ineg[n_, k_, w_, Yx_] := ineg[n, k, w, Yx] = byParts[xx^(1 - n)/(1 - n), If[k == 0 && w =!= {}, gTay[w, n - 1][[n - 1]]/(1 - n), 0], k, w, Yx];
integrate[f_, Yx_] := Total[KeyValueMap[dispatch[#2, #1[[1]], #1[[2]], Yx] &, f]];
regF[u_, Yx_] := regF[u, Yx] = If[u === {} || First[u] =!= Yx, GY[u],
   Module[{m = LengthWhile[u, # === Yx &], rest, sm},
    If[m == Length[u], 0, rest = Drop[u, m]; sm = Select[sh[{Yx}, Join[ConstantArray[Yx, m - 1], rest]], # =!= u &]; -(1/m) Total[regF[#, Yx] & /@ sm]]]];
toGG[e_, Yx_] := (e /. GY[u_] :> regF[u, Yx]) /. GY[u_] :> GG[u, Yx];
(* words of log f(x) (f rational, f(0) finite and nonzero; the constant log f(0) is kept) and of Li_n(u(x)) with u(0) = 0 *)
dlogR[f_, x_] := Module[{tg = Together[f]}, Join @@ (Function[{pl, sg}, Flatten[Function[fm, If[FreeQ[fm[[1]], x], {},
           If[Exponent[fm[[1]], x] == 1, {{cn[-Coefficient[fm[[1]], x, 0]/Coefficient[fm[[1]], x, 1]], sg fm[[2]]}},
            Table[{RootReduce[Root[Function[Evaluate[x], Evaluate[fm[[1]]]], j]], sg fm[[2]]}, {j, Exponent[fm[[1]], x]}]]]] /@ FactorList[pl], 1]] @@@ {{Numerator[tg], 1}, {Denominator[tg], -1}})];
lnW[f_, x_] := Module[{f0 = Together[f /. x -> 0]},
   If[f0 === 0 || ! FreeQ[f0, ComplexInfinity], Print["FAIL: log of a function singular at 0 ", f]; Exit[1]];
   Merge[Join[{<|{0, {}} -> Log[f0]|>}, (<|{0, {#[[1]]}} -> #[[2]]|> &) /@ dlogR[f, x]], Total]];
liW[n_, u_, x_] := liW[n, u, x] = If[n == 1, (-# &) /@ KeyDrop[lnW[1 - u, x], {{0, {}}}],
    Merge[Flatten[Function[r, KeyValueMap[{0, Prepend[#1[[2]], r[[1]]]} -> r[[2]] #2 &, liW[n - 1, u, x]]] /@ dlogR[u, x]], Total]];
(* function <|{k, w} -> c|> times rational R *)
fscale[f_, R_] := (Together[R #] &) /@ f;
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
(* integration with the symbolic constants (colour, boundary values, logs) split off, so Apart sees numbers only *)
dispatchS[cf_, k_, w_, Yx_] := Module[{tg = Together[cf], nu, de, dc, dx, vars},
   nu = Numerator[tg]; de = Denominator[tg];
   dc = Times @@ (Power @@@ Select[FactorList[de], FreeQ[#[[1]], xx] &]); dx = Together[de/dc];
   vars = DeleteCases[Variables[nu], xx];
   If[vars === {}, dispatch[nu/dx, k, w, Yx]/dc,
    Total[(Times @@ (vars^#1)) dispatch[#2/dx, k, w, Yx] & @@@ CoefficientRules[nu, vars]]/dc]];
integrateS[f_, Yx_] := Total[KeyValueMap[dispatchS[#2, #1[[1]], #1[[2]], Yx] &, f]];
(* expression in eps-free symbols syms (log symbol of the variable first) -> function <|{k, w} -> c|> *)
toFun[e_, syms_, words_] := Merge[KeyValueMap[Function[{mono, cf},
      fscale[Fold[fmul, <|{mono[[1]], {}} -> 1|>, MapThread[fpow, {words, Rest[mono]}]], cf]], Association[CoefficientRules[Expand[e], syms]]], Total];
(* pole order of a rational function of x at 0 *)
ordAt0[e_, x_] := Module[{tg = Together[e], f}, f[p_] := Module[{q = p, k = 0}, If[q === 0, Return[-Infinity]]; While[(q /. x -> 0) === 0, q = Cancel[q/x]; k++]; k];
   f[Denominator[tg]] - f[Numerator[tg]]];
(* ======== G1, G2: in y ======== *)
xx = y;
yGroups = {};
If[KeyExistsQ[grp, "G1"], AppendTo[yGroups, {"G1 " <> ToString[grp["G1"][[1]]], 1, kE[grp["G1"][[1]]], <||>, <||>}]];
If[KeyExistsQ[grp, "G2"], Do[Module[{xs = Complement[key, {1, 8}], ax, ay, sx, sy, c, w, wn, wd, pre, iw},
     ax = Together[cdat[xs[[1]], kinL][[1]]]; ay = Together[cdat[xs[[2]], kinL][[1]]]; sx = sgnL[ax]; sy = sgnL[ay];
     c = Together[sx sy (ax ay - bbC[xs[[1]], xs[[2]], kinL])]; ax = sx ax; ay = sy ay; w = Together[1 - 2 ax ay/c];
     pre = -sx sy (1 - 2 eps)/(eps c);
     {wn, wd} = {Numerator[w], Denominator[w]} /. y -> 0;
     Which[wn === 0 && wd =!= 0,
      AppendTo[yGroups, {"G2 " <> ToString[key], 1, kE[key] pre (1 - Sum[eps^k LIs[key, k], {k, 1, 4}]),
        Association[Table[LIs[key, k] -> liW[k, w, y], {k, 4}]], Association[Table[LIs[key, k] -> PolyLog[k, w], {k, 4}]]}],
      wd === 0 && wn =!= 0,
      iw = Together[1/w];
      AppendTo[yGroups, {"G2 " <> ToString[key] <> " hard", 1, kE[key] pre (-eps Sum[(-eps)^k LIs[key, k + 1], {k, 0, 3}]),
        Association[Table[LIs[key, k] -> liW[k, iw, y], {k, 4}]], Association[Table[LIs[key, k] -> PolyLog[k, iw], {k, 4}]]}];
      If[! TrueQ[Together[-y w /. y -> 0] > 0], Print["FAIL: soft box, -y w at 0 = ", Together[-y w /. y -> 0]]; Exit[1]];
      AppendTo[yGroups, {"G2 " <> ToString[key] <> " soft", 2, kE[key] pre Gamma[1 - eps] Gamma[1 + eps] Exp[eps LWs[key]],
        <|LWs[key] -> lnW[-y w, y]|>, <|LWs[key] -> Log[-y w]|>}],
      True, Print["FAIL: G2 master ", key, " with w(0) = ", wn/wd]; Exit[1]]], {key, grp["G2"]}]];
yInt[{name_, reg_, ex_, sW_, sC_}] := Module[{Phi, symL, ser, main, pe, hres},
   Phi = wr Exp[lvC eps LVs] kerR pref0 ex;
   symL = Join[{LVs}, Keys[sW]];
   ser = ecoef[Exp[-reg eps LYs] Phi];
   main = Table[If[ser[[i]] === 0, 0, integrateS[toFun[ser[[i]], Join[{LYs}, symL], Join[{lnW[vv, y]}, Values[sW]]], Yv]], {i, Length[ser]}];
   pe = ecoef[Phi, Range[Min[ords] + 1, Max[ords] + 1]];
   hres = Table[If[pe[[i]] === 0, 0, Total[SeriesCoefficient[#2 (Times @@ (symL^#1)) /. Join[{LVs -> Log[vv]}, Normal[sC]], {y, 0, -1}] & @@@
        CoefficientRules[Expand[pe[[i]]], symL]]], {i, Length[pe]}];
   stamp["  ", name, " integrated"];
   {name, toGG[main, Yv] - hres/reg}];
yres = yInt /@ yGroups;
(* numerical values of words (only for checks and the final print) *)
gScal[u_, Yx_] := gScal[u, Yx] = Which[u === {}, 1, AllTrue[u, # === 0 &], Log[Yx]^Length[u]/Length[u]!,
    Last[u] =!= 0, G[u/Yx, 1],
    True, Module[{kz = LengthWhile[Reverse[u], # === 0 &], w, m}, w = Drop[u, -kz]; m = Length[w];
     Expand[(Log[Yx] gScal[Join[w, ConstantArray[0, kz - 1]], Yx] - Sum[gScal[Join[w[[1 ;; j]], {0}, w[[j + 1 ;; m]], ConstantArray[0, kz - 1]], Yx], {j, 0, m - 1}])/kz]]];
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 80]], 30];
(* ======== G3: one massive corner; Euler substitution, fibration ======== *)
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
g3res = {};
If[KeyExistsQ[grp, "G3"], Module[{b2s, Qy, q0, q1, q2, yZ, rbZ, zY, zOf, Jac, cutsZ, gzR, fibW, Psi, symG, ser, main, hres, F1, Sxi, lnR, lnV3, chk},
   b2s = Union[Together[cdat[#, kinL][[2]]] & /@ Select[Flatten[Complement[#, {1, 8}] & /@ grp["G3"]], ! massless[#] &]];
   If[Length[b2s] != 1, Print["FAIL: more than one root ", InputForm[b2s]]; Exit[1]];
   Qy = Together[b2s[[1]] denB^2];
   If[! PolynomialQ[Qy, y] || Exponent[Qy, y] != 2, Print["FAIL: Q(y) ", Qy]; Exit[1]];
   {q0, q1, q2} = CoefficientList[Qy, y]; c0 = Sqrt[q0];
   If[! (Element[c0, Rationals] && c0 > 0), Print["FAIL: Q(0) not a square ", q0]; Exit[1]];
   yZ = Together[(2 c0 zz - q1)/(q2 - zz^2)]; ze = q1/(2 c0); rbZ = Together[(c0 + yZ zz)/(denB /. y -> yZ)];
   zY = RootReduce[(Sqrt[Qy /. y -> Yv] - c0)/Yv]; oz = Sign[N[zY - ze]]; xiY = RootReduce[oz (zY - ze)];
   If[Together[rbZ^2 - (b2s[[1]] /. y -> yZ)] =!= 0 || ! TrueQ[(rbZ /. zz -> (ze + zY)/2) > 0], Print["FAIL: Euler substitution"]; Exit[1]];
   If[Select[zz /. Solve[Numerator[Together[D[yZ, zz]]] Denominator[yZ] == 0, zz, Reals], Min[ze, zY] <= # <= Max[ze, zY] &] =!= {},
    Print["FAIL: y(zeta) not monotone on the line"]; Exit[1]];
   Print["G3: Q(y) = ", Qy, ", zeta_e = ", ze, ", zeta_Y = ", zY, " (", N[zY], "), orientation ", oz, ", xi_Y = ", N[xiY]];
   zOf = ze + oz xi;
   Jac = Together[oz D[yZ, zz] /. zz -> zOf];
   (* cuts along the line in G(letters(zeta); 1) *)
   cutsZ = Association[Table[key -> Module[{e = trunc[Expand[cut3[key, 1, False]], 1], gs},
        gs = Union[Cases[e, G[_List, 1], Infinity]];
        e = e /. Thread[gs -> (GZ[(Factor[Together[# /. {y -> yZ, rb -> rbZ}]] &) /@ #[[1]]] & /@ gs)];
        e = Collect[e /. {y -> yZ, rb -> rbZ}, Join[{Lreg}, Union[Cases[e, _GZ, Infinity]]], Together];
        If[! FreeQ[e, Lreg], Print["FAIL: Lreg left in the cut ", key]; Exit[1]];
        e], {key, grp["G3"]}]];
   stamp["G3 cuts in zeta: words ", Length[Union[Cases[Values[cutsZ], _GZ, Infinity]]]];
   (* fibration *)
   lAt[l_] := With[{tg = Together[l]}, Which[(Denominator[tg] /. zz -> ze) =!= 0, tg /. zz -> ze, (Numerator[tg] /. zz -> ze) =!= 0, Infinity, True, Limit[tg, zz -> ze]]];
   gBnd[ws_] := With[{lv = lAt /@ ws}, Which[MemberQ[lv, Infinity | -Infinity | ComplexInfinity | DirectedInfinity[_]], 0,
      First[lv] === 1 || Last[lv] === 0, Print["FAIL: divergent boundary word ", InputForm[ws], " -> ", lv]; Exit[1],
      True, G[lv, 1]]];
   fib[ws_] := fib[ws] = Module[{n = Length[ws], ext, out},
      If[n == 0, Return[<|{} -> 1|>]];
      ext = Join[{1}, ws, {0}];
      out = {<|{} -> gBnd[ws]|>};
      Do[Module[{sub, terms = {}},
         If[! zeroQ[ext[[i]] - ext[[i + 1]]], terms = Join[terms, dlogR[ext[[i]] - ext[[i + 1]], zz]]];
         If[! zeroQ[ext[[i + 2]] - ext[[i + 1]]], terms = Join[terms, ({#[[1]], -#[[2]]} &) /@ dlogR[ext[[i + 2]] - ext[[i + 1]], zz]]];
         (* the two dlogs cancel when a_(i-1) = a_(i+1) (e.g. G(a, 1; 1)): the divergent sub-word then has coefficient 0 and is not formed *)
         terms = List @@@ Normal[DeleteCases[Merge[Rule @@@ terms, Total], 0]];
         If[terms =!= {}, sub = fib[Delete[ws, i]]; AppendTo[out, Merge[Flatten[Function[r, KeyValueMap[Prepend[#1, cn[oz (r[[1]] - ze)]] -> r[[2]] #2 &, sub]] /@ terms], Total]]]], {i, n}];
      DeleteCases[Merge[out, Total], 0]];
   fibW[ws_] := KeyMap[{0, #} &, fib[ws]];
   symG = Union[Cases[Values[cutsZ], _GZ, Infinity]];
   Do[fib[g[[1]]], {g, symG}];
   stamp["G3 fibration: letters ", Length[Union[Flatten[Keys /@ (fib[#[[1]]] & /@ symG)]]]];
   (* integrand in xi: Jac w e(v) ker pref0 (y/xi)^-eps Sum K_j C_j *)
   lnR = lnW[Together[(yZ /. zz -> zOf)/xi], xi]; lnV3 = lnW[Together[x0 + (yZ /. zz -> zOf)], xi];
   gzR = Thread[symG -> Array[gzS, Length[symG]]];
   Psi = (Jac wr kerR /. y -> (yZ /. zz -> zOf)) pref0 Exp[-eps LRs + lvC eps LVs] Sum[(kE[key] /. y -> (yZ /. zz -> zOf)) ((cutsZ[key] /. gzR) /. zz -> zOf), {key, grp["G3"]}];
   ser = ecoef[Exp[-eps LYs] Psi];
   xx = xi;
   main = Table[If[ser[[i]] === 0, 0, integrateS[toFun[ser[[i]], Join[{LYs, LRs, LVs}, Array[gzS, Length[symG]]], Join[{lnR, lnV3}, fibW /@ (First /@ symG)]], xiY]], {i, Length[ser]}];
   main = toGG[main, xiY];
   stamp["G3 main integral"];
   (* -Res_{xi=0} Psi/eps with the cuts at y = 0 (cut3 at0; the letters at infinity drop out); K has a simple pole *)
   hres = ecoef[Sum[With[{ex = Jac wr kerR /. y -> (yZ /. zz -> zOf), kx = kE[key] /. y -> (yZ /. zz -> zOf)},
        If[ordAt0[Together[ex kx /. eps -> 3/17], xi] > 1, Print["FAIL: pole of order > 1 at y = 0 in G3 ", key]; Exit[1]];
        Normal[Series[SeriesCoefficient[ex kx, {xi, 0, -1}], {eps, 0, 4}]] (Jac /. xi -> 0)^(-eps) x0^(lvC eps) pref0 trunc[Expand[cut3[key, 2, True]], 2]],
       {key, grp["G3"]}], Range[Min[ords] + 1, Max[ords] + 1]];
   (* plus prescription in xi: - A F_G3(1) reg Int Jac/(Y - y) *)
   F1 = If[kA === 0, 0 ords, Module[{w2g = Get[odir <> wfile]["cuts"]},
       ecoef[9 Exp[EulerGamma eps] Gamma[1 - eps]/Gamma[2 - 2 eps] Exp[-eps Log[mv]] Sum[sgn Lookup[Kpt0, Key[key], 0] w2g[key], {key, grp["G3"]}]]]];
   Sxi = If[kA === 0, 0, toGG[dispatchS[Together[Jac/(Yv - (yZ /. zz -> zOf))], 0, {}, xiY], xiY]];
   (* check: the fibrated cuts at xi_Y against x217 at the point *)
   chk = Module[{w2g = Get[odir <> wfile]["cuts"], key = First[grp["G3"]], val},
     val = (cutsZ[key] /. GZ[ws_] :> Total[KeyValueMap[#2 GG[#1, xiY] &, fib[ws]]]) /. zz -> zY;
     {key, N[gNum[Coefficient[Expand[val], eps, #]] - gN[Coefficient[Expand[w2g[key]], eps, #], 25], 6] & /@ {-1, 0, 1}}];
   Print["check G3 fibration at the point (difference to x217, eps^-1..1): ", InputForm[chk]];
   AppendTo[g3res, {"G3", main - hres - kA (F1 Sxi)}];
   stamp["G3 done"]]];
(* ======== delta(s23) part: hard parts of the masters whose coefficient has the pole ======== *)
xx = y;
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
(* ======== assembly ======== *)
w2pt = Join[{0, 0}, sgn Get[odir <> wfile]["w2"][{ch, prj}]];
If[Length[w2pt] != Length[ords], Print["FAIL: omega_2 at the point has ", Length[w2pt] - 2, " orders"]; Exit[1]];
parts = Join[yres, g3res, {{"plus and delta(1-v) at the point", kA w2pt Log[1 - x0] + kB w2pt}, {"delta(s23)", dl}}];
total = kcol Total[Last /@ parts];
Quiet[CreateDirectory[odir <> "ctl"]];
Put[<|"ords" -> ords, "total" -> total, "parts" -> parts|>, odir <> "ctl/" <> StringRiffle[{ln, StringReplace[kern, "<-" -> "_"], ch, prj}, "_"] <> ".m"];
stamp["exact result written"];
colN[e_] := Association[Rule @@@ (({#1, N[#2, 16]} &) @@@ CoefficientRules[Expand[gNum[e] SUNN^8], {SUNN, Nf, cm1, cm2}])];
Do[Print["part ", pp[[1]], ": ", InputForm[colN /@ pp[[2]]]], {pp, parts}];
numT = colN /@ total;
Print["total eps^", Min[ords], "..", Max[ords], " (SUNN^8 times, monomials in SUNN, Nf, cm1, cm2): ", InputForm[numT]];

stamp["done"];

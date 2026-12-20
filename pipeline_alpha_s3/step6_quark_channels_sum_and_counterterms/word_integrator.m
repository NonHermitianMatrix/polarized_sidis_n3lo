(* word_integrator.m (2026-12-14): the word integrator of x220_ctline.wls as a library (variable xx, end point Yx passed explicitly):
   FP Int_0^Yx R(xx) log^k(xx) G(w; xx) dxx, words GY[w] = G(w; Yx), shuffle regularization at Yx (regF, toGG -> GG[w, Yx]),
   words of logs (lnW) and of Li_n of rational functions (liW), numerical values gNum (multiple_polylog_library.m gN). *)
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
(* partial fractions over Q, then simple poles at the roots of irreducible factors of degree > 1 *)
pfX[R_, x_] := Module[{terms = If[Head[#] === Plus, List @@ #, {#}] &[Apart[Together[R], x]], out = {}},
   Do[Module[{nu = Numerator[Together[T]], de = Denominator[Together[T]], fl, f, m, cst},
      fl = Select[FactorList[de], ! FreeQ[#[[1]], x] &];
      Which[fl === {}, AppendTo[out, {"poly", Expand[T]}],
       Length[fl] > 1, Print["FAIL: Apart left a product ", T]; Exit[1],
       True, {f, m} = fl[[1]]; cst = Together[de/f^m];
        If[Exponent[f, x] == 1, AppendTo[out, {"pole", cn[-Coefficient[f, x, 0]/Coefficient[f, x, 1]], m, Together[nu/cst/Coefficient[f, x, 1]^m]}],
         If[m > 1 || Exponent[nu, x] >= Exponent[f, x], Print["FAIL: multiple irrational pole ", T]; Exit[1]];
         Do[With[{a = RootReduce[Root[Function[Evaluate[x], Evaluate[f]], j]]}, AppendTo[out, {"pole", a, 1, (nu/cst /. x -> a)/(D[f, x] /. x -> a)}]], {j, Exponent[f, x]}]]]], {T, terms}];
   out];
(* the integrator proper; Y is passed explicitly (two variables per job) *)
dispatch[R_, k_, w_, Yx_] := Total[Function[pc, If[pc[[1]] === "poly",
      Total[Function[{j, cj}, cj ipow[j, k, w, Yx]] @@@ Select[MapIndexed[{#2[[1]] - 1, #1} &, CoefficientList[pc[[2]], xx]], #[[2]] =!= 0 &]],
      pc[[4]] If[pc[[2]] === 0, If[pc[[3]] == 1, i1[0, k, w], ineg[pc[[3]], k, w, Yx]], If[pc[[3]] == 1, i1[pc[[2]], k, w], ishift[pc[[2]], pc[[3]], k, w, Yx]]]]] /@ pfX[R, xx]];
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
(* integration with the symbolic constants (colour, boundary values, logs) split off, so Apart sees numbers only *)
dispatchS[cf_, k_, w_, Yx_] := Module[{tg = Together[cf], nu, de, dc, dx, vars},
   nu = Numerator[tg]; de = Denominator[tg];
   dc = Times @@ (Power @@@ Select[FactorList[de], FreeQ[#[[1]], xx] &]); dx = Together[de/dc];
   vars = DeleteCases[Variables[nu], xx];
   If[vars === {}, dispatch[nu/dx, k, w, Yx]/dc,
    Total[(Times @@ (vars^#1)) dispatch[#2/dx, k, w, Yx] & @@@ CoefficientRules[nu, vars]]/dc]];
integrateS[f_, Yx_] := Total[KeyValueMap[dispatchS[#2, #1[[1]], #1[[2]], Yx] &, f]];
(* numerical values of words (only for checks and the final print) *)
gScal[u_, Yx_] := gScal[u, Yx] = Which[u === {}, 1, AllTrue[u, # === 0 &], Log[Yx]^Length[u]/Length[u]!,
    Last[u] =!= 0, G[u/Yx, 1],
    True, Module[{kz = LengthWhile[Reverse[u], # === 0 &], w, m}, w = Drop[u, -kz]; m = Length[w];
     Expand[(Log[Yx] gScal[Join[w, ConstantArray[0, kz - 1]], Yx] - Sum[gScal[Join[w[[1 ;; j]], {0}, w[[j + 1 ;; m]], ConstantArray[0, kz - 1]], Yx], {j, 0, m - 1}])/kz]]];
gNum[e_] := gN[e /. GG[u_, Yx_] :> gScal[u, Yx] /. ReD[x_] :> Re[N[x, 80]], 30];

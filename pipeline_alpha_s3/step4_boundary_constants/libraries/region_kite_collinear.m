(* region_kite_collinear.m (2026-12-07; notes item 176): F42 m43, class -2 region with both loops collinear to X: the massless kite
   (lines 4 = a, 1 = a - X | 5 = b, 8 = b - X | 9 = a - b, b = k2 - k1) with the trees E_2 = z_a/2, E_6 = (1 - z_b)/2
   (light-cone fractions z = v.p/X.p).  K_m = (-1)^7 Gamma(1+2e) 4 J, (-s23)^(-1-2e) stripped (aexp = -1 - 2e), with
     J = (1/e) B(-2e,-2e) Int_0^1 dy y^(-1-e) (1-y)^(-2e) (1+y)/(1-y) Psi(y) f(1-y),
     Psi(y) = (1-r)/e - y^e Int_0^y dt/t t^(-e) [g(t) - (1-r)],  g(t) = (1-t)^e - r (1-t)^(2e),  r = Gamma(1+e)^2/Gamma(1+2e),
     f(k) = 2F1(-2e,-2e;-4e;k):  d(f,H)/dk = e [M0/k + M1/(k-1)] (f,H),  M0 = {{0,0},{4,4}}, M1 = {{0,-1},{0,0}},  (f,H)(0) = (1,-1).
   y -> 0: integrand ~ y^(-1-e) (H_A + H_B log y), subtracted with the exact constants
     H_A = ((1-r)/e) 2 Gamma(2a)/Gamma(a)^2 (psi(1) - psi(a)),  H_B = -((1-r)/e) Gamma(2a)/Gamma(a)^2,  a = -2e;
   the rest is expanded in words G(w;y) (letters 0, 1) and integrated with gpl_int (shf, gmul, intW, regG).  Needs eps_expansion_one_fold_endpoints.m.
   Series objects: list over eps^0 .. eps^N of Associations word -> coefficient (rationals, Zeta, G1[w]). *)
kM0 = {{0, 0}, {4, 4}}; kM1 = {{0, -1}, {0, 0}}; kv0 = {1, -1};
kcl[p_Association] := Select[Map[Expand, p], # =!= 0 &];
sMul[a_, b_, N_] := Table[kcl[Merge[Join[{<||>}, Table[gmul[a[[i + 1]], b[[k - i + 1]]], {i, 0, k}]], Total]], {k, 0, N}];
gW[p_Association] := Total[KeyValueMap[#2 If[#1 === {}, 1, G1[#1]] &, p]];
(* kappa words of (f,H): word -> M_w1 ... M_wn v0 ; regularized value at kappa = 1 (log(1-kappa) -> 0) *)
kapW[0] = <|{} -> kv0|>;
kapW[n_] := kapW[n] = Select[Association[Flatten[KeyValueMap[Function[{w, v}, {Prepend[w, 0] -> kM0 . v, Prepend[w, 1] -> kM1 . v}], kapW[n - 1]]]], # =!= {0, 0} &];
kv1[n_] := kv1[n] = If[kapW[n] === <||>, {0, 0}, Expand[Total[KeyValueMap[Function[{w, v}, v gW[regG[w]]], kapW[n]]]]];
(* y = 1 - kappa: letters swap (d log kappa = dy/(y-1), d log(kappa-1) = dy/y) *)
yWm[0] = <|{} -> IdentityMatrix[2]|>;
yWm[n_] := yWm[n] = Select[Association[Flatten[KeyValueMap[Function[{w, m}, {Prepend[w, 0] -> kM1 . m, Prepend[w, 1] -> kM0 . m}], yWm[n - 1]]]], # =!= {{0, 0}, {0, 0}} &];
fYk[k_] := fYk[k] = kcl[Merge[Join[{<||>}, Table[Map[Expand[(# . kv1[k - n])[[1]]] &, yWm[n]], {n, 0, k}]], Total]];
kiteJ[Kj_Integer] := kiteJ[Kj] = Module[{Nb = Kj + 2, rc, gS, tS, P, Q, yS, PsiS, omyS, fS, H, a = -2 eps, HAex, HBex, rem, br, ex, zw},
   rc = CoefficientList[Normal[Series[Gamma[1 + eps]^2/Gamma[1 + 2 eps], {eps, 0, Nb + 2}]], eps] // FullSimplify;
   rc = PadRight[rc, Nb + 3];
   gS = Table[kcl[Association[Table[ConstantArray[1, m] -> (If[k == m, 1, 0] - rc[[k - m + 1]] 2^m), {m, 1, k}]]], {k, 0, Nb}];
   tS = Table[<|ConstantArray[0, k] -> (-1)^k|>, {k, 0, Nb}];
   P = sMul[tS, gS, Nb]; Q = Map[KeyMap[Prepend[#, 0] &, #] &, P];
   yS = Table[<|ConstantArray[0, k] -> 1|>, {k, 0, Nb}];
   PsiS = MapThread[kcl[Merge[{#1, #2}, Total]] &, {Table[<|{} -> -rc[[k + 2]]|>, {k, 0, Nb}], Map[(-#) &, sMul[yS, Q, Nb], {2}]}];
   omyS = Table[<|ConstantArray[1, k] -> (-2)^k|>, {k, 0, Nb}];
   fS = Table[fYk[k], {k, 0, Nb}];
   H = sMul[sMul[omyS, PsiS, Nb], fS, Nb];
   zw = Select[Flatten[Keys /@ H, 1], Length[#] >= 2 && AllTrue[#, # === 0 &] &];
   If[zw =!= {}, Print["kiteJ: unexpected words 0^m, m >= 2: ", InputForm[Take[zw, UpTo[4]]]]];
   (* consistency of the word expansion with the exact y -> 0 constants *)
   HAex = Normal[Series[(1 - Gamma[1 + eps]^2/Gamma[1 + 2 eps])/eps 2 Gamma[2 a]/Gamma[a]^2 (PolyGamma[1] - PolyGamma[a]), {eps, 0, Nb + 2}]];
   HBex = Normal[Series[-(1 - Gamma[1 + eps]^2/Gamma[1 + 2 eps])/eps Gamma[2 a]/Gamma[a]^2, {eps, 0, Nb + 2}]];
   kiteChk = {Table[{k, Lookup[H[[k + 1]], Key[{}], 0], Coefficient[HAex, eps, k]}, {k, 0, Nb}], Table[{k, Lookup[H[[k + 1]], Key[{0}], 0], Coefficient[HBex, eps, k]}, {k, 0, Nb}]};
   rem[j_] := Module[{acc = {}}, Do[With[{A = gmul[<|ConstantArray[0, n] -> (-1)^n|>, H[[j - n + 1]]],
        B = gmul[<|ConstantArray[0, n] -> (-1)^n|>, kcl[<|{} -> Coefficient[HAex, eps, j - n], {0} -> Coefficient[HBex, eps, j - n]|>]]},
       Do[With[{rho = Lookup[A, Key[w], 0] (1 + x)/(x (1 - x)) - Lookup[B, Key[w], 0]/x}, If[rho =!= 0, AppendTo[acc, intW[rho, w]]]], {w, Union[Keys[A], Keys[B]]}]], {n, 0, j}];
     kcl[Merge[Join[{<||>}, acc], Total]]];
   br = Sum[eps^j (gW[rem[j]] - Coefficient[HAex, eps, j + 1] - Coefficient[HBex, eps, j + 2]), {j, 0, Nb}];
   ex = Normal[Series[Gamma[-2 eps]^2/Gamma[-4 eps]/eps, {eps, 0, Kj + 3}]] br;
   Expand[Sum[eps^o Coefficient[Expand[ex], eps, o], {o, -3, Kj}]]];
(* rhs of the region row (m43, lam = -2, k = -1) in the units of specRhsF (x110p_regspec.m) *)
kiteRhs[lam_, k_, spv_, K_] := Module[{nrm, lo, Kj, s},
   nrm = Sin[Pi (-1 - 2 eps)]/(Sin[2 Pi eps] (-Gamma[2 eps - 1] Gamma[1 - eps]^3/Gamma[3 - 3 eps])) Abs[spv]^(lam eps) spv^k;
   lo = With[{t = Series[nrm, {eps, 0, 2}]}, t[[4]]/t[[6]]];
   Kj = K - lo;
   s = Series[nrm (-4) Gamma[1 + 2 eps] (kiteJ[Kj] + O[eps]^(Kj + 1)), {eps, 0, K}];
   If[s[[5]]/s[[6]] <= K, Print["kiteRhs: J too short for K = ", K]];
   Expand[Normal[s]]];

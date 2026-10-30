(* s06 step 4c-INITIAL (finite-field canonical forms, rule R41): canonical form of a multi-master sector from its maximal-cut DE
   with INITIAL (Dlapa-Henn-Yan, arXiv:2002.02340; 2211.16357) on FiniteFlow (arXiv:1905.08019).
   0. Local exponents: residues of A0_v at every letter (other variables at fixed rationals) and at v = infinity. A letter with
      a non-integer (half-integer) residue eigenvalue needs its square root (v1 used tr A0 only, which misses pairs of sqrt
      masters: RR0129 has eigenvalues {-1/2,-1/2,0} at (s+t)^2+4w, integer trace).
   1. Seed: a uniform-weight integral is constant at eps = 0 on the maximal cut, so its row c (I1 = c.f, d f = A f) solves
      d c = -c A0. Ansatz c = (prod sqrt(R_k)^a_k) N/Q, a_k in {0,1}: rational part V = N/Q solves d V + V (A0 + sum a_k/2 dlog R_k) = 0;
      power of letter l in Q = largest (eigenvalue + a_l/2) that is an integer; degree of N in v = deg_v Q + largest integer
      (mu - sum a_k deg_v(R_k)/2) at infinity. N from the exact null space at sampled rational points; solutions verified symbolically.
   2. Basis f' = Rm f with the seed first (identity with one row replaced by c, moved to the top).
   3. Odd letters: for each root R, linear A with rational coefficients and A^2 - R = kappa * (product of <= 2 rational letters),
      solved exactly; ansatz = d log of rational letters and of (A - sqrt R)/(A + sqrt R).
   4. INITIAL TCalc along one variable x, roots passed as "SquareRoots" -> {r[k][x] -> Sqrt[R_k]}.
   5. f = Rm^-1 . T g. Gates: eps-factorized in ALL variables (exact points, two eps values, algebraic numbers RootReduced);
      simple poles checked symbolically when T is rational (with roots: d log form holds by the INITIAL ansatz along x, recorded
      in "dlogChecked"). Integrability is inherited (T is a basis change of an integrable DE; its gate passed upstream).
   Run: FAMILY=<family> SECTOR=<id> SECTOR_NMASTERS=<n> math -script common/s06_sector_initial.wls
   Output: s06_result/sec/<id>/canon.m <|"method" -> "INITIAL", "roots", "seed", "Rm", "T" (f = T g), "status", Gates|> *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[nm_, t_] := (gates[nm] = TrueQ[t]; pr["GATE ", nm, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; vars = dm["vars"]; n = Length[dm["masters"]];
If[n < 2, pr["TOOL one-master sector: handled by s06_sector_canon.wls"]; pr["DONE sector initial (skipped)"]; Exit[]];
ep = Symbol["ep"]; t0 = AbsoluteTime[];
A = Map[Together, dm["A"], {3}];
gate["A_regular_at_ep0", AllTrue[Flatten[A], !PossibleZeroQ[Denominator[#] /. ep -> 0] &]];
If[!gates["A_regular_at_ep0"], pr["ALLCHECKS FAIL"]; pr["DONE sector initial"]; Exit[]];
A0 = Map[Together, A /. ep -> 0, {3}];
$FiniteFlowLibPath = "/u/home/r/rushil/polarized_sidis_n3lo/.tools/finiteflow/install/mathlib";
$LibraryPath = Flatten[{$LibraryPath, $FiniteFlowLibPath}];
$Path = Flatten[{$Path, "/u/home/r/rushil/polarized_sidis_n3lo/.tools/finiteflow/mathlink", "/u/home/r/rushil/polarized_sidis_n3lo/.tools/INITIAL"}];
Get["FiniteFlow`"]; Get["INITIAL`"];
letsOf[m_] := DeleteDuplicates@Select[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[m]], !FreeQ[#, Alternatives @@ vars] && FreeQ[#, ep] &];
letsA = letsOf[A]; lets0 = letsOf[A0];
fixVals = {17/7, 23/11}; fix[v_] := Thread[DeleteCases[vars, v] -> fixVals]; iv[v_] := Position[vars, v][[1, 1]];
resAt[M_, g_, v_] := Module[{fl = FactorList[PolynomialLCM @@ (Denominator /@ Flatten[M])], m, r, R},
   m = Max[0, Cases[fl, {f_, e_} /; Together[f/g] === 1 || Together[f/g] === -1 :> e]];
   If[m != 1, Return[{m, {}}]];
   r = First[v /. Solve[g == 0, v]];
   R = Map[RootReduce, (Map[Together, M g] / D[g, v]) /. v -> r, {2}];
   {1, RootReduce /@ Eigenvalues[R]}];
val0[p_, y_] := If[p === 0, Infinity, Min[Exponent[Expand[p], y, Min]]];
resInf[M_, v_] := Module[{y = Unique["y"], My, ord},
   My = Map[Together, -(M /. v -> 1/y)/y^2, {2}];
   ord = Max[0, Max[-(val0[Numerator[#], y] - val0[Denominator[#], y]) & /@ DeleteCases[Flatten[My], 0]]];
   If[ord > 1, {ord, {}}, {ord, Eigenvalues[Map[Together, (y My) /. y -> 0, {2}]]}]];
(* ---- 0. local exponents ---- *)
eig = Association[]; nonF = {};
Do[Module[{v = SelectFirst[vars, Exponent[l, #] > 0 &], M, gs, res},
    M = Map[Together, A0[[iv[v]]] /. fix[v], {2}];
    gs = Select[FactorList[l /. fix[v]][[All, 1]], !FreeQ[#, v] &];
    res = resAt[M, #, v] & /@ gs;
    If[AnyTrue[res, #[[1]] > 1 &], AppendTo[nonF, l]; eig[l] = $Failed, eig[l] = Flatten[res[[All, 2]]]]], {l, lets0}];
eigInf = Table[resInf[Map[Together, A0[[iv[v]]] /. fix[v], {2}], v], {v, vars}];
H = Select[lets0, ListQ[eig[#]] && AnyTrue[eig[#], !IntegerQ[#] && IntegerQ[2 #] &] &];
pr["TOOL sector ", Environment["SECTOR"], ": ", n, " masters, vars ", vars, "; residue eigenvalues ", InputForm[Normal[eig]],
   "; roots needed (half-integer eigenvalues): ", InputForm[H], If[nonF === {}, "", "; non-Fuchsian letters " <> ToString[InputForm[nonF]]]];
nr = Length[H]; rr = Table[Symbol["r"][k], {k, nr}];
(* ---- 1. seeds ---- *)
dens0 = DeleteDuplicates[Join[lets0, H]];
randPt[] := Module[{pt}, While[True, pt = Thread[vars -> Table[RandomInteger[{-199, 199}]/RandomInteger[{2, 97}], {3}]];
     If[FreeQ[Together[(dens0 /. pt)], 0] && FreeQ[Together[Denominator /@ Flatten[A0] /. pt], 0] && AllTrue[H /. pt, # > 0 &], Return[pt]]]];
maxInt[l_] := Max[Prepend[Select[l, IntegerQ], -Infinity]];
seeds = {};
Do[Module[{shift, pow, Q, degB, phi, K, M, dQQ, dphi, npt, rows, ns, sols},
    shift[l_] := If[MemberQ[H, l], a[[Position[H, l][[1, 1]]]]/2, 0];
    pow = Association[(# -> If[ListQ[eig[#]], Max[0, maxInt[eig[#] + shift[#]]], 2]) & /@ lets0];
    Q = Times @@ (#^pow[#] & /@ lets0);
    degB = Table[If[eigInf[[k, 1]] > 1, Exponent[Q, vars[[k]]] + 6,
        Max[0, Exponent[Q, vars[[k]]] + maxInt[eigInf[[k, 2]] - Sum[a[[j]] Exponent[H[[j]], vars[[k]]]/2, {j, nr}]]]], {k, 3}];
    phi = Flatten[Outer[Times, Sequence @@ Table[vars[[k]]^Range[0, degB[[k]]], {k, 3}]]]; K = Length[phi];
    M = Table[Map[Together, A0[[k]] + IdentityMatrix[n] Sum[a[[j]]/2 D[Log[H[[j]]], vars[[k]]], {j, nr}], {2}], {k, 3}];
    pr["TOOL seed ansatz sqrt exponents ", a, ": Q powers ", InputForm[Normal[pow]], ", degree bounds ", degB, ", ", n K, " unknowns"];
    If[n K > 6000, pr["TOOL   ansatz too large, skipped"],
      dQQ = Table[Together[D[Q, v]/Q], {v, vars}]; dphi = Table[D[phi, v], {v, vars}];
      npt = Ceiling[K/3] + 8;
      rows = Flatten[Table[With[{pt = randPt[]}, With[{ph = phi /. pt, Mp = M /. pt, dp = dphi /. pt, dq = dQQ /. pt},
            Flatten[Table[Flatten[Table[If[i === j, dp[[v]] - dq[[v]] ph, 0] + Mp[[v, i, j]] ph, {i, n}]], {v, 3}, {j, n}], 1]]], {npt}], 1];
      ns = NullSpace[rows];
      sols = Select[Map[Together, (Partition[#, K] . phi)/Q] & /@ ns,
         Function[V, AllTrue[Range[3], Function[k, AllTrue[Together[D[V, vars[[k]]] + V . M[[k]]], # === 0 &]]]]];
      pr["TOOL   null space ", Length[ns], ", verified ", Length[sols]];
      seeds = Join[seeds, {#, a} & /@ sols]]], {a, Tuples[{0, 1}, nr]}];
gate["seed_found", Length[seeds] > 0];
If[seeds === {}, pr["ALLCHECKS FAIL"]; pr["DONE sector initial"]; Exit[]];
(* ---- 3. odd letters ---- *)
oddA = Table[Module[{R = H[[k]], cs, Aa, kap, cand, out = {}},
     cand = DeleteDuplicates[Join[{1}, letsA, Times @@@ Subsets[letsA, {2}]]];
     cand = Select[cand, Total[Exponent[#, vars]] <= Max[2, Total[Exponent[R, vars]]] || # === 1 &];
     Do[Module[{aa = Array[cs, 4], eqs, sol},
        Aa = aa[[1]] + aa[[2 ;; 4]] . vars;
        eqs = CoefficientRules[Expand[Aa^2 - R - kap L], vars][[All, 2]];
        sol = Quiet[Solve[Thread[eqs == 0], Append[aa, kap]]]; If[!ListQ[sol], sol = {}];
        sol = Select[sol, (kap /. #) =!= 0 && FreeQ[Append[aa, kap] /. #, cs | kap] &];
        Do[With[{A1 = Aa /. so}, If[AllTrue[Append[aa, kap] /. so, Element[#, Rationals] &] && !FreeQ[A1, Alternatives @@ vars],
            AppendTo[out, Expand[A1]]]], {so, sol}]], {L, cand}];
     DeleteDuplicates[out, Expand[#1 + #2] === 0 &]], {k, nr}];
pr["TOOL odd-letter numerators A per root: ", InputForm[oddA]];
(* ---- 2., 4., 5. ---- *)
sqR = Table[rr[[k]] -> Sqrt[H[[k]]], {k, nr}];
toSym[e_, x_] := e /. Table[With[{R = H[[k]], rk = rr[[k]][x]}, Power[R, p_] /; Denominator[p] == 2 :> R^(p - 1/2) rk], {k, nr}];
(* A_g = T^-1 (A T - dT) must equal eps * (eps-free): checked at 2 kinematic points, 3 eps values, exact algebraic numbers *)
epsCheck[Tt_] := Module[{ok = True, es = {1/7, 3/19, 5/53}},
   Do[Module[{ptK = randPt[], Tp, dT, Ag},
      Tp = Tt /. ptK;
      dT = Table[D[Tt /. Select[ptK, First[#] =!= vars[[k]] &], vars[[k]]] /. ptK, {k, 3}];
      Do[Ag = Table[With[{T1 = Tp /. ep -> e}, Inverse[T1] . ((A[[k]] /. ptK /. ep -> e) . T1 - (dT[[k]] /. ep -> e))/e], {e, es}];
        If[!AllTrue[Flatten[RootReduce[{Ag[[1]] - Ag[[2]], Ag[[1]] - Ag[[3]]}]], # == 0 &], ok = False], {k, 3}]], {2}];
   ok];
result = $Failed;
Do[If[result =!= $Failed, Break[]];
  Module[{c, k0, perm, Rm, Rmi, Ap, x = vars[[kx]], ans, Tm, Tt, ta = AbsoluteTime[], cS, sqf},
    sqf = Times @@ (Sqrt[H]^seeds[[ks, 2]]); c = seeds[[ks, 1]] sqf;
    k0 = First[SortBy[Select[Range[n], c[[#]] =!= 0 &], LeafCount[c[[#]]] &]];
    Rm = ReplacePart[IdentityMatrix[n], k0 -> c]; perm = Prepend[Delete[Range[n], k0], k0]; Rm = Rm[[perm]];
    Rmi = Inverse[Rm];
    Ap = Map[toSym[Together[PowerExpand[#]], x] &, (D[Rm, x] + Rm . A[[kx]]) . Rmi, {2}];
    ans = Join[D[Log[#], x] & /@ Select[letsA, !FreeQ[#, x] &],
       Flatten[Table[toSym[Together[D[Log[(Aa - Sqrt[H[[k]]])/(Aa + Sqrt[H[[k]]])], x]], x], {k, nr}, {Aa, oddA[[k]]}]]];
    ans = DeleteCases[DeleteDuplicates[ans], 0];
    pr["TOOL seed ", ks, " (sqrt exponents ", seeds[[ks, 2]], ", row ", k0, "), variable ", x, ": ", Length[ans], " ansatz functions"];
    Tm = Quiet[If[nr == 0, TCalc[Ap, ans, x, ep], TCalc[Ap, ans, x, ep, "SquareRoots" -> Table[rr[[k]][x] -> Sqrt[H[[k]]], {k, nr}]]]];
    If[!MatrixQ[Tm] || Dimensions[Tm] =!= {n, n}, pr["TOOL   TCalc: no full T (", Round[AbsoluteTime[] - ta, 0.1], " s)"],
      Tt = Rmi . (Tm /. Table[rr[[k]][x] -> Sqrt[H[[k]]], {k, nr}]);
      If[epsCheck[Tt], result = <|"seed" -> c, "seedSqrtExponents" -> seeds[[ks, 2]], "seedRow" -> k0, "Rm" -> Rm, "variable" -> x, "Tinitial" -> Tm, "T" -> Tt|>;
        pr["TOOL   T found and eps-factorized in all variables (", Round[AbsoluteTime[] - ta, 0.1], " s)"],
        pr["TOOL   T found along ", x, " but NOT eps-factorized in all variables (", Round[AbsoluteTime[] - ta, 0.1], " s)"]]]],
  {ks, Length[seeds]}, {kx, 3}];
gate["canonical_found", result =!= $Failed];
If[result =!= $Failed,
  gate["eps_factorized_all_variables", True];
  If[nr == 0,
    Module[{Ag = Table[Map[Together, Inverse[result["T"]] . (A[[k]] . result["T"] - D[result["T"], vars[[k]]]), {2}], {k, 3}]},
      gate["simple_poles_dlog", AllTrue[Flatten[Table[AllTrue[FactorList[Denominator[Together[Ag[[k, i, j]]/ep]]], #[[2]] <= 1 || FreeQ[#[[1]], vars[[k]]] &], {k, 3}, {i, n}, {j, n}]], TrueQ]];
      result["A"] = Ag]];
  Put[Join[<|"sector" -> Environment["SECTOR"], "masters" -> dm["masters"], "vars" -> vars, "method" -> "INITIAL", "roots" -> H, "oddLetterA" -> oddA,
      "status" -> If[nr == 0, "rational", "algebraic"], "dlogChecked" -> If[nr == 0, "all variables", "along " <> ToString[result["variable"]] <> " (INITIAL ansatz)"]|>,
      result, <|"Gates" -> gates|>], FileNameJoin[{out, "canon.m"}]]];
pr["TOOL done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE sector initial"];

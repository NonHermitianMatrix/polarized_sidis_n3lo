(* s06 step 6 (PLAN §13, rule R42): solution of the masters of family FAMILY by iterated integrals along a straight path.
   Input: Kira-basis DE d M = A M (de_matrix.m), a triangularizing transformation M = T g (TRI: canonical.m "Ttotal",
   product of its factors), boundary values M(X0) from AMFlow (boundary_amflow.m) and the second point X1 with its
   independent AMFlow values (BOUNDARY_X1, default boundary_amflow_X1.m).
   1. B_v = T^-1 (A_v T - d_v T) exactly; expanded B = sum_j eps^j B_j; gate: no negative eps powers, B_0 strictly lower triangular.
   2. Path X(t) = X0 + t (X1 - X0); gate: no denominator factor of B or T has a real zero for t in [0,1].
   3. g(X0) = T(X0)^-1 M(X0) as a Laurent series in eps (orders limited by the AMFlow data).
   4. Order by order g_k'(t) = sum_j B_j(X(t)).X'(t) g_(k-j)(t): the exact solution is the nested one-fold integrals of these
      explicit kernels from t = 0; here they are evaluated at t = 1 by AMFlow's series-continuation ODE solver (check of the solution).
   5. Gate: M(X1) = T(X1) g(X1) equals the independent AMFlow values at X1, order by order, to >= MIN_DIGITS (default 25).
   Run: FAMILY=<family> math -script common/s06_path_solve.wls     Output: s06_result/fam/<family>/path_solution.m *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[nm_, t_] := (gates[nm] = TrueQ[t]; pr["GATE ", nm, If[TrueQ[t], " PASS", " FAIL"]]);
fam = Environment["FAMILY"]; out = FileNameJoin[{"/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result/fam", fam}];
env[k_, d_] := If[StringQ[Environment[k]], Environment[k], d];
minDigits = ToExpression[env["MIN_DIGITS", "25"]]; t0 = AbsoluteTime[];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; vars = dm["vars"]; n = Length[dm["masters"]]; ep = Symbol["ep"];
A = Map[Together, dm["A"], {3}];
cn = Get[FileNameJoin[{out, env["TRI", "canonical.m"]}]];
pr["TOOL triangularizer variables ", cn["variables"], ", change ", InputForm[cn["change"]]];
gate["tri_same_variables", cn["variables"] === vars];
T = Map[Together, Dot @@ cn["Ttotal"], {2}]; Ti = Map[Together, Inverse[T], {2}];
(* 1. transformed connection *)
B = Table[Map[Together, Ti . (A[[k]] . T - D[T, vars[[k]]]), {2}], {k, 3}];
lowE = Min[Table[With[{e = B[[k, i, j]]}, If[e === 0, Infinity, Exponent[Series[e, {ep, 0, 0}] // Normal // (# + ep^99 &), ep, Min]]], {k, 3}, {i, n}, {j, n}]];
gate["no_negative_eps_powers", lowE >= 0];
B0 = Map[Together, B /. ep -> 0, {3}];
gate["B0_strictly_lower_triangular", AllTrue[Flatten[Table[If[j >= i, B0[[k, i, j]] === 0, True], {k, 3}, {i, n}, {j, n}]], TrueQ]];
(* 2. path *)
bA = Get[FileNameJoin[{out, "boundary_amflow.m"}]]; bB = Get[FileNameJoin[{out, env["BOUNDARY_X1", "boundary_amflow_X1.m"]}]];
X0 = vars /. bA["point"]; X1 = vars /. bB["point"]; tt = Symbol["tt"];
Xt = X0 + tt (X1 - X0);
dens = DeleteDuplicates@Select[Flatten[FactorList[Denominator[#]][[All, 1]] & /@ Flatten[{B, T, Ti}]], !FreeQ[#, Alternatives @@ vars] && FreeQ[#, ep] &];
crossing = Select[dens, Function[d, With[{p = Together[d /. Thread[vars -> Xt]]}, !FreeQ[p, tt] && Length[Solve[p == 0 && 0 <= tt <= 1, tt, Reals]] > 0]]];
pr["TOOL X0 = ", X0, ", X1 = ", X1, "; ", Length[dens], " letters; vanishing on the path: ", InputForm[crossing]];
gate["path_regular", crossing === {}];
(* 3. boundary in the triangular basis *)
key[gli_] := ToExpression["j"][Symbol[fam], Sequence @@ gli[[2]]];
toSer[v_, ord_] := Normal[v] /. Symbol["eps"] -> ep;
valA = Association[bA["values"]]; valB = Association[bB["values"]];
gate["boundary_masters_present", AllTrue[dm["masters"], KeyExistsQ[valA, key[#]] && KeyExistsQ[valB, key[#]] &]];
kM = bA["epsorder"] - 4;   (* AMFlow: eps-order argument minus 2 * loops; both families have 2 loop momenta *)
MA = Table[toSer[valA[key[m]], kM] + O[ep]^(kM + 1), {m, dm["masters"]}];
MB = Table[toSer[valB[key[m]], kM] + O[ep]^(kM + 1), {m, dm["masters"]}];
gX0 = Series[(Ti /. Thread[vars -> X0]) . MA, {ep, 0, kM + 5}];
kLo = Min[Cases[gX0, s_SeriesData :> s[[4]] / s[[6]]]]; kHi = Min[Cases[gX0, s_SeriesData :> s[[5]] / s[[6]]]] - 1;
pr["TOOL g(X0) known for eps orders ", kLo, " .. ", kHi];
(* 4. order-by-order ODE along the path *)
jMax = kHi - kLo;
Bj = Table[Table[Map[Together[SeriesCoefficient[#, {ep, 0, jj}]] &, B[[k]], {2}], {k, 3}], {jj, 0, jMax}];
Bt = Table[Map[Together, Sum[(Bj[[jj + 1, k]] /. Thread[vars -> Xt]) (X1 - X0)[[k]], {k, 3}], {2}], {jj, 0, jMax}];
(* the order-by-order system as ONE linear ODE in t with no eps: G = (g_kLo, ..., g_kHi), G' = Mbig(t) G, Mbig block lower
   triangular with blocks Bt_(k-k'); solved from t = 0 to 1 by AMFlow's series-continuation solver (diffeq_solver/DESolver.m,
   calls as in its examples/differential_equation_solver): LoadSystem, GetPoles, RunSegment, RegularRun *)
nk = kHi - kLo + 1;
Mbig = ArrayFlatten[Table[If[kk >= kk2, Bt[[kk - kk2 + 1]], ConstantArray[0, {n, n}]], {kk, nk}, {kk2, nk}]];
G0 = Flatten[Table[SeriesCoefficient[gX0[[i]], {ep, 0, k}], {k, kLo, kHi}, {i, n}]];
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/wolfram_userbase/Applications/amflow/diffeq_solver/DESolver.m"];
SetDefaultOptions[];
etaS = Symbol["eta"];   (* the solver package's variable, on $ContextPath after Get *)
tS = AbsoluteTime[];
LoadSystem["path", Map[Together, Mbig /. tt -> etaS, {2}], G0, 0];
run = RunSegment[GetPoles[DE["path"]], 0, 1];
RegularRun["path", run];
G1 = BC["path"];
pr["TOOL path ODE: ", n nk, " equations (block lower triangular), AMFlow DESolver 0 -> 1 in ", Round[AbsoluteTime[] - tS, 0.1], " s"];
gate["path_solution_obtained", VectorQ[G1, NumberQ] && Length[G1] == n nk];
gX1 = Table[Sum[G1[[(k - kLo) n + i]] ep^k, {k, kLo, kHi}] + O[ep]^(kHi + 1), {i, n}];
MX1 = Series[(T /. Thread[vars -> X1]) . gX1, {ep, 0, kM}];
(* 5. comparison with the independent AMFlow values at X1 *)
cmp = Table[With[{a = SeriesCoefficient[MX1[[m]], {ep, 0, k}], b = SeriesCoefficient[MB[[m]], {ep, 0, k}]},
     If[NumberQ[a] && NumberQ[b], If[Abs[b] == 0, If[Abs[a] < 10^-30, 60, 0], -Log10[Abs[(a - b)/b] + 10^-60]], Missing[]]],
   {m, n}, {k, kLo - 6, kM}];
digits = Cases[Flatten[cmp], _?NumberQ];
pr["TOOL agreement digits per master (rows) and eps order ", kLo - 6, ".. (columns): ", InputForm[Map[If[NumberQ[#], Round[#], #] &, cmp, {2}]]];
gate["agrees_with_AMFlow_X1", Length[digits] > 0 && Min[digits] >= minDigits];
Put[<|"family" -> fam, "method" -> "iterated integrals along a straight path (R42)", "vars" -> vars, "X0" -> X0, "X1" -> X1,
    "T" -> T, "B" -> B, "epsOrdersG" -> {kLo, kHi}, "gX0" -> Normal[gX0], "MX1" -> Normal[MX1], "agreementDigits" -> cmp,
    "seconds" -> AbsoluteTime[] - t0, "Gates" -> gates|>, FileNameJoin[{out, "path_solution.m"}]];
pr["TOOL done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE path solve"];

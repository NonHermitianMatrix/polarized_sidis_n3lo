(* x264_gauge (2026-12-14, notes item 244(j)): rational gauge removing the confluent apparent points of the transport frame.
   A = Bal^-1 (M Bal - Bal') has denominator factors P(y, eps) = y q(y) + eps p1(y), irreducible, root y_c ~ eps at s23 = 0: expanded in
   eps they give poles of order k+1 at y = 0 in A_k, and the order-by-order transport fails (F21, F34, F37, F38, F77, F106).  The points are
   apparent (the masters are regular there), so a gauge ht = B g, B^-1 = 1 + E/P, E polynomial in y of degree < deg P over Q(eps), i.e. an
   element of the residue field Q(eps)[y]/(P) (all roots of P at once), removes P from the denominators:
   kind 2 (pf^2 entries, rows R2, columns S, R2 and S disjoint): ht_R2 = g_R2 + C ht_S, C = Dm/P, Dm = -N2/P' mod P, N2 = P^2 A_R2S mod P;
   kind 1 (simple pole, residue rank 1, eigenvalue 1, left eigenvector v mod P, v_p = 1): g_p = v.ht/P, p the topologically last component
   of the support of v with v_p invertible mod P without an eps pole.
   Checks: no confluent factor left; R'(0) Bl' = Bl' J exactly, Bl' = B(0)^-1 Bl; lowest eps power of Bl' and of the new entries; eigenvalues
   of the eps^0 residue at 0.  Output Kfam/<F>_sl_g264.m: "A" (new frame matrix), "B" (ht = B g), "Binv0" (B^-1 at 0), "log".
   usage: remove_apparent_singularities_gauge.wls F *)
$HistoryLength = 0; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; F = args[[1]];
kf[x_] := odir <> "Kfam/" <> F <> "_sl" <> x;
M = Get[kf["_gframe.m"]]["M"]; n = Length[M]; cf = Get[kf["_c166q.m"]]; Bal = cf["Bal"] /. y -> s23;
A = If[Bal === IdentityMatrix[n], M, Together[Inverse[Bal] . (M . Bal - D[Bal, s23])]];
nzOf[X_] := Position[X, x_ /; x =!= 0, {2}, Heads -> False];
isPf[q_, pf_] := Expand[q - pf] === 0 || Expand[q + pf] === 0;
pord[e_, pf_] := If[e === 0, 0, Total[Cases[FactorList[Denominator[Together[e]]], {q_, k_} /; isPf[q, pf] :> k]]];
confOf[X_] := Module[{fl = Select[Union[Flatten[Table[FactorList[Denominator[Together[X[[p[[1]], p[[2]]]]]]][[All, 1]], {p, nzOf[X]}]]], ! FreeQ[#, s23] &]},
   Select[fl, ! FreeQ[#, eps] && (# /. {s23 -> 0, eps -> 0}) === 0 && Together[# - s23 Coefficient[#, s23]] =!= 0 &]];
ld[x_] := If[x === 0, Infinity, With[{t = Together[x]}, If[t === 0, Infinity, Exponent[Expand[Numerator[t]], eps, Min] - Exponent[Expand[Denominator[t]], eps, Min]]]];
(* residue-field arithmetic: polynomials in s23 of degree < deg pf over Q(eps) *)
modInv[e_, pf_] := Module[{t = Together[e], g}, g = PolynomialExtendedGCD[Numerator[t], pf, s23];
   If[! FreeQ[g[[1]], s23], Print["not invertible mod the factor"]; Exit[4]];
   modP[Denominator[t] g[[2, 1]]/g[[1]], pf]];
modP[e_, pf_] := Module[{t = Together[e], g, t2}, If[t === 0, 0,
    g = PolynomialExtendedGCD[Denominator[t], pf, s23]; If[! FreeQ[g[[1]], s23], Print["denominator has the factor: modP undefined"]; Exit[4]];
    t2 = Together[Numerator[t] g[[2, 1]]/g[[1]]]; If[! FreeQ[Denominator[t2], s23], Print["modP: s23 in the coefficient denominator"]; Exit[4]];
    Collect[PolynomialRemainder[Numerator[t2], pf, s23]/Denominator[t2], s23, Together]]];
(* topological rank of the masters in the full coupling graph of A *)
nz0 = nzOf[A]; gr = Graph[Range[n], Union[DirectedEdge[#[[2]], #[[1]]] & /@ Select[nz0, #[[1]] != #[[2]] &]]];
sccs = ConnectedComponents[gr]; comp = ConstantArray[0, n]; Do[comp[[sccs[[c]]]] = c, {c, Length[sccs]}];
cg = Graph[Range[Length[sccs]], Union[DirectedEdge[comp[[#[[2]]]], comp[[#[[1]]]]] & /@ Select[nz0, comp[[#[[1]]]] != comp[[#[[2]]]] &]]];
rk = ConstantArray[0, n]; With[{ts = TopologicalSort[cg]}, Do[rk[[sccs[[ts[[r]]]]]] = r, {r, Length[ts]}]];
stamp[F, ": ", n, " masters, ", Length[sccs], " strongly connected components (largest ", Max[Length /@ sccs], ")"];
pfs = confOf[A]; stamp["confluent factors: ", InputForm[pfs]];
Btot = IdentityMatrix[n]; BinvTot = IdentityMatrix[n]; logs = {};
Do[Do[Module[{ex, p1, p2, mx, B, Binv, Pp = D[pf, s23], chg = {}},
     ex = Association[Table[p -> pord[A[[p[[1]], p[[2]]]], pf], {p, nzOf[A]}]]; mx = Max[Append[Values[ex], 0]];
     If[mx == 0, Break[]];
     If[mx > 2, Print["pole order ", mx, " at the factor: not covered"]; Exit[4]];
     If[mx == 2,
      Module[{R2, S2, Dm, C, AC, CA, iPp = modInv[Pp, pf]},
       p2 = Keys[Select[ex, # == 2 &]]; R2 = Union[p2[[All, 1]]]; S2 = Union[p2[[All, 2]]];
       If[Intersection[R2, S2] =!= {}, Print["kind 2 with overlapping rows and columns"]; Exit[4]];
       Dm = Table[If[pord[A[[i, j]], pf] == 2, modP[-Together[A[[i, j]] pf^2] iPp, pf], 0], {i, R2}, {j, S2}];
       C = Table[Together[Dm[[a, b]]/pf], {a, Length[R2]}, {b, Length[S2]}];
       stamp["kind 2 at ", InputForm[pf], ": rows ", R2, " columns ", S2, "; lowest eps power of C at s23 = 1/5: ", Min[ld /@ Flatten[C /. s23 -> 1/5]],
        ", at s23 = 0: ", Min[ld /@ Flatten[C /. s23 -> 0]]];
       AC = Table[Sum[A[[i, R2[[a]]]] C[[a, b]], {a, Length[R2]}], {i, n}, {b, Length[S2]}];
       CA = Table[Sum[C[[a, b]] A[[S2[[b]], l]], {b, Length[S2]}], {a, Length[R2]}, {l, n}];
       Do[A[[i, S2[[b]]]] += AC[[i, b]], {i, n}, {b, Length[S2]}];
       Do[A[[R2[[a]], l]] -= CA[[a, l]], {a, Length[R2]}, {l, n}];
       Do[A[[R2[[a]], S2[[b]]]] -= Sum[C[[a, c]] AC[[S2[[c]], b]], {c, Length[S2]}] + D[C[[a, b]], s23], {a, Length[R2]}, {b, Length[S2]}];
       chg = Union[Flatten[Table[{i, S2[[b]]}, {i, n}, {b, Length[S2]}], 1], Flatten[Table[{R2[[a]], l}, {a, Length[R2]}, {l, n}], 1]];
       B = IdentityMatrix[n]; Binv = IdentityMatrix[n];
       Do[B[[R2[[a]], S2[[b]]]] = C[[a, b]]; Binv[[R2[[a]], S2[[b]]]] = -C[[a, b]], {a, Length[R2]}, {b, Length[S2]}];
       AppendTo[logs, {pf, 2, R2, S2}]]];
     If[mx == 1,
      Module[{Nm, rows, cols, i0, sup, cand, p, v, okE, okR, AB, vOf},
       p1 = Keys[Select[ex, # == 1 &]];
       Nm = Association[Table[p -> modP[Together[A[[p[[1]], p[[2]]]] pf], pf], {p, p1}]];
       rows = Union[p1[[All, 1]]];
       i0 = First[MaximalBy[rows, Count[p1, {#, _}] &]];
       sup = Sort[Cases[p1, {i0, j_} :> j]];
       cols = Union[p1[[All, 2]]];
       vOf[q_] := Module[{iv = modInv[Nm[{i0, q}], pf], w = ConstantArray[0, n]}, Do[w[[j]] = modP[Nm[{i0, j}] iv, pf], {j, sup}]; w[[q]] = 1; w];
       cand = SortBy[sup, -rk[[#]] &]; p = 0;
       Do[With[{w = vOf[q]}, With[{lw = Min[ld /@ w[[sup]]]}, Print["   candidate ", q, " rank ", rk[[q]], ": lowest eps power of v ", lw];
           If[lw >= 0, p = q; v = w; Break[]]]], {q, Take[cand, UpTo[12]]}];
       stamp["kind 1 at ", InputForm[pf], ": ", Length[rows], " rows, ", Length[cols], " columns; support of the left eigenvector ", sup];
       If[p == 0, Print["no pivot without an eps pole"]; Exit[4]];
       okE = AllTrue[cols, Function[j, modP[Sum[If[KeyExistsQ[Nm, {i, j}], v[[i]] Nm[{i, j}], 0], {i, rows}] - Pp v[[j]], pf] === 0]];
       okR = AllTrue[Tuples[{rows, cols}], Function[ij, modP[Lookup[Nm, Key[ij], 0] - Lookup[Nm, Key[{ij[[1]], p}], 0] v[[ij[[2]]]], pf] === 0]];
       stamp["   pivot ", p, " (rank ", rk[[p]], "); left eigenvector with eigenvalue 1: ", okE, "; residue of rank 1: ", okR];
       If[! (okE && okR), Print["kind 1 hypothesis fails"]; Exit[4]];
       B = IdentityMatrix[n]; Binv = IdentityMatrix[n];
       Do[If[j == p, B[[p, p]] = pf; Binv[[p, p]] = 1/pf, B[[p, j]] = -v[[j]]; Binv[[p, j]] = v[[j]]/pf], {j, sup}];
       AB = A; Do[If[j == p, AB[[All, p]] = A[[All, p]] pf, AB[[All, j]] = A[[All, j]] - A[[All, p]] v[[j]]], {j, sup}];
       A = AB; A[[p]] = Table[(Sum[v[[i]] AB[[i, l]], {i, sup}] - D[B[[p, l]], s23])/pf, {l, n}];
       chg = Union[Flatten[Table[{i, j}, {i, n}, {j, sup}], 1], Table[{p, l}, {l, n}]];
       AppendTo[logs, {pf, 1, p, sup}]]];
     Do[A[[ij[[1]], ij[[2]]]] = Together[A[[ij[[1]], ij[[2]]]]], {ij, chg}];
     Btot = Btot . B; BinvTot = Binv . BinvTot;
     stamp["   after the step: entries with the factor ", Count[chg, ij_ /; pord[A[[ij[[1]], ij[[2]]]], pf] > 0], " of ", Length[chg],
      " changed; lowest eps power of the changed entries ", Min[ld /@ (A[[#[[1]], #[[2]]]] & /@ chg)]]], {it, 4}], {pf, pfs}];
Btot = Map[Together, Btot, {2}]; BinvTot = Map[Together, BinvTot, {2}];
left = confOf[A]; stamp["confluent factors left: ", InputForm[left], "; lowest eps power of the new frame matrix ", Min[ld /@ Flatten[A]]];
Binv0 = Together[BinvTot /. s23 -> 0];
R0 = Quiet[Together[Together[s23 A] /. s23 -> 0]];
Do[Module[{Blp = Together[Binv0 . cf["Bl"][lam]], J = cf["JlE"][lam], hol},
   hol = Union[Flatten[Together[R0 . Blp - Blp . J]]];
   stamp["class ", lam, ": lowest eps power of Bl ", Min[ld /@ Flatten[cf["Bl"][lam]]], ", of B(0)^-1 Bl ", Min[ld /@ Flatten[Blp]], "; holomorphy R Bl' = Bl' J: ", hol === {0}]], {lam, cf["lams"]}];
stamp["eigenvalues of the eps^0 residue at 0 (nonzero): ", Select[Chop[N[Eigenvalues[N[R0 /. eps -> 0, 40]], 10]], # =!= 0 &]];
Put[<|"A" -> A, "B" -> Btot, "Binv0" -> Binv0, "log" -> logs|>, kf["_g264.m"]];
stamp["done"];

(* one_loop_integrals_flavour_change.wls: One-loop integrals of q -> q', q -> qbar'. *)
(* one_loop_integrals_flavour_change = ct_input_one_loop_integrands_flavour_sums (2026-12-27): channels q -> q' (qp) and q -> qbar' (qpb), q' another flavour, at O(alphaS^3).  Labels: r = e_q'/e_q; in the one-loop
   and counterterm files cm1 = r and cm2 = r^2 (these channels have no other flavour sums), in the two-loop family sums ca = r. *)
(* ct_input_one_loop_integrands_flavour_sums (2026-12-19, notes 245(h)): the flavour-summed one-loop forward functions of the gluon-channel counterterms from the qq and qqbar
   diagrams, reweighted per chain type (x426, tag1.m):  "qall" = Sum_d omega(u -> d) (any detected quark or antiquark, out-line of qg),
   "allq" = Sum_c omega(c -> u) (any incoming quark or antiquark, in-line of gq).  Type "x": weight 1.  Type "pp" (separate lines), photons on the
   pi chain nPi = 2, 0, 1: qall Nf, 1+cm2, 1+cm1; allq 1+cm2, Nf, 1+cm1 (flavourWeight convention: 1 = u, cm1 = Sum_{q!=u} e_q/e_u, cm2 = Sum e_q^2/e_u^2).
   Same diagrams and family integrals as x210b, so the k1fc4 reductions are reused; output int1fc_q.m only.
   ct_input_one_loop_integrands_quark_channels (2026-12-14): x210_map1 restricted to the channels qq, qqbar, qg, gq (the counterterm of qq_UU and qqbar_UU needs no gg;
   gg alone took > 20 min in x210).  Outputs int1fc4.m and k1fc4/.  Former header: the one-loop (O(alpha_s^2)) forward integrand of every channel at FULL colour in
   cube families, for the counterterm of the O(alpha_s^3) sum beyond leading colour.
   (a) The loop of a one-loop forward diagram has external legs that are sums of q, p, -k (and -P, P = p+q-k), so its dual points
       are, after l1 -> sg l + X0, corners of the cube C = {a p + b q - c k; a,b,c in {0,1}}: every denominator is (l - X)^2, X in C.
   (b) A dependent corner set (five corners, or four in a plane) obeys sum a_i D_i = sum a_i X_i^2 =: c with sum a_i = 0,
       sum a_i X_i = 0, and c != 0 for generic kinematics: 1/prod D = sum_i (a_i/c)/prod_{j} D_j^(n_j - delta_ij), repeated.
   (c) An independent set goes to the family of its corners completed by the priority list {0, P, p, p+q, q-k, -k, q, p-k};
       (l^2, l.p, l.q, l.k) are linear in the four D_i of the family, so numerators become negative indices.
   input nnlo/raw1_<ch>_UU/d####.m (one_loop_integrand_per_diagram); output nnlo/int1fc.m = <|ch -> <|lab -> <|{F, idx} -> coefficient|>|>|> and the
   Kira directories nnlo/k1fc/C<F>/ (one per family; propagators k1 - X with p1 = p, p2 = q, p3 = k as in m23). *)
$HistoryLength = 0; t0 = AbsoluteTime[]; odir = "/path/to/workdir/detector_test/nnlo/";
stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
chs = {"qq", "qqbar"}; tags = Get[odir <> "tag1.m"];
wts[ch_, f_] := Module[{tg = tags[ch][Get[f]["Index"]]}, If[tg[[1]] =!= "pp", 0, Switch[tg[[2]], 2, 1, 1, cm1, 0, cm2]]];
labs = {"G", "PP"};
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
cube = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 1, 0}, {1, 0, -1}, {0, 1, -1}, {1, 1, -1}};   (* coefficients of (p, q, k) *)
cName = {"0", "p", "q", "-k", "p+q", "p-k", "q-k", "P"};
cIdx = AssociationThread[cube -> Range[8]];
sq[c_] := Expand[c . gram . c];
prio = {1, 8, 2, 5, 7, 4, 3, 6};
affDep[cs_] := NullSpace[Prepend[Transpose[cube[[cs]]], ConstantArray[1, Length[cs]]]];
(* (a): sign and shift with all corners in C; prefer maps that contain both cut corners 0 and P *)
mapDiag[vs_] := Module[{sols = {}},
   Do[With[{X0 = -sg c - vs[[1]]}, With[{X = (-sg (X0 + #)) & /@ vs}, If[AllTrue[X, KeyExistsQ[cIdx, #] &], AppendTo[sols, {sg, X0, cIdx /@ X}]]]],
    {sg, {1, -1}}, {c, cube}];
   If[sols === {}, $Failed, First[SortBy[sols, {-Boole[SubsetQ[#[[3]], {1, 8}]], Sort[DeleteDuplicates[#[[3]]]], -#[[1]]} &]]]];
(* (b) *)
pf[pw_Association] := Module[{cs = Keys[pw], ns, a, c},
   ns = affDep[cs];
   If[ns === {}, Return[{{pw, 1}}, Module]];
   a = First[ns]; c = Together[Sum[a[[i]] sq[cube[[cs[[i]]]]], {i, Length[cs]}]];
   If[c === 0, Throw[{"dependent corners with c = 0", cName[[cs]]}, "bad"]];
   Join @@ Table[If[a[[i]] == 0, {},
      With[{pw2 = DeleteCases[MapAt[# - 1 &, pw, Key[cs[[i]]]], 0]}, {#[[1]], Together[#[[2]] a[[i]]/c]} & /@ pf[pw2]]], {i, Length[cs]}]];
(* (c) *)
famOf[cs_] := Module[{f = Sort[cs]}, Do[If[Length[f] < 4 && ! MemberQ[f, k] && affDep[Append[f, k]] === {}, f = Sort[Append[f, k]]], {k, prio}]; f];
yOf[F_] := yOf[F] = Module[{M = Table[Join[{1}, -2 cube[[i]]], {i, F}], c0 = Table[sq[cube[[i]]], {i, F}]},
    Thread[{y1, y2, y3, y4} -> LinearSolve[M, Array[dd, 4] - c0]]];
proc[ch_, f_] := Catch[Module[{r = Get[f], vs, mp, sg, X0, cs, zsub, terms},
    If[! AssociationQ[r] || KeyExistsQ[r, "failed"], Throw[{"raw file failed", f}, "bad"]];
    If[! AllTrue[r["den"], Coefficient[#, l1] === 1 &], Throw[{"l1 coefficient", f}, "bad"]];
    vs = Function[m, Coefficient[m, #] & /@ {pi, qi, ki}] /@ r["den"];
    mp = mapDiag[vs]; If[mp === $Failed, Throw[{"no cube map", f, r["den"]}, "bad"]];
    {sg, X0, cs} = mp;
    zsub = {z[1] -> y1 + 2 sg X0 . {y2, y3, y4} + sq[X0], z[4] -> sg y2 + (X0 . gram)[[1]], z[5] -> sg y3 + (X0 . gram)[[2]],
      z[6] -> sg y4 + (X0 . gram)[[3]]};
    terms = pf[Counts[cs]];
    Join @@ Table[Module[{nl = Lookup[r["num"], lab, {}], poly},
       If[nl === {}, {},
        If[AnyTrue[nl[[All, 1]], #[[{2, 3, 7, 8, 9}]] =!= {0, 0, 0, 0, 0} &], Throw[{"l2 in a one-loop numerator", f}, "bad"]];
        poly = Total[MapIndexed[Function[{tm, k}, cfv[k[[1]]] Expand[Times @@ ((Array[z, 9] /. zsub)^tm[[1]])]], nl]];
        Join @@ Function[tm, Module[{F = famOf[Keys[tm[[1]]]], cr},
             cr = CoefficientRules[Expand[poly /. yOf[F]], Array[dd, 4]];
             Function[rule, {ch, lab, {F, Table[Lookup[tm[[1]], F[[j]], 0] - rule[[1, j]], {j, 4}]}} ->
                Together[r["tree"] tm[[2]] (rule[[2]] /. cfv[k_] :> nl[[k, 2]])]] /@ cr]] /@ terms]], {lab, labs}]], "bad"];
Print["channels: ", chs];
all = Flatten[Table[Module[{fs = FileNames["d*.m", odir <> "raw1_" <> ch <> "_UU"], res, bad},
     res = proc[ch, #] & /@ fs;
     bad = Select[res, ! ListQ[#] || (# =!= {} && Head[First[#]] =!= Rule) &];
     If[bad =!= {}, Print["FAIL ", ch, ": ", InputForm[Short[#, 4] & /@ Take[bad, UpTo[5]]]]; Exit[1]];
     res = MapThread[Function[{rl, w}, ({If[ch === "qq", "qp", "qpb"], #[[1, 2]], #[[1, 3]]} -> w #[[2]]) & /@ rl], {res, wts[ch, #] & /@ fs}];
     stamp[ch, ": ", Length[fs], " diagrams, ", Total[Length /@ res], " family terms"]; res], {ch, chs}], 2];
tot = Map[Together[Total[#[[All, 2]]]] &, GroupBy[all, {#[[1, 1]] &, #[[1, 2]] &, #[[1, 3]] &}], {3}];
tot = Map[DeleteCases[#, 0] &, tot, {2}];
stamp["summed per channel, projection and family integral"];
Put[tot, odir <> "int1fc_qo.m"];
fams = Union[Flatten[Table[Keys[tot[ch][lab]][[All, 1]], {ch, Keys[tot]}, {lab, Keys[tot[ch]]}], 2]];
Print["families: ", Length[fams], ": ", StringRiffle[("{" <> StringRiffle[cName[[#]], ","] <> "}") & /@ fams, " "]];
Print["integrals per channel/projection: ", Map[Length, tot, {2}]];
(* Kira: the k1fc4 reductions of x211c are reused (x212q) *)
stamp["done"];

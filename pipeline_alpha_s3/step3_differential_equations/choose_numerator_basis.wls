(* x195_nbasis (2026-12-14, notes item 236): numerator masters in place of the dotted masters that carry moving apparent points.
   The raw slice system of the discontinuity subsystem (Kfam/<fam>_sl_disc.m, d/ds23 M = B M) has denominator factors that depend on
   eps and s23; they are apparent points that move with eps.  Those with an eps = 0 root in [0, 1/2) are attached to one dotted master
   each (scratch movsec2.py).  Candidates (nbgen2.py: the same sector with ISP monomials of degree 1 and 2, kf/<fam>/nb.eqns, nb_map.m)
   are reduced to the old masters by run_ratracer_numerator_basis.sh (kf/<fam>/K_nb_sl.txt).  For one dotted master at position p and a candidate with
   coefficient row a (current basis):  A = 1 + e_p (a - e_p),  B' = (A B + A') A^-1,  A^-1 = 1 - e_p (a - e_p)/a_p,
     rows i != p:  B'_i = B_i - (B_ip/a_p)(a - e_p);   row p:  r = a.B + a',  B'_p = r - (r_p/a_p)(a - e_p).
   Masters outside the subsystem are dropped from a (the discontinuity vanishes on them).  Choice per dotted master, in turn:
   fewest near factors (eps = 0 root in [0, 1/2)) in the whole matrix, then fewest mixed factors.  Output Kfam/<fam>_sl_nb.m.
   usage: choose_numerator_basis.wls <fam> *)
$HistoryLength = 0; t0 = AbsoluteTime[]; stamp[x__] := Print[x, "  [", Round[AbsoluteTime[] - t0], " s]"];
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; k = odir <> "kf/" <> fam <> "/";
dd = Get[odir <> "Kfam/" <> fam <> "_sl_disc.m"]; B = Together[dd["B"]]; ms = dd["Masters"]; n = Length[ms];
pos = Association[Thread[(List @@@ ms) -> Range[n]]];
nbmap = Get[k <> "nb_map.m"];
Clear[CO]; ToExpression[Import[k <> "K_nb_sl.txt", "Text"]];
dv = Cases[DownValues[CO], HoldPattern[Verbatim[HoldPattern][CO[NB[p__Integer], m_]] :> v_] :> {FromDigits[{p}], List @@ m, v}];
glob = List @@@ Get[odir <> "Kfam/" <> fam <> "_sl.m"]["Masters"];
extra = Complement[Union[dv[[All, 2]]], glob];
If[extra =!= {}, Print["candidates not reduced to the masters (seeds): ", Length[extra], " ", InputForm[Take[extra, UpTo[4]]]]];
rowOf[c_] := Module[{v = ConstantArray[0, n]}, Do[If[KeyExistsQ[pos, x[[2]]], v[[pos[x[[2]]]]] += Together[x[[3]] /. d -> 4 - 2 eps]], {x, Select[dv, #[[1]] == c &]}]; v];
stamp[fam, ": ", n, " masters, ", Length[nbmap], " candidates, reduced entries ", Length[dv]];
mixedF[x_] := If[x === 0, {}, Select[FactorList[Denominator[Together[x]]][[All, 1]], ! FreeQ[#, eps] && ! FreeQ[#, s23] &]];
nearQ[f_] := With[{p0 = Expand[f /. eps -> 0]}, If[FreeQ[p0, s23], False, AnyTrue[s23 /. NSolve[p0 == 0, s23, Reals], -10^-9 <= # < 1/2 &]]];
fset = Map[mixedF, B, {2}];
census[fs_] := With[{u = Union[Flatten[fs]]}, {Select[u, nearQ], u}];
{near0, mix0} = census[fset];
stamp["before: near factors ", Length[near0], " ", InputForm[near0], "; mixed factors ", Length[mix0]];
Ainv = IdentityMatrix[n]; Acum = IdentityMatrix[n]; choice = {};
apply[a_, p_] := Module[{w = a - UnitVector[n, p], ap = a[[p]], Bn, r, cols},
   Bn = B; cols = Flatten[Position[w, x_ /; x =!= 0, {1}, Heads -> False]];
   Do[If[B[[i, p]] =!= 0, Bn[[i, cols]] = Together[B[[i, cols]] - (B[[i, p]]/ap) w[[cols]]]], {i, n}];
   r = Together[a . B + D[a, s23]]; Bn[[p]] = Together[r - (r[[p]]/ap) w]; Bn];
Do[Module[{dm = blk[[1]], p, cands, best = None, sc, Bc, fs, cen, a},
   p = pos[dm]; cands = Select[nbmap, #[[2]] === dm &];
   Do[a = Together[rowOf[c[[1]]] . Ainv];
    If[a[[p]] === 0, Print["   candidate ", c[[3]], ": no component on the dotted master"]; Continue[]];
    Bc = apply[a, p]; fs = fset;
    Do[If[Bc[[i, j]] =!= B[[i, j]], fs[[i, j]] = mixedF[Bc[[i, j]]]], {i, n}, {j, n}];
    cen = census[fs]; sc = {Length[cen[[1]]], Length[cen[[2]]], Total[Abs[Select[c[[3]], Negative]]]};
    Print["   dotted ", dm, " <- ", c[[3]], ": near ", sc[[1]], ", mixed ", sc[[2]]];
    If[best === None || OrderedQ[{sc, best[[1]]}] && sc =!= best[[1]], best = {sc, c, a, Bc, fs}], {c, cands}];
   If[best === None, Print["no usable candidate for ", dm]; Continue[]];
   AppendTo[choice, {dm, best[[2, 3]], best[[1]]}];
   B = best[[4]]; fset = best[[5]];
   With[{w = best[[3]] - UnitVector[n, p], ap = best[[3, p]]},
    Acum[[p]] = Together[best[[3]] . Acum]; Ainv = Together[Ainv - Outer[Times, Ainv[[All, p]], w/ap]]];
   stamp["chosen for ", dm, ": ", best[[2, 3]], " (near, mixed) = ", Most[best[[1]]]]], {blk, Union[nbmap[[All, {2}]]]}];
{near1, mix1} = census[fset];
stamp["after: near factors ", Length[near1], " ", InputForm[near1], "; mixed factors ", Length[mix1], " ", InputForm[mix1]];
If[Union[Flatten[Together[Acum . Ainv - IdentityMatrix[n]]]] =!= {0}, Print["CHECK FAILED: Acum.Ainv != 1"]];
Put[<|"choice" -> choice, "A" -> Acum, "Ainv" -> Ainv, "B" -> B, "near" -> near1, "mixed" -> mix1, "nearBefore" -> near0|>, odir <> "Kfam/" <> fam <> "_sl_nb.m"];
stamp["done"];

(* s06 analysis: what are a family's square-root radicands kinematically, and how do they look in the SIDIS variables?
   Kinematics as in the Kira configuration (Q2 = 1): p^2 = k1^2 = 0, q^2 = -Q2, p.q = (Q2+s)/2, k1.q = -(Q2+t)/2,
   p.k1 = (Q2+s+t-w)/2. Momenta are coefficient vectors c in the basis (p, q, k1), a.b = a.G0.b.
   (1) Gram determinants of every pair of momenta c1.(p,q,k1), c2.(p,q,k1) with coefficients in {-1,0,1}, and G(p,q,k1);
       for each radicand the Gram determinants it equals up to a rational square factor and sign.
   (2) The radicands in the SIDIS variables xh = Q2/(2 p.q), zh = p.k1/p.q and qT2 = -G(p,k1,q)/G(p,k1) (transverse
       momentum squared of q with respect to p and k1), with factorizations and degrees.
   Run: ROOTS=<file with a list> math -script common/s06_kinematics_roots.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
rads = Get[Environment["ROOTS"]]; {s, t, w} = Symbol /@ {"s", "t", "w"};
G0 = {{0, (1 + s)/2, (1 + s + t - w)/2}, {(1 + s)/2, -1, -(1 + t)/2}, {(1 + s + t - w)/2, -(1 + t)/2, 0}};   (* p, q, k1 *)
dot[a_, b_] := a . G0 . b;
gram[cs_] := Factor[Det[Outer[dot, cs, cs, 1]]];
label[c_] := c . {"p", "q", "k1"};
vecs = DeleteDuplicates[DeleteCases[Tuples[{-1, 0, 1}, 3], {0, 0, 0}], #1 === -#2 &];
grams = Select[Join[Flatten[Table[{label /@ {a, b}, gram[{a, b}]}, {a, vecs}, {b, vecs}], 1],
     {{label /@ IdentityMatrix[3], gram[IdentityMatrix[3]]}}], !NumericQ[#[[2]]] &];
grams = DeleteDuplicatesBy[grams, Last];
pr["TOOL distinct non-constant Gram determinants (pairs and p,q,k1): ", Length[grams]];
squareRatioQ[a_, b_] := With[{r = Factor[a/b]}, AllTrue[Join[FactorList[Numerator[r]], FactorList[Denominator[r]]], NumericQ[#[[1]]] || EvenQ[#[[2]]] &]];
Do[With[{m = Select[grams, squareRatioQ[r, #[[2]]] || squareRatioQ[r, -#[[2]]] &]},
    pr["TOOL radicand ", InputForm[r], "\n     equals (up to a square and sign) the Gram determinant of: ", If[m === {}, "none", InputForm[m[[All, 1]]]]]],
  {r, rads}];
xh = Factor[1/(2 dot[{1, 0, 0}, {0, 1, 0}])]; zh = Factor[dot[{0, 0, 1}, {1, 0, 0}]/dot[{1, 0, 0}, {0, 1, 0}]];
qT2 = Factor[-gram[IdentityMatrix[3][[{1, 3, 2}]]]/gram[{{1, 0, 0}, {0, 0, 1}}]];
pr["TOOL xh = ", InputForm[xh], "; zh = ", InputForm[zh], "; qT2 = ", InputForm[qT2]];
sol = Solve[{X == xh, Z == zh, QT == qT2}, {s, t, w}];
pr["TOOL s, t, w in (X, Z, QT): ", InputForm[sol]];
If[sol =!= {}, Do[With[{rn = Factor[Together[r /. First[sol]]]},
     pr["TOOL radicand ", InputForm[r], "\n     in (X, Z, QT) = ", InputForm[rn], "   degrees in X, Z, QT: ",
       Exponent[Numerator[rn], #] & /@ {X, Z, QT}]], {r, rads}]];
pr["DONE kinematics roots"];

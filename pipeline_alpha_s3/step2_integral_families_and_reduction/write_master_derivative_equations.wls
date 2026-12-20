(* x90_der_family (2026-12-06, item 161): step 1 of item 74 for one family: d/ds23 of every master of Kfam/<fam>.m as an equation
   DER[i] = Sum c F[a] for the same Ratracer system (kf/<fam>/input_kira).  Externals e = (p, q, k), Gram G (as x84); the operator
   O = Sum_ij X_ij e_i . d/de_j with X^T G + G X = dG/ds23 (only p.k = (Q2+s-s23+t)/2 moves; 6 equations, 9 unknowns, free ones 0)
   acts on D_m = (a l1 + b l2 - c.e)^2 as O D_m = -2 (a l1 + b l2 - c.e).((X c).e), affine in z = (l1^2, l1.l2, l2^2, l1.e, l2.e),
   z affine in the family propagators (inverse 9x9 form, as x84).  So d/ds23 F[a] = Sum_m (-a_m) [Sum_n g_mn F[a + e_m - e_n] + g_m0 F[a + e_m]].
   Q2 = 1.  Integrals of trivial sectors dropped (scaleless).  Check: O on G reproduces dG/ds23; the derivative of a product of
   propagators at a random point equals the finite difference of the O-flow (not needed: O is linear and exact by construction).
   usage: write_master_derivative_equations.wls <fam>  -> kf/<fam>/der.eqns, der_map.m *)
odir = "/u/scratch/r/rushil/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; k = odir <> "kf/" <> fam <> "/";
fl = Get[odir <> "allch_e/families.m"][fam];
masters = List @@@ Get[odir <> "Kfam/" <> fam <> (Environment["RAT_SUF"] /. $Failed -> "") <> ".m"]["Masters"];
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
X = Array[xx, {3, 3}];
eqs = Flatten[Table[(Transpose[X] . gram + gram . X - D[gram, s23])[[i, j]], {i, 3}, {j, i, 3}]];
sol = Solve[Thread[eqs == 0], Flatten[X]];
If[sol === {}, Print["no operator"]; Exit[1]];
Xs = Together[X /. First[sol] /. xx[_, _] -> 0];
If[Together[Transpose[Xs] . gram + gram . Xs - D[gram, s23]] =!= ConstantArray[0, {3, 3}], Print["operator check failed"]; Exit[1]];
Print[fam, ": operator X = ", InputForm[Xs]];
zpart[{{a_, b_}, c_}] := Join[{a^2, 2 a b, b^2}, -2 a c, -2 b c];
cst[{_, c_}] := c . gram . c;
form = Append[zpart[#], cst[#]] & /@ fl;
inv = Inverse[form[[All, ;; 9]]];
zF = inv . (Array[fF, 9] - form[[All, 10]]);               (* z_i in terms of the propagators fF_n *)
zv = Array[z, 9];
(* O D_m, affine in z, then in the propagators: {g_m1..g_m9, g_m0} *)
oD = Table[Module[{a = fl[[m, 1, 1]], b = fl[[m, 1, 2]], c = fl[[m, 2]], w, ex},
    w = Xs . c;
    ex = -2 (a w . zv[[4 ;; 6]] + b w . zv[[7 ;; 9]] - c . gram . w);
    ex = Expand[ex /. Thread[zv -> zF]];
    Append[Table[Together[Coefficient[ex, fF[n]]], {n, 9}], Together[ex /. fF[_] -> 0]]], {m, 9}];
nts = ToExpression[First[StringSplit[#]]] & /@ Select[StringSplit[Import[k <> "sectormappings/" <> fam <> "/nonTrivialSector", "Text"], "\n"], StringLength[StringTrim[#]] > 0 &];
secid[a_] := Total[2^(Flatten[Position[a, _?Positive, {1}]] - 1)];
live[a_] := MemberQ[nts, secid[a]];
deriv[a_] := Module[{acc = <||>, add},
   add[idx_, c_] := If[c =!= 0, acc[idx] = Lookup[acc, Key[idx], 0] + c];
   Do[If[a[[m]] != 0,
     Do[add[a + UnitVector[9, m] - UnitVector[9, n], -a[[m]] oD[[m, n]]], {n, 9}];
     add[a + UnitVector[9, m], -a[[m]] oD[[m, 10]]]], {m, 9}];
   DeleteCases[{#[[1]], Together[#[[2]] /. Q2 -> 1]} & /@ Normal[acc] /. Rule -> List, {_, 0}]];
str[a_] := fam <> "[" <> StringRiffle[ToString /@ a, ","] <> "]";
cstr[c_] := StringReplace[ToString[c, InputForm, PageWidth -> Infinity], {" " -> "", "\n" -> ""}];
okQ[c_] := Complement[Union[Cases[c, _Symbol, {0, Infinity}]], {s, t, s23}] === {};
blocks = Table[Module[{tm = Select[deriv[masters[[i]]], live[#[[1]]] &]},
    If[! AllTrue[tm[[All, 2]], okQ], Print["unexpected symbol"]; Exit[1]];
    StringRiffle[Prepend[(str[#[[1]]] <> "*(" <> cstr[#[[2]]] <> ")") & /@ tm, "DER[" <> StringRiffle[ToString /@ IntegerDigits[i, 10, 3], ","] <> "]*(-1)"], "\n"]], {i, Length[masters]}];
Export[k <> "der.eqns", StringRiffle[blocks, "\n\n"] <> "\n\n", "Text"];
Put[masters, k <> "der_map.m"];
Print["DER equations ", Length[blocks], " for the masters ", Length[masters], "; max index sum ", Max[Total[Select[#, Positive]] & /@ Cases[deriv /@ masters, {i : {__Integer}, _} :> i, {2}]]];

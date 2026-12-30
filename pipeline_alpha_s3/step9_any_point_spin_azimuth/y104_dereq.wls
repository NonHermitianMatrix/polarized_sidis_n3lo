(* y104_dereq.wls (2026-12-25): derivatives of ONE integral of a family with respect to s23, t and s (at fixed other two), written as
   AMP equations for the system with a pair cut (y103_cutrows.sh):  AMP[0,0,1] = d/ds23, AMP[0,0,2] = d/dt, AMP[0,0,3] = d/ds.
   Operator as in x168_der_var.wls (X^T G + G X = dG/dvar on the external momenta).  Terms without the two cut lines (they vanish on
   the cut) and terms in trivial sectors are dropped.
   usage: y104_dereq.wls <fam> <tag> <indices, e.g. 1,1,1,1,1,1,1,1,1> <cut line> <cut line>   -> kf/<fam>_<tag>/{extra.eqns, amp_map.m} *)
odir = "/path/to/workdir/detector_test/nnlo/";
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1]; fam = args[[1]]; tagD = args[[2]];
target = ToExpression["{" <> args[[3]] <> "}"]; cutL = ToExpression /@ args[[4 ;; 5]];
kdir = odir <> "kf/" <> fam <> "_" <> tagD <> "/"; If[! DirectoryQ[kdir], CreateDirectory[kdir]];
base = SelectFirst[{fam, fam <> "_g1", fam <> "_g2"}, DirectoryQ[odir <> "kf/" <> # <> "/sectormappings"] &, None];
If[base === None, Print["no sector files of the family"]; Exit[1]];
fl = Get[odir <> "allch_e/families.m"][fam];
gram = {{0, (Q2 + s)/2, (Q2 + s - s23 + t)/2}, {(Q2 + s)/2, -Q2, -(Q2 + t)/2}, {(Q2 + s - s23 + t)/2, -(Q2 + t)/2, 0}};
zpart[{{a_, b_}, c_}] := Join[{a^2, 2 a b, b^2}, -2 a c, -2 b c];
cst[{_, c_}] := c . gram . c;
form = Append[zpart[#], cst[#]] & /@ fl;
inv = Inverse[form[[All, ;; 9]]];
zF = inv . (Array[fF, 9] - form[[All, 10]]);
zv = Array[zz, 9];
nts = ToExpression[First[StringSplit[#]]] & /@ Select[StringSplit[Import[odir <> "kf/" <> base <> "/sectormappings/" <> fam <> "/nonTrivialSector", "Text"], "\n"], StringLength[StringTrim[#]] > 0 &];
secid[a_] := Total[2^(Flatten[Position[a, _?Positive, {1}]] - 1)];
live[a_] := MemberQ[nts, secid[a]] && AllTrue[cutL, a[[#]] > 0 &];
str[a_] := fam <> "[" <> StringRiffle[ToString /@ a, ","] <> "]";
cstr[c_] := StringReplace[ToString[c, InputForm, PageWidth -> Infinity], {" " -> "", "\n" -> ""}];
okQ[c_] := Complement[Union[Cases[c, _Symbol, {0, Infinity}]], {s, t, s23}] === {};
blockOf[dvar_, lab_] := Module[{X = Array[xx, {3, 3}], eqs, sol, Xs, oD, acc = <||>, add, tm},
   eqs = Flatten[Table[(Transpose[X] . gram + gram . X - D[gram, dvar])[[i, j]], {i, 3}, {j, i, 3}]];
   sol = Solve[Thread[eqs == 0], Flatten[X]];
   If[sol === {}, Print["no operator for ", dvar]; Exit[1]];
   Xs = Together[X /. First[sol] /. xx[_, _] -> 0];
   If[Together[Transpose[Xs] . gram + gram . Xs - D[gram, dvar]] =!= ConstantArray[0, {3, 3}], Print["operator check failed"]; Exit[1]];
   oD = Table[Module[{a = fl[[m, 1, 1]], b = fl[[m, 1, 2]], c = fl[[m, 2]], w, ex},
      w = Xs . c;
      ex = -2 (a w . zv[[4 ;; 6]] + b w . zv[[7 ;; 9]] - c . gram . w);
      ex = Expand[ex /. Thread[zv -> zF]];
      Append[Table[Together[Coefficient[ex, fF[n]]], {n, 9}], Together[ex /. fF[_] -> 0]]], {m, 9}];
   add[idx_, c_] := If[c =!= 0, acc[idx] = Lookup[acc, Key[idx], 0] + c];
   Do[If[target[[m]] != 0,
     Do[add[target + UnitVector[9, m] - UnitVector[9, n], -target[[m]] oD[[m, n]]], {n, 9}];
     add[target + UnitVector[9, m], -target[[m]] oD[[m, 10]]]], {m, 9}];
   tm = DeleteCases[{#[[1]], Together[#[[2]] /. Q2 -> 1]} & /@ (Normal[acc] /. Rule -> List), {_, 0}];
   Print["d/d", dvar, ": terms ", Length[tm], ", kept (cut lines present, non-trivial sector) ", Count[tm, _?(live[#[[1]]] &)]];
   tm = Select[tm, live[#[[1]]] &];
   If[! AllTrue[tm[[All, 2]], okQ], Print["unexpected symbol"]; Exit[1]];
   StringRiffle[Prepend[(str[#[[1]]] <> "*(" <> cstr[#[[2]]] <> ")") & /@ tm, "AMP[0,0," <> ToString[lab] <> "]*(-1)"], "\n"]];
blocks = MapIndexed[blockOf[#1, #2[[1]]] &, {s23, t, s}];
Export[kdir <> "extra.eqns", StringRiffle[blocks, "\n\n"] <> "\n\n", "Text"];
Put[{{"der", "s23", target}, {"der", "t", target}, {"der", "s", target}}, kdir <> "amp_map.m"];
Print["written ", kdir, "extra.eqns"];

(* n02_decompose (2026-12-04): write every S05 real response entry as  Sum_m c_m(s,t,Q,s23,D,SUNN,transverseK) * M_m,
   M_m = a12^a u3^b i1^c1 ... i6^c6 with the six inverse denominators
   i1 = 1/a12 (2k1.k2), i2 = 1/(s-s23-a12) (2k1.k3), i3 = 1/(-u3) (2p.k3), i4 = 1/(s23-t+u3) (2p.k2),
   i5 = 1/(Q^2+s+u3-a12) (-(q-k3)^2), i6 = 1/(a12+Q^2+t-u3) (-(q-k2)^2).
   Usage: WolframKernel -script step1_decompose_real_integrands.wls <channel> <sector> *)
$HistoryLength = 0;
PrependTo[$Path, "/u/home/r/rushil/.Mathematica/Applications"]; $FeynCalcStartupMessages = False; Get["FeynCalc`"];
args = Drop[$CommandLine, First[FirstPosition[$CommandLine, "-script"]] + 1];
{ch, sec} = args[[1 ;; 2]]; sel = If[Length[args] >= 4, ToExpression /@ args[[3 ;;]], None];   (* optional: one entry, {a, j} (i = j) or {a, j, i} *)
base = "/u/scratch/r/rushil/sidis_full/polarized_SIDIS/" <> ch <> "/";
s05 = Get[base <> "s05_result/s05_result.wl"];
resp = s05["Sectors"][sec]["Response"];
outdir = "/u/scratch/r/rushil/detector_test/nlo2/dec/" <> ch <> "_" <> sec <> "/";
If[! DirectoryQ[outdir], CreateDirectory[outdir, CreateIntermediateDirectories -> True]];
vars = {a12, u3, i1, i2, i3, i4, i5, i6};
neg = _Integer?Negative;
rep = {Power[a12, n : neg] :> i1^(-n),
   Power[-a12 + s - s23, n : neg] :> i2^(-n), Power[a12 - s + s23, n : neg] :> (-1)^n i2^(-n),
   Power[u3, n : neg] :> (-1)^n i3^(-n),
   Power[s23 - t + u3, n : neg] :> i4^(-n), Power[-s23 + t - u3, n : neg] :> (-1)^n i4^(-n),
   Power[-a12 + Q^2 + s + u3, n : neg] :> i5^(-n), Power[a12 - Q^2 - s - u3, n : neg] :> (-1)^n i5^(-n),
   Power[a12 + Q^2 + t - u3, n : neg] :> i6^(-n)};
back = {i1 -> 1/a12, i2 -> 1/(s - s23 - a12), i3 -> -1/u3, i4 -> 1/(s23 - t + u3), i5 -> 1/(Q^2 + s + u3 - a12), i6 -> 1/(a12 + Q^2 + t - u3)};
pt = {Q -> 13/11, s -> 7/3, t -> -5/3, s23 -> 2/7, a12 -> 3/13, u3 -> -5/17, D -> 37/9, SUNN -> 3, chargeRatio -> 3/7, transverseK -> 5/19, eq -> 7/11, eqp -> 3/5};
varQ[f_] := MatchQ[f, (v_Symbol /; MemberQ[vars, v]) | Power[v_Symbol /; MemberQ[vars, v], _Integer?Positive]];
census = {};
Do[Module[{file, e, col, terms, rules, ok, t0 = AbsoluteTime[]},
   file = outdir <> "e_" <> ToString[a] <> "_" <> ToString[j] <> "_" <> ToString[i] <> ".m";
   If[resp[[a, j, i]] =!= 0,
    If[FileExistsQ[file], rules = Get[file],
     e = resp[[a, j, i]] /. rep;
     If[! FreeQ[e, Power[b_, neg] /; ! FreeQ[b, a12 | u3]], Print["FAIL unmatched denominator ", {a, j, i}]; Quit[1]];
     col = Expand[e, Alternatives @@ vars];
     terms = If[Head[col] === Plus, List @@ col, {col}];
     rules = Map[Function[term, Module[{fs = If[Head[term] === Times, List @@ term, {term}], mono},
          mono = Select[fs, ! FreeQ[#, Alternatives @@ vars] &];
          If[! AllTrue[mono, varQ], Print["FAIL nonmonomial factor ", {a, j, i}, " ", Short[mono, 3]]; Quit[1]];
          {Times @@ mono, Times @@ Select[fs, FreeQ[#, Alternatives @@ vars] &]}]], terms];
     rules = Association[(#[[1, 1]] -> Total[#[[All, 2]]]) & /@ GatherBy[rules, First]];
     ok = (Total[KeyValueMap[#1 #2 &, rules]] /. back /. pt) === (resp[[a, j, i]] /. pt);
     If[! NumericQ[resp[[a, j, i]] /. pt], Print["FAIL symbols left at the comparison point: ", Union[Cases[resp[[a, j, i]] /. pt, _Symbol?(! NumericQ[#] &), {-1}]]]; Quit[1]];
     If[! ok, Print["FAIL point comparison ", {a, j, i}]; Quit[1]];
     Put[rules, file]];
    AppendTo[census, Keys[rules]];
    Print["entry ", {a, j, i}, " monomials ", Length[rules], " leaves ", LeafCount[rules], " seconds ", Round[AbsoluteTime[] - t0]]]],
  {a, If[sel === None, Range[9], {sel[[1]]}]}, {j, If[sel === None, Range[4], {sel[[2]]}]}, {i, If[sel === None, Range[4], {If[Length[sel] == 3, sel[[3]], j]}]}];
all = Union[Flatten[census]];
Print["SECTOR ", sec, " distinct monomials ", Length[all]];
Print["denominator patterns (exponents of i1..i6) -> max numerator degrees {a12,u3} and count:"];
Do[Print["  ", g[[1, 1]], "  ", {Max[g[[All, 2, 1]]], Max[g[[All, 2, 2]]]}, "  ", Length[g]],
  {g, GatherBy[{Exponent[#, {i1, i2, i3, i4, i5, i6}], Exponent[#, {a12, u3}]} & /@ all, First]}];
Put[all, outdir <> If[sel === None, "monomials.m", "monomials_" <> StringRiffle[ToString /@ sel, "_"] <> ".m"]];
Print["DONE"];

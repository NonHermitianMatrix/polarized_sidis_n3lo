(* s06 step 5a (boundary values, decision D21): numerical values of the Kira masters of family FAMILY at one physical point,
   computed by AMFlow 2.0 (auxiliary mass flow; phase-space integrals via "Cut", arXiv:2009.07987) with Kira as reducer.
   Point: SIDIS variables X = x^ = 1/(1+s), Z = z^ = (1+s+t-w)/(1+s), QT = q_T^2 = -(s t + w)/(1+s+t-w) (Q^2 = 1; relations from
   s06_kinematics_roots.wls), inverted by Solve here and checked: 0 < X, Z < 1, QT > 0, w > 0.
   Family: propagators, cut lines and scalar products read from the s05 Kira config (integralfamilies.yaml, kinematics.yaml).
   Run: FAMILY=<family> AMF_PREC=<digits> AMF_EPSORDER=<n> (AMFlow: results up to eps^(n - 2*loops)) AMF_X=1/3 AMF_Z=1/2 AMF_QT=1/4 math -script common/s06_boundary_amflow.wls
   Output: s06_result/fam/<family>/boundary_amflow.m (or AMF_OUT) <|"point", "masters", "values" (j[...] -> eps series), "prec", "epsorder"|> *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
T = "/u/home/r/rushil/polarized_sidis_n3lo"; W = "/u/scratch/r/rushil/polarized_sidis_n3lo_work";
fam = Environment["FAMILY"]; env[k_, d_] := If[StringQ[Environment[k]], ToExpression[Environment[k]], d];
prec = env["AMF_PREC", 30]; epsorder = env["AMF_EPSORDER", 4];
out = FileNameJoin[{T, "common/s06_result/fam", fam}];
dm = Get[FileNameJoin[{out, "de_matrix.m"}]];
{s, t, w} = ToExpression[{"s", "t", "w"}];
(* kinematic point *)
{X0, Z0, QT0} = {env["AMF_X", 1/3], env["AMF_Z", 1/2], env["AMF_QT", 1/4]};
sol = Solve[{X0 == 1/(1 + s), Z0 == (1 + s + t - w)/(1 + s), QT0 == -(s t + w)/(1 + s + t - w)}, {s, t, w}];
gate["point_unique", Length[sol] == 1]; pt = First[sol];
gate["point_physical", 0 < X0 < 1 && 0 < Z0 < 1 && QT0 > 0 && (w /. pt) > 0];
pr["TOOL point ", InputForm[pt]];
(* family from the Kira config *)
kd = First[Select[FileNames[FileNameJoin[{W, "s05_kira", "*", fam}]], DirectoryQ]];
yaml = Import[FileNameJoin[{kd, "config/integralfamilies.yaml"}], "Text"];
props = StringCases[yaml, RegularExpression["- \\[ \"([^\"]+)\", 0\\]|bilinear: \\[ \\[ \"(\\w+)\", \"(\\w+)\"\\], 0\\]"] :> {"$1", "$2", "$3"}];
props = If[#[[1]] =!= "", ToExpression[#[[1]]]^2, ToExpression[#[[2]]] ToExpression[#[[3]]]] & /@ props;
loops = ToExpression /@ StringSplit[First[StringCases[yaml, RegularExpression["loop_momenta: \\[([^\\]]+)\\]"] :> "$1"]], ", "];
cutL = ToExpression["{" <> First[StringCases[yaml, RegularExpression["cut_propagators: \\[([^\\]]+)\\]"] :> "$1"]] <> "}"];
{p, q, k1} = ToExpression[{"p", "q", "k1"}];
spRules = {p^2 -> 0, k1^2 -> 0, q^2 -> -1, p q -> (1 + s)/2, k1 q -> (-1 - t)/2, k1 p -> (1 + s + t - w)/2};
pr["TOOL family ", fam, ": loops ", loops, ", ", Length[props], " propagators ", InputForm[Expand[props]], ", cut ", cutL];
gate["propagators_read", Length[props] == Length[First[dm["masters"]][[2]]]];
(* AMFlow *)
Get[FileNameJoin[{T, ".tools/wolfram_userbase/Applications/amflow/AMFlow.m"}]];
SetReductionOptions["IBPReducer" -> "Kira"];
$KiraExecutable = FileNameJoin[{T, ".tools/bin/kira"}]; $FermatExecutable = FileNameJoin[{T, ".tools/Ferl7/fer64"}];
SetAMFOptions["DESolver" -> "MMA", "CacheName" -> "s06_result/fam/" <> fam <> "/amflow_cache"];
famSym = Symbol[fam];
AMFlowInfo["Family"] = famSym; AMFlowInfo["Loop"] = loops; AMFlowInfo["Leg"] = {p, q, k1}; AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = spRules; AMFlowInfo["Propagator"] = Expand[props];
AMFlowInfo["Numeric"] = pt; AMFlowInfo["NThread"] = env["NSLOTS", 4];
AMFlowInfo["Prescription"] = ConstantArray[0, Length[loops]];
AMFlowInfo["Cut"] = Table[Boole[MemberQ[cutL, i]], {i, Length[props]}];
masters = j[famSym, Sequence @@ #[[2]]] & /@ dm["masters"];
pr["TOOL ", Length[masters], " masters, precision ", prec, ", eps order ", epsorder];
t0 = AbsoluteTime[];
vals = SolveIntegrals[masters, prec, epsorder];
pr["TOOL AMFlow done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];
(* AMFlow returns the results of each internal part, so a master can appear twice: every master needs a value, duplicates
   must agree to the requested precision; the result is then one rule per master *)
gate["duplicates_agree", ListQ[vals] && AllTrue[GatherBy[vals, First], Length[#] == 1 || AllTrue[Rest[#], Function[r,
     Abs[Normal[r[[2]] - #[[1, 2]]] /. eps -> 1/3] < 10^(5 - prec)]] &]];
vals = If[ListQ[vals], First /@ GatherBy[vals, First], vals];
(* AMFlow may also return auxiliary integrals of its own systems (rr102PFR37C: j[..,-1,1,1,1,1,0,1,0,0]): keep the masters *)
vals = If[ListQ[vals], Select[vals, MemberQ[masters, #[[1]]] &], vals];
gate["all_masters_evaluated", ListQ[vals] && Sort[vals[[All, 1]]] === Sort[masters] && FreeQ[vals[[All, 2]], j | $Failed | Indeterminate | ComplexInfinity]];
Do[pr["  ", InputForm[r[[1]]], " = ", InputForm[N[r[[2]], 12]]], {r, If[ListQ[vals], vals, {}]}];
Put[<|"family" -> fam, "point" -> pt, "pointSIDIS" -> {X0, Z0, QT0}, "masters" -> dm["masters"], "values" -> vals, "prec" -> prec,
    "epsorder" -> epsorder, "seconds" -> AbsoluteTime[] - t0, "Gates" -> gates|>, FileNameJoin[{out, If[StringQ[Environment["AMF_OUT"]], Environment["AMF_OUT"], "boundary_amflow.m"]}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE boundary amflow"];

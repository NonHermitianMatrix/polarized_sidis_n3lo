(* s06 step 2j (diagnostic, R36): CANONICA TransformDiagonalBlock on one diagonal block (sector SGE_TASK_ID of 20) of
   the rr129 system in the rationalizing variables y1..y3, at full verbosity, timed, with CheckEpsForm.
   Shows which sectors CANONICA handles quickly and which one the full recursion (s06_canonica.wls) spends its time on. *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
out = "/u/home/r/rushil/polarized_sidis_n3lo/common/s06_result";
Get["/u/home/r/rushil/polarized_sidis_n3lo/.tools/CANONICA/src/CANONICA.m"];
dm = Get[FileNameJoin[{out, "de_matrix_ffb.m"}]]; A = dm["A"]; vars = dm["vars"];
par = First[Get[FileNameJoin[{out, "roots.m"}]]["parametrizations"][[1, 2]]] /. t[i_Integer] :> Symbol["y" <> ToString[i]];
yv = {y1, y2, y3};
Ay = Table[Map[Together, Sum[(A[[i]] /. par) D[vars[[i]] /. par, yv[[j]]], {i, 3}], {2}] /. ep -> eps, {j, 3}];
sb = SectorBoundariesFromDE[Ay]; k = ToExpression[Environment["SGE_TASK_ID"]];
ab = ExtractDiagonalBlock[Ay, sb[[k]]];
pr["TOOL sector ", k, " masters ", sb[[k]], "; letters in block: ", InputForm[ExtractIrreducibles[ab]]];
{tm, r} = AbsoluteTiming[TransformDiagonalBlock[ab, yv, VerbosityLevel -> 10]];
pr["TOOL sector ", k, " time ", Round[tm], " s; eps form: ", CheckEpsForm[r[[2]], yv, ExtractIrreducibles[Ay]]];
Put[<|"sector" -> sb[[k]], "result" -> r, "seconds" -> tm|>, FileNameJoin[{out, "canonica_diag", "sec_" <> IntegerString[k, 10, 2] <> ".m"}]];
pr["DONE sector ", k];

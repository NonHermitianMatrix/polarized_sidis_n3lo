(* s06 (decision D19, rationalize per sector): closed subsystem of a family's DE whose sectors need only an allowed set
   of square roots. Sectors from root_sets.m (s06_root_sets.wls) whose root set (union over the coupled subsectors) lies
   in ALLOWED are kept; gate: no row of the kept masters couples to a master outside (closed, block lower-triangular).
   Writes fam/<family>/sub_<SUB>/de_matrix.m (masters, A restricted; vars, family), on which the canonical-form steps
   run unchanged with S06_SUB=<SUB>.
   Run: FAMILY=<family> SUB=<name> ALLOWED=<file with the list of allowed radicands> math -script common/s06_subsystem.wls *)
$HistoryLength = 0;
pr[x__] := WriteString["stdout", StringJoin[ToString /@ {x}], "\n"];
gates = <||>; gate[n_, t_] := (gates[n] = TrueQ[t]; pr["GATE ", n, If[TrueQ[t], " PASS", " FAIL"]]);
Get["/u/home/r/rushil/polarized_sidis_n3lo/common/s06_family.wl"];   (* out = the family folder (S06_SUB not set here) *)
dm = Get[FileNameJoin[{out, "de_matrix.m"}]]; rs = Get[FileNameJoin[{out, "root_sets.m"}]];
allowed = Factor /@ Get[Environment["ALLOWED"]];
same[a_, b_] := Together[a - b] === 0 || Together[a + b] === 0;
okSet[set_] := AllTrue[set, Function[r, AnyTrue[allowed, same[r, #] &]]];
keepB = Select[Range[Length[rs["blocks"]]], okSet[rs["rootSets"][[#]]] &];
keep = Flatten[rs["blocks"][[keepB]]];
n = Length[dm["masters"]]; out2 = Complement[Range[n], keep];
pr["TOOL family ", famName, ": ", Length[keepB], " of ", Length[rs["blocks"]], " sectors, ", Length[keep], " of ", n, " masters; allowed roots ", InputForm[allowed]];
gate["masters_match_root_sets", Flatten[rs["blocks"]] === Range[n]];
gate["subsystem_closed", AllTrue[Flatten[dm["A"][[All, keep, out2]]], # === 0 &]];
dir = FileNameJoin[{out, "sub_" <> Environment["SUB"]}]; Quiet@CreateDirectory[dir];
Put[<|"family" -> dm["family"], "vars" -> dm["vars"], "Q2" -> 1, "masters" -> dm["masters"][[keep]], "A" -> dm["A"][[All, keep, keep]],
    "subsystemOf" -> famName, "subsystemMasters" -> keep, "allowedRoots" -> allowed, "Gates" -> gates|>, FileNameJoin[{dir, "de_matrix.m"}]];
pr[If[And @@ Values[gates], "ALLCHECKS PASS", "ALLCHECKS FAIL"]]; pr["DONE subsystem -> ", dir];

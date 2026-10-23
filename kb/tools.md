# kb/tools.md — installed tools (project space only, R29)

| Tool | Version | Path on Hoffman2 | Checksum / test | Notes |
|---|---|---|---|---|
| tectonic | 0.17.0 | `~/polarized_sidis_n3lo/.tools/tectonic` | archive sha256 `8533d07f…53a3b7`, binary sha256 `a98aa59a…46da` | `-X compile notes.tex`; first run downloads its bundle (~2 min) |
| git | 2.40.0 | `module load git/2.40.0` | — | default `/usr/bin/git` is 1.8.3 |
| Mathematica | 13.1 (default module) | `module load mathematica` | — | 12.1 also available |
| python | 3.9.6 (default module) | `module load python/3.9.6` | — | |
| julia | 1.10.4 default (up to 1.11.5) | `module load julia` | — | |

Pinned in `common/s02_toolchain.sh` (sources + sha256 in `common/s02_result/sources.sha256`):
kira 3.1 (static, hepforge), qgraf 3.6.10 (user `anonymous`), FORM 5.0.2, Fermat Ferl7, FeynCalc 10.2.1,
SubTropica 1.2.16 + HyperFLINT, AMFlow 2.0, PolyLogTools e0284d0. Wolfram packages live in the
project user base `.tools/wolfram_userbase` (set `MATHEMATICA_USERBASE`). Compilers: `module load
gcc/12.5.0 gmp/6.2.1 mpfr/4.1.0 zlib/1.2.11`; Mathematica 14.0 also exists in /u/local/apps (no module).
Still to install when needed: LiteRed2, FIESTA/asy, HPL (FireFly is built into Kira 3.1; Libra installed, below).
Builds of Kira 3.1, Fermat, SubTropica 1.2.10 and polymake exist in another project's scratch
folder; per R29 they are not used (their install recipes may be consulted only if needed).

ML Kira seeding/reduction method (user's repo, github.com/NonHermitianMatrix/ML_for_Kira_Seeding_Reduction,
commit 3f9ada5): exact formulas (massless triangles, vacuum, products), learned seed bounds, Kira arithmetic
settings; validated on 2-3 loop boxes, sunrise, vacuum (up to 40x on planar double boxes). Cut and numerator
cases fall back to its earlier seed policy; our cut 4-scale families are outside its demonstrated domain.
Needs its own .tools (PyTorch venv, native builds). Plan: trial at s12/s13 on a sample vs default Kira,
adopt only if faster with identical coefficients (decisions.md D11).

SOFIA 1.0.0 (github.com/StrangeQuark007/SOFIA @ d4498b9, MIT; arXiv:2503.16601): Landau singularities and
candidate symbol alphabets from a Feynman graph. Installed at `.tools/sofia/` (SOFIA.zip, scr.m, scrj.m,
bundled EffortlessMarch2025; sha256 in common/s02_result/sources.sha256). `SOFIA.m` patched to load the
local pinned scr.m, scrj.m and Effortless instead of GitHub main. Load: `Get[".tools/sofia/SOFIA.m"]`;
call `SOFIA[{edges, nodes}, FindLetters -> True]` → {even letters, odd letters, square roots}.
Graph input from FeynCalc `FCLoopIntegralToGraph[FCTopology]` (external legs = edges from negative vertices).
FeynHelpers 2.0.0 (FeynCalc add-on) also installed: Kira config/job helpers (no cut-propagator support;
cut lines added afterwards in code).

Libra (R. Lee, GPLv3; arXiv:2012.00279), release rnlee-libra-54df72bcba84 (2020-12-01) from
inp.nsk.su/~lee/programs/Libra/LibraV1/ (bitbucket clone needs login): `.tools/libra_dl/rnlee-libra-54df72bcba84/Source/Libra.m`;
archive sha256 e42f4423…fb59e. ε-form (canonical) reduction of uni- and multivariate systems.
RationalizeRoots (Besier, Wasser, Weinzierl, GPLv3; arXiv:1910.13251) git aa31728:
`.tools/rationalizeroots/RationalizeRoots.m`; `ParametrizePolynomial[poly]` → rational parametrizations.
Both hashes appended to common/s02_result/sources.sha256.
findFactorizedBasis.m (Usovitsch, arXiv:2002.08173) git 12238a2 (gitlab.com/jusovitsch/findfactorizedbasis):
`.tools/findfactorizedbasis/`; `getNewBasis[topo, {vars}, "kira -i2 jobs.yaml -pN", d, topSectorNumber]` in the Kira
work dir → file `preferred` (d-factorizing basis). Kira 3.1 accepts its short options (-i2, -pN, -s<var>=<val>).
CANONICA 1.0.3 (C. Meyer, GPLv3, arXiv:1705.06252) git c753f6d: `.tools/CANONICA/src/CANONICA.m`; multivariate
rational ε-form: `RecursivelyTransformSectors[{A_x1,A_x2,..}, vars, SectorBoundariesFromDE[a], {1,n}]`, checks
`CheckIntegrability`, `CheckEpsForm[a, vars, ExtractIrreducibles[a0]]`; regulator symbol `eps` (protected).
Kira speed options (Kira 2.0 paper arXiv:2008.06494): run_triangular: sectorwise + run_firefly: back (FireFly only for the
back substitution; their benchmark 6 d → 4.9 h); --parallel = all cores of the node; preferred_masters may hold linear
combinations (a 1 factor marks the first integral); insert_prefactors divides out known denominators (basis-dependent).
ML seeding repo (D11): validated on double box / sunrise / vacuum, no cut-propagator or FireFly cases → not a direct fit.

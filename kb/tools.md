# kb/tools.md — installed tools (project space only, R29)

| Tool | Version | Path on Hoffman2 | Checksum / test | Notes |
|---|---|---|---|---|
| tectonic | 0.17.0 | `~/polarized_sidis_n3lo/.tools/tectonic` | archive sha256 `8533d07f…53a3b7`, binary sha256 `a98aa59a…46da` | `-X compile notes.tex`; first run downloads its bundle (~2 min) |
| git | 2.40.0 | `module load git/2.40.0` | — | default `/usr/bin/git` is 1.8.3 |
| Mathematica | 13.1 (default module) | `module load mathematica` | — | 12.1 also available |
| python | 3.9.6 (default module) | `module load python/3.9.6` | — | |
| julia | 1.10.4 default (up to 1.11.5) | `module load julia` | — | |

To install in `common/s02_toolchain`: QGRAF, FORM, Kira, FireFly, Fermat, LiteRed2, Libra,
PolyLogTools, AMFlow, SubTropica/HyperInt, FeynCalc (+FeynHelpers), FIESTA/asy.
Builds of Kira 3.1, Fermat, SubTropica 1.2.10 and polymake exist in another project's scratch
folder; per R29 they are not used (their install recipes may be consulted only if needed).

# Archive

| File | What it contains |
|---|---|
| `original_scripts.tar.gz` | about 3200 scripts and small lists of the project under their original names, in the folders in which they ran (`nnlo/`, `as3_step0/`, `nlo2/`), and the early tests (`plan/`, `stage*/`, `disk/`, `bootstrap/`). Generated data files are left out. |
| `all_commands.tsv.gz` | every command that was submitted to the cluster and finished, in order of time: date, finished tasks / tasks, folder, command (7478 different commands, 24 November to 31 December 2026). It shows how the calculation was done from the beginning, including attempts that were later replaced. |

The pipeline folders of this repo contain the scripts that made the final results. Those of steps 1 to 8 were renamed so that the names say what they do; `file_map.tsv` gives the original names. The notes and the command list use the original names.

`tools/setup_workdir.sh` unpacks the scripts into the working folder, so every script that another one calls is there under both names.

    tar xzf original_scripts.tar.gz
    zcat all_commands.tsv.gz | grep fhat.sh

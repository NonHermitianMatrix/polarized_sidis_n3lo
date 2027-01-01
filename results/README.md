# Results

| Folder or file | What it contains |
|---|---|
| `evaluate_alpha_s3.py` | prints F1, F2 at O(alpha_s^3) from the tables, for your values of Nf, N, charges and scales. Run it without arguments for help. |
| `evaluate_alpha_s2.py` | evaluates F1, F2 at O(alpha_s^2) at any point, from the closed forms (needs Python 3 with mpmath). |
| `alpha_s3/` | The O(alpha_s^3) results: base point, tables at 23 points, starting values, distributions at s23 = 0. |
| `alpha_s3/points/` | The same results as Mathematica files, with more sets (Z and W exchange). |
| `alpha_s2/` | The O(alpha_s^2) functions of all six channels in closed form (full functions of s, t, s23, Q). |
| `logs/` | Output of the final runs. |

The two programs were compared with each other: the tables contain the O(alpha_s^2) functions at two points (entry "NLO regular part"), and the closed forms give the same numbers to 15 digits, for all channels and spin states.

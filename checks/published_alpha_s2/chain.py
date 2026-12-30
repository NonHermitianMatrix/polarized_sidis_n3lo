import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): from direct2 import *
for nm, S, t, y, G in (('(3,-1/2,1/3)', 3., -.5, 1/3, 29.52706323523220), ('(61/20,-13/25,317/200)', 3.05, -.52, 1.585, 377.14918946256841), ('(61/20,-13/25,3/10)', 3.05, -.52, .3, 31.31117565843251)):
    r = integ2(S, t, y).sum((1, 2)); print(nm, 'chain r^1, G:', G, ' direct G:', r[0], ' ratio:', G/r[0], ' PP/G direct', r[1]/r[0], flush=True)

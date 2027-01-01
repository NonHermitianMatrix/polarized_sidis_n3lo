# list_recognized_constants.py: lists every constant that was recognized from its numerical value
# lists every constant identified by integer relation in solve_in_polylogarithms.py: height of the relation, number of basis elements, residual
import re
src=open('solve_in_polylogarithms.py').read()
src=src.replace("if chk<mpf(10)**(-58 if W<2 else -76): return","if chk<mpf(10)**(-58 if W<2 else -76): print('FIT',tag,'W',W,'basis',len(bas),'maxint',max(abs(z) for z in r),'digits',-int(log(chk+mpf(10)**-120)/log(10)),'chance log10',round(float(sum(1 for _ in r)*log(2*max(abs(z) for z in r)+1)/log(10)+log(chk+mpf(10)**-120)/log(10)),1),flush=True); return")
src=src.replace("pickle.dump((N,CONS),open('N.pkl','wb'))","pass")
assert 'FIT' in src
exec(compile(src,'solve2_logged','exec'))

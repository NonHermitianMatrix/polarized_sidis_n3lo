# compare_master_list.py <family>: are the master integrals of Kfam/<family>_sl_b0.m the ones in allch_e/masters_g.txt?
# The region tables in allch_e/ are numbered by this list.  Exit code 0: same list.  Run in the folder nnlo/.
import re, sys
f = sys.argv[1]
t = open('Kfam/%s_sl_b0.m' % f).read().replace('\\\n', '')
t = t[t.index('"Masters"'):]
new = [re.sub(r'\s', '', x) for x in re.findall(re.escape(f) + r'\[([^\]]*)\]', t[:t.index('}')])]
old = [x for _, x in sorted((int(l.split()[1]), l.split()[2]) for l in open('allch_e/masters_g.txt') if l.startswith(f + ' '))]
print(f, len(new), 'masters,', len(old), 'in the stored list:', 'same' if new == old else 'different')
for x in [x for x in new if x not in old]: print('  only new:   ', x)
for x in [x for x in old if x not in new]: print('  only stored:', x)
sys.exit(new != old)

# check_md1_family.py -- test the description of the zeros with I_2(N)=0 of pair 6 (digit 1 missing in base 7, both summands odd):
#   N = 2(A+e), e in {-1,0,1,2}, A with all base-7 digits in {0,1}, leading digit 1, last digit 0.
# Usage: python -I check_md1_family.py <tag> <X>
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
tag, X = sys.argv[1], int(float(sys.argv[2]))
rows = [l.split() for l in open(os.path.join(HERE, 'zeros_%s_MD1_11.txt' % tag), encoding='utf-8').readlines()[2:]]
struct = {int(r[0]) for r in rows if r[5] == 'struct'}
fam = set()
for K in range(2, 12):
    for mid in product((0, 1), repeat=K - 2):
        A = 1
        for x in mid:
            A = A * 7 + x
        A = A * 7
        for e in (-1, 0, 1, 2):
            N = 2 * (A + e)
            if 6 <= N <= X:
                fam.add(N)
lo = 1000
print('family members in [%d, %d]: %d; zeros with I2=0 in that range: %d' % (lo, X, len([N for N in fam if N >= lo]),
                                                                          len([N for N in struct if N >= lo])))
print('family members that are not zeros with I2=0:', sorted(N for N in fam if N >= lo and N not in struct)[:20])
print('zeros with I2=0 outside the family:', sorted(N for N in struct if N >= lo and N not in fam)[:20])
print('below %d: zeros with I2=0 %s; family %s' % (lo, sorted(N for N in struct if N < lo), sorted(N for N in fam if N < lo)))
import json
res = {'tag': tag, 'X': X, 'family_ge_1000': len([N for N in fam if N >= lo]), 'struct_ge_1000': len([N for N in struct if N >= lo]),
       'family_not_zero': sorted(N for N in fam if N >= lo and N not in struct), 'zero_not_family': sorted(N for N in struct if N >= lo and N not in fam),
       'below_1000_equal': sorted(N for N in struct if N < lo) == sorted(N for N in fam if N < lo),
       'all_equal': struct == fam}
with open(os.path.join(HERE, 'md1_family_%s.json' % tag), 'w', encoding='utf-8') as fh:
    json.dump(res, fh, indent=1)
print('all_equal:', res['all_equal'])

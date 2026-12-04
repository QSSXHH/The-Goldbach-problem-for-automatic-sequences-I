# analyze_zz.py -- the zeros of the Zeckendorf pair (z mod 3 on both sides): largest expected numbers and the relation to
# Fibonacci numbers.  Usage: python -I analyze_zz.py <tag>
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
tag = sys.argv[1]
F = [1, 2]
while F[-1] < 10 ** 9:
    F.append(F[-1] + F[-2])
FS = set(F)
summ = {}
for c in range(3):
    for cp in range(3):
        k = '%d%d' % (c, cp)
        p = os.path.join(HERE, 'zeros_%s_ZZ_%s.txt' % (tag, k))
        rows = []
        with open(p, encoding='utf-8') as fh:
            for line in fh.readlines()[2:]:
                q = line.split()
                rows.append((int(q[0]), int(q[1]), int(q[2]), int(q[3]), float(q[4]), q[5]))
        top = sorted([r for r in rows if r[5] == 'small'], key=lambda r: -r[4])[:5]
        near = []
        for r in rows:
            N = r[0]
            for d in (-1, 0, 1):
                if N - d in FS:
                    near.append((N, d))
        print('class %s: %d zeros; largest E: %s; zeros at F_K + d (d in -1,0,1): %s' % (
            k, len(rows), [(r[0], r[4]) for r in top], near[-8:]))
        summ[k] = {'zeros': len(rows), 'topE': [(r[0], r[4]) for r in top], 'nearF': near}
with open(os.path.join(HERE, 'zz_summary_%s.json' % tag), 'w', encoding='utf-8') as fh:
    json.dump(summ, fh, indent=1)

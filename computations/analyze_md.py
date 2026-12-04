# analyze_md.py -- classify the zeros of the missing-digit pairs (base 7) by the shape of N in base 7.
# Reads zeros_<tag>_MD<a0>_11.txt written by numA.py.  Usage: python -I analyze_md.py <tag> <a0>
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
tag, a0 = sys.argv[1], int(sys.argv[2])


def b7(N):
    d = []
    while N:
        d.append(N % 7)
        N //= 7
    return d[::-1]


def shape(N):
    d = b7(N)
    K = len(d)
    top = d[0]
    run = 0                        # length of the run after the top digit in {0,1,2,b-1} (the non-self-balancing digits for a0=1)
    for x in d[1:-1]:
        if x in (0, 1, 2, 6):
            run += 1
        else:
            break
    pred = any(N == 2 * 7 ** (K - 1) + s for s in (2, -2))
    return K, top, run, d[-1], pred


rows = []
with open(os.path.join(HERE, 'zeros_%s_MD%d_11.txt' % (tag, a0)), encoding='utf-8') as fh:
    for line in fh.readlines()[2:]:
        if line.startswith('('):
            continue
        q = line.split()
        N, I2, Is, G, E, kind = int(q[0]), int(q[1]), int(q[2]), int(q[3]), float(q[4]), q[5]
        lt = None
        for x in q[6:]:
            if x.startswith('Ltop='):
                lt = int(x[5:])
        rows.append((N, I2, Is, G, E, kind, lt))
print('zeros: %d' % len(rows))
for kind in ('struct', 'struct-W', 'small', 'UNEXPLAINED'):
    sub = [r for r in rows if r[5] == kind]
    if not sub:
        continue
    print('== kind %s: %d zeros, N from %d to %d' % (kind, len(sub), sub[0][0], sub[-1][0]))
    c = Counter()
    for r in sub:
        K, top, run, last, pred = shape(r[0])
        c[(top, 'pred' if pred else '')] += 1
    print('   by (top digit, predicted family):', dict(sorted(c.items())))
    big = [r for r in sub if r[0] > 10 ** 4]
    for r in big[:40]:
        K, top, run, last, pred = shape(r[0])
        print('   N=%d base7=%s K=%d top=%d run=%d last=%d %s I2=%d I*=%d G=%d E=%.2f Ltop=%s' % (
            r[0], ''.join(map(str, b7(r[0]))), K, top, run, last, 'PREDICTED' if pred else '', r[1], r[2], r[3], r[4], r[6]))
    if len(big) > 40:
        print('   ... %d more above 10^4' % (len(big) - 40))
# number of digits below the top that lie outside {0,1,2,6} (the self-balancing digits 3,4,5 for a0 = 1)
for kind in ('struct', 'struct-W', 'small'):
    sub = [r for r in rows if r[5] == kind and r[0] > 1000]
    if not sub:
        continue
    c = Counter()
    pos = Counter()
    for r in sub:
        d = b7(r[0])
        free = [i for i, x in enumerate(d[1:], 1) if x in (3, 4, 5)]
        c[len(free)] += 1
        for i in free:
            pos[len(d) - 1 - i] += 1          # position counted from the units digit (0 = units)
    print('== kind %s, N>1000: number of digits 3,4,5 below the top digit: %s; their positions (0 = units): %s' % (
        kind, dict(sorted(c.items())), dict(sorted(pos.items()))))
# L_top (CG v2, Section 9): i* = K-1-L_top is the largest balanced position (0 if none)
for kind in ('struct', 'struct-W', 'small'):
    sub = [r for r in rows if r[5] == kind and r[0] >= 1000 and r[6] is not None]
    if sub:
        c = Counter(len(b7(r[0])) - 1 - r[6] for r in sub)
        print('== kind %s, N>=1000: distribution of i* = K-1-L_top: %s' % (kind, dict(sorted(c.items()))))
# converse: even N with top digit 1 or 2, all digits strictly between the top and the units digit in {0,1,2,6}
X = 10 ** 8 if tag == '1e08' else (2 * 10 ** 5 if tag == 't2e5' else 10 ** 7)
from itertools import product
structset = {r[0] for r in rows if r[5] == 'struct'}
tot = hit = 0
byK = Counter()
hitK = Counter()
for K in range(3, 12):
    for top in (1, 2):
        for mid in product((0, 1, 2, 6), repeat=K - 2):
            base = top
            for x in mid:
                base = base * 7 + x
            for u in range(7):
                N = base * 7 + u
                if N % 2 or N > X or N < 1000:
                    continue
                tot += 1
                byK[K] += 1
                if N in structset:
                    hit += 1
                    hitK[K] += 1
print('== shape "top 1 or 2, middle digits in {0,1,2,6}": %d even N in [1000, %d], of which %d are zeros with I2=0' % (tot, X, hit))
print('   by number of digits K: %s' % {K: '%d/%d' % (hitK[K], byK[K]) for K in sorted(byK)})
def is_shape(N):
    d = b7(N)
    return d[0] in (1, 2) and all(x in (0, 1, 2, 6) for x in d[1:-1])


outside = [r[0] for r in rows if r[5] == 'struct' and r[0] >= 1000 and not is_shape(r[0])]
print('   zeros with I2=0, N>=1000, not of this shape: %d %s' % (len(outside), outside[:20]))
for kind in ('struct-W', 'small'):
    sub = [r for r in rows if r[5] == kind and r[0] >= 1000]
    print('   zeros of kind %s, N>=1000: %d, of this shape: %d' % (kind, len(sub), sum(1 for r in sub if is_shape(r[0]))))
# predicted family
print('== predicted N = 2*7^(K-1) +- 2 in range:')
X = 10 ** 8 if tag == '1e08' else 10 ** 7
zs = {r[0]: r for r in rows}
for K in range(2, 12):
    for s in (2, -2):
        N = 2 * 7 ** (K - 1) + s
        if 6 <= N <= X:
            r = zs.get(N)
            print('   K=%d N=%d base7=%s: %s' % (K, N, ''.join(map(str, b7(N))), 'r=0 (%s, I2=%d, I*=%d, G=%d)' % (r[5], r[1], r[2], r[3])
                                                                            if r else 'r>0'))

# JSON summary for make_tex.py
import json
summ = {'tag': tag, 'a0': a0, 'zeros': len(rows), 'kinds': {}, 'istar': {}, 'shape': {'total': tot, 'zeros_I2': hit},
        'not_shape_I2': outside, 'predicted': []}
for kind in ('struct', 'struct-W', 'small', 'UNEXPLAINED'):
    sub = [r for r in rows if r[5] == kind]
    if sub:
        summ['kinds'][kind] = {'n': len(sub), 'minN': sub[0][0], 'maxN': sub[-1][0], 'maxE': max(r[4] for r in sub),
                               'n_ge_1000': sum(1 for r in sub if r[0] >= 1000)}
        s2 = [r for r in sub if r[0] >= 1000 and r[6] is not None]
        if s2:
            summ['istar'][kind] = dict(sorted(Counter(len(b7(r[0])) - 1 - r[6] for r in s2).items()))
for K in range(2, 12):
    for s in (2, -2):
        N = 2 * 7 ** (K - 1) + s
        if 6 <= N <= X:
            r = zs.get(N)
            summ['predicted'].append({'K': K, 'N': N, 'b7': ''.join(map(str, b7(N))), 'zero': r is not None,
                                      'kind': r[5] if r else None, 'G': r[3] if r else None})
with open(os.path.join(HERE, 'md_summary_%s_MD%d.json' % (tag, a0)), 'w', encoding='utf-8') as fh:
    json.dump(summ, fh, indent=1, default=str)
print('md summary written')

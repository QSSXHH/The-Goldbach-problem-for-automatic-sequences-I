# does the Thue-Morse cross term t(n)t(N-n) correlate with residues mod 3 at the level of densities?
# Integer arithmetic only (exact counts, Fractions for ratios).  Run: python -I cj_newman_check.py > cj_newman_check.log
from fractions import Fraction as Fr
import random
def t(n): return 1 - 2*(bin(n).count("1") & 1)
def stats(N):
    # means of cross term over odd n (W=2) and over n with (n(N-n),6)=1 (W=6); counts of sign pairs
    s2 = c2 = s6 = c6 = 0
    pairs6 = {(1,1):0,(1,-1):0,(-1,1):0,(-1,-1):0}
    pairs2 = dict(pairs6)
    for n in range(1, N, 2):
        x = t(n)*t(N-n)
        s2 += x; c2 += 1; pairs2[(t(n),t(N-n))] += 1
        if n % 3 and (N-n) % 3:
            s6 += x; c6 += 1; pairs6[(t(n),t(N-n))] += 1
    return Fr(s2,c2), Fr(s6,c6), pairs2, pairs6, c2, c6
rng = random.Random(54)
Ns = [2**20, 3*2**18, 5*2**17, 2**20-2, 2**20+2, 3*2**19+6, 699050, 873814, 2**19*3//2*2]
Ns += [ (1<<20) + 2*rng.randrange(1<<18) for _ in range(5)]
for N in Ns:
    m2, m6, p2, p6, c2, c6 = stats(N)
    worst = max(abs(Fr(p6[k],c6)/Fr(p2[k],c2)-1) for k in p2 if p2[k] > 0)
    print(f"N={N:8d} K={N.bit_length()}: m_N(odd)={float(m2):+.4f}  m_N(coprime to 6)={float(m6):+.4f}  "
          f"max_k |share6/share2 - 1| = {float(worst):.4f}")

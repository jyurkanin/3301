"""Experiment 9: running key (English text as key) + collision rule, tested by the difference law.
dc = ±dp ± dk with dp, dk both English difference laws. Simulate with disjoint English texts."""
import os, sys, random, math
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import ciphers as K

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
eng, _ = english(800000)
rng = random.Random(5)
d = Counter(diffs(eng[:400000])); t = sum(d.values()); D = [d[k] / t for k in range(N)]

def law(sp, sk):
    P = [0.0] * N
    for a in range(N):
        for b in range(N): P[(sp * a + sk * b) % N] += D[a] * D[b]
    s = sum(P[1:]); return [x / s for x in P]

def llr(xs, P):
    c = Counter(diffs(xs)); return sum(c[k] * math.log(P[k] * 28) for k in range(1, N))

for name, (sp, sk) in {"c=p+k": (1, 1), "c=p-k": (1, -1), "c=k-p": (-1, 1)}.items():
    P = law(sp, sk)
    obs = sum(llr(C.text(s), P) for s in UNSOLVED)
    sims, nulls = [], []
    for _ in range(40):
        tot = nt = 0.0
        for s in UNSOLVED:
            n = len(C.text(s))
            a = rng.randrange(400000, len(eng) - n); b = rng.randrange(0, 400000 - 2 * n)
            p = eng[a:a + n]; k = eng[b:b + 2 * n]
            if sp < 0: p = [(-x) % N for x in p]
            if sk < 0: k = [(-x) % N for x in k]
            tot += llr(K.collision_skip(p, k, 0.8, rng), P)
            nt += llr(K.collision_skip(eng[a:a + n], K.random_key(2 * n, rng), 0.8, rng), P)
        sims.append(tot); nulls.append(nt)
    m = sum(sims) / len(sims); sd = (sum((x - m) ** 2 for x in sims) / len(sims)) ** .5
    print(f"{name}: max law deviation {max(abs(P[k]*28-1) for k in range(1,N)):.3f}; obs LLR {obs:.1f}; "
          f"running-key sims mean {m:.1f} sd {sd:.1f} (z={(obs-m)/sd:.1f}); random-key sims mean {sum(nulls)/len(nulls):.1f}")

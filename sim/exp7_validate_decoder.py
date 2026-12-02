"""Validate: plant English encrypted with a stream + collision rule (q=0.8) + occasional literal F at a random offset,
then search offsets 0..OFFMAX with the greedy prefilter and the beam decoder. The planted offset must come out on top."""
import os, sys, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import decoder as Dc

rng = random.Random(42)
eng, _ = english(800000)
lm = NGram(eng[:600000], n=4)
test = eng[600000:]
OFFMAX = 20000

def encrypt(p, ks, off, E, q=0.8, lit=0.3):
    out, j, prev = [], off, None
    for x in p:
        if x == F and rng.random() < lit:
            out.append(F); prev = F; continue
        c = E(x, ks[j])
        if prev is not None and c == prev and rng.random() < q:
            j += 1; c = E(x, ks[j])
        out.append(c); prev = c; j += 1
    return out

for sname in ("phi_n", "prime_cumsum", "totient"):
    ks = stream(sname, OFFMAX + 5000)
    for conv, atb in (("add", False), ("beau", True)):
        E, D = Dc.mk(conv, atb)
        off = rng.randrange(OFFMAX); st = rng.randrange(len(test) - 400)
        ct = encrypt(test[st:st + 400], ks, off, E)
        t = time.time()
        pre = sorted(((Dc.greedy(ct, ks, o, E, D, lm, 40), o) for o in range(OFFMAX)), reverse=True)
        rank = [o for _, o in pre].index(off)
        top = pre[:20]
        best = max((Dc.beam(ct[:300], ks, o, E, D, lm)[0], o) for _, o in top)
        sc, pt, br = Dc.beam(ct, ks, best[1], E, D, lm)
        acc = sum(a == b for a, b in zip(pt, test[st:st + 400])) / 400
        print(f"{sname:13s} {conv}{'+atb' if atb else ''}: planted {off}, prefilter rank {rank}, top prefilter {pre[0][0]:.2f} "
              f"(2nd {pre[1][0]:.2f}, median {pre[len(pre)//2][0]:.2f}); beam best offset {best[1]} score {sc:.2f}; "
              f"accuracy {acc:.3f}; skips {br.count('s')} lits {br.count('L')}; {time.time()-t:.1f}s")
        print("    ", to_lat(pt[:70]))

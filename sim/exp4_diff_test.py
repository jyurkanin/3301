"""Experiment 4: the difference-histogram test.
For c_i = p_i + k_i, the first difference is dc = dp + dk. English dp is uneven, so dc is flat only if dk is flat.
The collision rule only touches ~1/29 positions, so it cannot hide an uneven dk.
Test: chi2 of dc over d=1..28 per segment, vs simulations of each stream (+ collision rule q=0.8) at random offsets.
p = fraction of simulations whose chi2 is <= observed (small p = the stream makes the text too uneven)."""
import os, sys, random
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import ciphers as K

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
eng, _ = english(600000)
rng = random.Random(29)
MAXOFF = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 100


def dchi(xs):
    d = Counter(diffs(xs)); return chi2_uniform({k - 1: d[k] for k in range(1, N)}, 28)


# key's own difference uniformity
print(f"Stream first-difference chi2 (28 df on d=0..28, first {MAXOFF} terms; uniform ≈ 28):")
cache = {}
for s in STREAMS:
    ks = stream(s, MAXOFF + 40000); cache[s] = ks
    d = Counter(diffs(ks[:MAXOFF]))
    print(f"  {s:12s} {chi2_uniform(d):10.0f}")

print(f"\nPer-segment test (offsets 0..{MAXOFF}, collision rule q=0.8, {TRIALS} sims each). p = P(sim chi2 <= obs)")
streams = ["primes", "totient", "random"]
hdr = f"{'seg':>4s} {'n':>5s} {'obs':>6s} " + " ".join(f"{s+' med':>12s} {'p':>6s}" for s in streams)
print(hdr)
pooled = {s: [] for s in streams}
for seg in UNSOLVED + ["all"]:
    ct = C.text(UNSOLVED if seg == "all" else seg); n = len(ct); o = dchi(ct)
    row = f"{str(seg):>4s} {n:5d} {o:6.1f} "
    for s in streams:
        sims = []
        for t in range(TRIALS if seg != "all" else max(20, TRIALS // 4)):
            st = rng.randrange(len(eng) - n)
            if s == "random":
                key = K.random_key(n * 2, rng)
            else:
                off = rng.randrange(MAXOFF); key = cache[s][off:off + n * 2]
            sims.append(dchi(K.collision_skip(eng[st:st + n], key, 0.8, rng)))
        sims.sort(); p = sum(x <= o for x in sims) / len(sims)
        row += f"{sims[len(sims)//2]:12.1f} {p:6.3f}"
    print(row)

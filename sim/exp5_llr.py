"""Experiment 5: likelihood-ratio version of the difference test (much more power per segment than chi2).
Model: dc = dp + dk. Under a stream S at offset ~o, dk has the gap distribution G_o of S; dp has the English
bigram-difference distribution D. Predicted dc law: P_S = D (*) G_o, with d=0 removed (collision rule) and renormalised.
Null: dk uniform -> dc uniform on 1..28.
LLR = sum_d n_d log(P_S(d)/U(d)) per segment. Compare with simulations under S (alt) and under a random key (null).
Offsets drawn log-uniformly in [1, MAXOFF] independently per segment."""
import os, sys, random, math
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import ciphers as K

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
eng, _ = english(600000)
rng = random.Random(1033)
MAXOFF = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 200
SNAME = sys.argv[3] if len(sys.argv) > 3 else "primes"

ks = stream(SNAME, MAXOFF + 8000)
D = Counter(diffs(eng)); tot = sum(D.values()); D = [D[k] / tot for k in range(N)]


def pred(off, width=4000):
    g = Counter(diffs(ks[off:off + width])); gt = sum(g.values()); G = [g[k] / gt for k in range(N)]
    P = [sum(D[a] * G[(d - a) % N] for a in range(N)) for d in range(N)]
    s = sum(P[1:]); return [P[d] / s for d in range(N)]


def llr(xs, P):
    d = Counter(diffs(xs)); return sum(d[k] * math.log(P[k] * 28) for k in range(1, N))


def draw_off():
    return int(math.exp(rng.uniform(0, math.log(MAXOFF))))

# the observed segment's offset is unknown: use the prediction averaged over offset bands (mixture, conservative),
# and also report the max over bands (best case for the stream).
BANDS = [0, 100, 1000, 10000, 100000, MAXOFF - 4000]
PB = {b: pred(b) for b in BANDS if b < MAXOFF}
print(f"stream={SNAME}; predicted mass at d=2,4,6 (band 0): {[round(PB[0][k]*28,2) for k in (2,4,6)]}, band {BANDS[-1]}: {[round(PB[BANDS[-1]][k]*28,2) for k in (2,4,6)]} (1.0 = uniform)")

print(f"\n{'seg':>4s} {'n':>5s} " + " ".join(f"{'b'+str(b):>9s}" for b in PB) + "   | p_alt(best band)  p_null(best band)")
tot_obs = {b: 0.0 for b in PB}; tot_alt = []; tot_null = []
alt_acc = [0.0] * TRIALS; null_acc = [0.0] * TRIALS
for seg in UNSOLVED:
    ct = C.text(seg); n = len(ct)
    o = {b: llr(ct, P) for b, P in PB.items()}
    best = max(o, key=o.get)
    for b in PB: tot_obs[b] += o[b]
    alts, nulls = [], []
    for t in range(TRIALS):
        st = rng.randrange(len(eng) - n); off = draw_off()
        x = K.collision_skip(eng[st:st + n], ks[off:off + 2 * n], 0.8, rng)
        alts.append(max(llr(x, P) for P in PB.values()))
        st = rng.randrange(len(eng) - n)
        y = K.collision_skip(eng[st:st + n], K.random_key(2 * n, rng), 0.8, rng)
        nulls.append(max(llr(y, P) for P in PB.values()))
        alt_acc[t] += alts[-1]; null_acc[t] += nulls[-1]
    ob = o[best]
    print(f"{seg:>4d} {n:5d} " + " ".join(f"{o[b]:9.1f}" for b in PB) +
          f"   | {sum(a <= ob for a in alts)/TRIALS:8.3f}        {sum(z >= ob for z in nulls)/TRIALS:8.3f}")
obs_sum = sum(max(llr(C.text(s), P) for P in PB.values()) for s in UNSOLVED)
print(f"\nPOOLED (sum over segments of best-band LLR): obs {obs_sum:.1f}; alt sims min {min(alt_acc):.1f} median {sorted(alt_acc)[TRIALS//2]:.1f};"
      f" null sims median {sorted(null_acc)[TRIALS//2]:.1f} max {max(null_acc):.1f}")
print(f"  p_alt = P(alt <= obs) = {sum(a <= obs_sum for a in alt_acc)/TRIALS:.4f}   (each segment its own random offset, log-uniform up to {MAXOFF})")

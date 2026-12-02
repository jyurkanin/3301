"""Experiment 3 (the simulator): encrypt English with candidate cipher families, measure the same signature as the
unsolved pages, and see which families reproduce it.

Signature: doublet ratio (obs/expected), diff-histogram chi2 over d=1..28, IoC, lag-2 ratio, mass on d=1."""
import os, sys, random
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import ciphers as K

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
eng, _ = english(400000)


def sig(xs):
    d = Counter(diffs(xs)); n = len(xs) - 1
    return dict(dbl=d[0] / (n / N), chi=chi2_uniform({k - 1: d[k] for k in range(1, N)}, 28), ioc=ioc(xs),
                lag2=lag_rate(xs, 2) * N, d1=d[1] / (n / N))


obs = sig(C.text(UNSOLVED))
print("OBSERVED unsolved 7-15:", {k: round(v, 3) for k, v in obs.items()}, "n =", len(C.text(UNSOLVED)))

L = 12956
rng = random.Random(3301)
VOWELS = frozenset(word_runes("a") + word_runes("e") + word_runes("i") + word_runes("o") + word_runes("u") + word_runes("y"))
E = frozenset(word_runes("e")); EA = frozenset(word_runes("e") + word_runes("a"))

families = {
    "stream, no rule (totient)": lambda p: K.vig_stream(p, stream("totient", len(p) * 3)),
    "random key, no rule": lambda p: K.vig_stream(p, K.random_key(len(p), rng)),
    "collision-skip q=1 (totient)": lambda p: K.collision_skip(p, stream("totient", len(p) * 3), 1.0, rng),
    "collision-skip q=0.80 (totient)": lambda p: K.collision_skip(p, stream("totient", len(p) * 3), 0.80, rng),
    "collision-skip q=0.80 (primes)": lambda p: K.collision_skip(p, stream("primes", len(p) * 3), 0.80, rng),
    "collision-skip q=0.80 (naturals)": lambda p: K.collision_skip(p, stream("naturals", len(p) * 3), 0.80, rng),
    "collision-skip q=0.80 (fib)": lambda p: K.collision_skip(p, stream("fib", len(p) * 3), 0.80, rng),
    "collision-skip q=0.80 (random key)": lambda p: K.collision_skip(p, K.random_key(len(p) * 3, rng), 0.80, rng),
    "single retry (totient)": lambda p: K.collision_single_retry(p, stream("totient", len(p) * 3)),
    "collision +1 (totient)": lambda p: K.collision_add_one(p, stream("totient", len(p) * 3)),
    "slow 2nd layer, turns on E": lambda p: K.slow_second_layer(p, stream("totient", len(p) * 3), rng, E),
    "slow 2nd layer, turns on E/A": lambda p: K.slow_second_layer(p, stream("totient", len(p) * 3), rng, EA),
    "slow 2nd layer, turns on vowels": lambda p: K.slow_second_layer(p, stream("totient", len(p) * 3), rng, VOWELS),
    "chain c=p+c'+k (totient)": lambda p: K.ct_autokey_stream(p, stream("totient", len(p) * 3)),
    "pt-autokey prime + totient": lambda p: K.pt_autokey_prime(p, stream("totient", len(p) * 3)),
}

print(f"\n{'family':38s} {'dbl':>6s} {'chi2':>6s} {'ioc':>6s} {'lag2':>5s} {'d=1':>5s}   (target dbl≈{obs['dbl']:.2f}, chi2≈27±7, ioc≈1.00)")
for name, f in families.items():
    runs = []
    for t in range(4):
        st = rng.randrange(len(eng) - L)
        runs.append(sig(f(eng[st:st + L])))
    m = {k: sum(r[k] for r in runs) / len(runs) for k in runs[0]}
    ok = abs(m["dbl"] - obs["dbl"]) < 0.06 and m["chi"] < 50 and abs(m["ioc"] - 1) < 0.02
    print(f"{name:38s} {m['dbl']:6.2f} {m['chi']:6.1f} {m['ioc']:6.3f} {m['lag2']:5.2f} {m['d1']:5.2f}   {'FITS' if ok else ''}")

# fit q for the probabilistic rule
print("\nq scan (totient stream): q -> doublet ratio")
for q in (0.7, 0.75, 0.78, 0.8, 0.82, 0.85, 0.9):
    v = []
    for t in range(4):
        st = rng.randrange(len(eng) - L)
        v.append(sig(K.collision_skip(eng[st:st + L], stream("totient", L * 3), q, rng))["dbl"])
    print(f"  q={q}: {sum(v)/len(v):.3f}")

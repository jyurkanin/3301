"""Experiment 1: characterise the doublet deficit on the unsolved segments.
- difference histogram d = c[i+1]-c[i] mod 29 (does mass from d=0 go to one place, e.g. d=1, or spread?)
- doublets within words vs across word separators / lines / pages
- which runes are doubled, and where."""
import sys
from collections import Counter
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
SOLVED_POLY = [1, 5, 16]

def pairs(segs):
    ix = C.idx(segs)
    for a, b in zip(ix, ix[1:]):
        if b != a + 1 or C.seg[a] != C.seg[b]: continue
        yield a, b

def report(segs, label):
    P = list(pairs(segs))
    within = [(a, b) for a, b in P if C.word[a] == C.word[b]]
    across = [(a, b) for a, b in P if C.word[a] != C.word[b]]
    d_w = Counter((C.runes[b] - C.runes[a]) % N for a, b in within)
    d_x = Counter((C.runes[b] - C.runes[a]) % N for a, b in across)
    print(f"\n== {label}: pairs={len(P)} within-word={len(within)} across-word={len(across)}")
    for name, d, n in (("within", d_w, len(within)), ("across", d_x, len(across))):
        e = n / N
        print(f"  {name}: doublets {d[0]} (expected {e:.1f}, ratio {d[0]/e:.2f})")
        nz = Counter({k: v for k, v in d.items() if k})
        print(f"    d=1..28 counts: " + " ".join(f"{d[k]}" for k in range(1, N)))
        print(f"    chi2 over d=1..28 vs uniform (27 df): {chi2_uniform({k-1: d[k] for k in range(1, N)}, 28):.1f}")
        top = sorted(((d[k] - e) / e ** .5, k) for k in range(1, N))
        print(f"    most-excess d: {[(k, round(z,1)) for z, k in top[-3:]]}  most-deficit d: {[(k, round(z,1)) for z, k in top[:3]]}")
    return within, across

w, x = report(UNSOLVED, "unsolved 7-15 (no 10)")
for s in UNSOLVED:
    P = list(pairs(s)); dbl = sum(C.runes[a] == C.runes[b] for a, b in P)
    wd = sum(C.runes[a] == C.runes[b] and C.word[a] == C.word[b] for a, b in P)
    print(f"  seg {s}: n={len(P)+1} doublets={dbl} (exp {len(P)/N:.0f}) within-word={wd} ioc={ioc(C.text(s)):.3f} lag2={lag_rate(C.text(s),2)*N:.2f}")
report(SOLVED_POLY, "solved polyalphabetic 1,5,16 (control)")

# where are the unsolved doublets
dbl = [(a, b) for a, b in pairs(UNSOLVED) if C.runes[a] == C.runes[b]]
print("\nunsolved doublet runes:", Counter(LAT[C.runes[a]] for a, b in dbl).most_common())
print("rune freq (unsolved):", Counter(LAT[r] for r in C.text(UNSOLVED)).most_common(6), "...")
print("position: across-word", sum(C.word[a] != C.word[b] for a, b in dbl), "| across-line", sum(C.line[a] != C.line[b] for a, b in dbl),
      "| across-page", sum(C.page[a] != C.page[b] for a, b in dbl))
print("wpos of 2nd rune within word:", Counter(C.wpos[b] for a, b in dbl if C.word[a] == C.word[b]).most_common())
# is the doubled rune F (literal / interrupter)?
print("F doublets:", sum(C.runes[a] == F for a, b in dbl))
# triplet check: after a doublet, any structure?
print("gaps between consecutive doublets:", sorted(b2[0] - b1[0] for b1, b2 in zip(dbl, dbl[1:]))[:20], "...")

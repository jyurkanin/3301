"""Experiment 2: are the surviving doublets placed non-randomly?
Hypotheses: (a) a doublet-free cipher followed by a block transposition / reset every L runes leaves doublets only at seams
-> doublet offsets concentrate on one residue mod L. (b) key resets at line/page starts. (c) word-position bias."""
import os, sys, random
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
segstart = {s: C.idx(s)[0] for s in UNSOLVED}
pairs = [(a, a + 1) for a in C.idx(UNSOLVED) if a + 1 < len(C.runes) and C.seg[a + 1] == C.seg[a]]
dbl = [p for p in pairs if C.runes[p[0]] == C.runes[p[1]]]

def maxres(offsets, L):
    c = Counter(o % L for o in offsets); return max(c.values())

def periodicity(offsets_fn, label):
    obs = offsets_fn(dbl)
    rng = random.Random(1)
    print(f"\n-- {label}: L, max count on one residue (obs), p-value vs random pairs")
    hits = []
    for L in range(2, 61):
        o = maxres(obs, L)
        null = [maxres(offsets_fn(rng.sample(pairs, len(dbl))), L) for _ in range(400)]
        p = (1 + sum(n >= o for n in null)) / 401
        hits.append((p, L, o))
    hits.sort()
    print("   best:", [(L, o, round(p, 4)) for p, L, o in hits[:6]], " (60 periods tested; Bonferroni 0.05 -> p<0.0008)")

periodicity(lambda ps: [b - segstart[C.seg[b]] for a, b in ps], "offset from segment start")
periodicity(lambda ps: [b for a, b in ps], "global offset")
# offset from page start / line start
pstart, lstart = {}, {}
for i in range(len(C.runes)):
    pstart.setdefault(C.page[i], i); lstart.setdefault(C.line[i], i)
periodicity(lambda ps: [b - pstart[C.page[b]] for a, b in ps], "offset from page start")

# line position: is the 2nd rune of a doublet at the start of a line?
lp_obs = Counter(b - lstart[C.line[b]] for a, b in dbl)
print("\nline position of 2nd rune (0=first on line):", sorted(lp_obs.items())[:8])
line_starts = sum(1 for a, b in pairs if C.line[a] != C.line[b])
print(f"pairs straddling a line break: {line_starts}, doublets there: {sum(C.line[a]!=C.line[b] for a,b in dbl)} (random expectation {line_starts/29:.1f})")
page_br = sum(1 for a, b in pairs if C.page[a] != C.page[b])
print(f"pairs straddling a page break: {page_br}, doublets there: {sum(C.page[a]!=C.page[b] for a,b in dbl)} (random {page_br/29:.1f})")

# word position bias of within-word doublets vs all within-word pairs
allw = Counter(C.wpos[b] for a, b in pairs if C.word[a] == C.word[b])
dw = Counter(C.wpos[b] for a, b in dbl if C.word[a] == C.word[b])
tot_d = sum(dw.values()); tot_a = sum(allw.values())
print("\nwpos of 2nd rune | doublets | expected if uniform over within-word pairs")
for k in range(1, 9):
    print(f"  {k}: {dw[k]:3d}  {allw[k]*tot_d/tot_a:6.1f}")

# spacing between consecutive doublets vs geometric
gaps = [b2[0] - b1[0] for b1, b2 in zip(dbl, dbl[1:]) if C.seg[b1[0]] == C.seg[b2[0]]]
mean = sum(gaps) / len(gaps)
print(f"\ngaps: n={len(gaps)} mean {mean:.0f} sd {(sum((g-mean)**2 for g in gaps)/len(gaps))**.5:.0f} (geometric would have sd≈mean), min {min(gaps)}")

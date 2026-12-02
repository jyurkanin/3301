"""Collision-rule-aware decoding of a key stream cipher.

Encryption model (per rune): c = E(p, k) with E one of: add (p+k), sub (p-k), beau (k-p), optionally atbash on p first.
Collision rule: if E(p, k_j) == previous cipher rune, the encryptor (sometimes) consumes k_{j+1} instead.
Interrupter: a plaintext F may be written literally, key not advanced (as on solved pages).

Decoding branches at each cipher rune c (prev cipher c0, pointer j):
  A  normal:      p = D(c, k_j),                    j += 1
  B  skip:        p = D(c, k_{j+1}) if E(p,k_j)==c0, j += 2
  L  literal F:   c == F, p = F,                    j unchanged
"""
from lp import N, F

ATB = [28 - i for i in range(N)]

def mk(conv, atbash=False):
    if conv == "add":
        E = lambda p, k: (p + k) % N; D = lambda c, k: (c - k) % N
    elif conv == "sub":
        E = lambda p, k: (p - k) % N; D = lambda c, k: (c + k) % N
    else:
        E = lambda p, k: (k - p) % N; D = lambda c, k: (k - c) % N
    if atbash:
        E0, D0 = E, D
        E = lambda p, k: E0(ATB[p], k); D = lambda c, k: ATB[D0(c, k)]
    return E, D


def greedy(ct, ks, off, E, D, lm, n=40, literal=True):
    """Fast prefilter: pick the locally best branch. Returns mean log-prob."""
    j = off; prev = None; out = []; s = 0.0
    lp_ = lm.lp
    for i in range(min(n, len(ct))):
        c = ct[i]
        cands = [(D(c, ks[j]), 1)]
        if prev is not None:
            p = D(c, ks[j + 1])
            if E(p, ks[j]) == prev: cands.append((p, 2))
        if literal and c == F: cands.append((F, 0))
        if len(cands) == 1:
            p, adv = cands[0]; v = lp_(out[-3:], p)
        else:
            v, p, adv = max((lp_(out[-3:], p), p, adv) for p, adv in cands)
        s += v; out.append(p); j += adv; prev = c
    return s / max(1, len(out))


def beam(ct, ks, off, E, D, lm, width=16, literal=True, penalty_skip=0.0, penalty_lit=0.7):
    """Beam search over branches. Returns (mean logprob, plaintext, branch string)."""
    beams = [(0.0, off, (), "")]  # score, j, plaintext tuple, branch log
    prev = None
    for i, c in enumerate(ct):
        nb = []
        for sc, j, pt, br in beams:
            ctx = pt[-3:]
            p = D(c, ks[j]); nb.append((sc + lm.lp(ctx, p), j + 1, pt + (p,), br + "."))
            if prev is not None:
                p2 = D(c, ks[j + 1])
                if E(p2, ks[j]) == prev:
                    nb.append((sc + lm.lp(ctx, p2) - penalty_skip, j + 2, pt + (p2,), br + "s"))
            if literal and c == F:
                nb.append((sc + lm.lp(ctx, F) - penalty_lit, j, pt + (F,), br + "L"))
        nb.sort(key=lambda x: -x[0])
        # dedupe by (j, last 3 plaintext)
        seen, beams = set(), []
        for b in nb:
            key = (b[1], b[2][-3:])
            if key in seen: continue
            seen.add(key); beams.append(b)
            if len(beams) >= width: break
        prev = c
    sc, j, pt, br = beams[0]
    return sc / len(ct), list(pt), br

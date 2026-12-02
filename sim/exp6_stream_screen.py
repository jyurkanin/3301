"""Experiment 6: screen many candidate key streams with the difference test (and two companion tests), assuming the
collision rule handles the doublets.

For stream S, conventions: c = p + k, c = p - k, c = k - p (Beaufort), each with plain or atbash'd plaintext.
dc law = D_conv(G) with signs per convention. Tests per stream (pooled over unsolved segments, offset band chosen
per segment to favour S):
  T1 diff-LLR: observed pooled LLR vs expectation under S (from simulation) -> z.  Excluded if z < -4.
  T2 key-letter IoC: c = p + k has IoC ~ 1 + (ioc_p-1)(ioc_k-1)/... ; an uneven key leaves the text uneven.
     Simulated directly: we report IoC of simulated cipher vs observed 1.000 ± 0.005.
  T3 period: if the stream is periodic with period <= 1000 it is reported (periodic IoC records exclude <=100).
Plaintext model D: English reference text; ALT model: solved LP plaintext (robustness)."""
import os, sys, random, math
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import ciphers as K

C = Corpus()
UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
eng, _ = english(600000)
rng = random.Random(7)
OFFMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 30
names = sys.argv[3].split(",") if len(sys.argv) > 3 else STREAMS + MORE_STREAMS

def solved_plain():
    out = []
    out += [28 - v for v in C.text(0)] + C.text(2) + [(28 - v + 3) % N for v in C.text(3)] + C.text(4) + C.text(6) + C.text(17)
    return out
LPP = solved_plain()

def dlaw(xs):
    d = Counter(diffs(xs)); t = sum(d.values()); return [d[k] / t for k in range(N)]

D_ENG = dlaw(eng); D_LP = dlaw(LPP)

def conv(D, G, sp, sk):
    P = [0.0] * N
    for a in range(N):
        for b in range(N):
            P[(sp * a + sk * b) % N] += D[a] * G[b]
    s = sum(P[1:]); return [x / s for x in P]

def llr(xs, P):
    d = Counter(diffs(xs)); return sum(d[k] * math.log(max(P[k], 1e-9) * 28) for k in range(1, N))

CONV = {"c=p+k": (1, 1), "c=p-k": (1, -1), "c=k-p": (-1, 1)}
obs_ioc = ioc(C.text(UNSOLVED))

def screen(name):
    ks = stream(name, OFFMAX + 12000)
    per = None
    for t in range(1, 1001):
        if ks[t:t + 3000] == ks[:3000]: per = t; break
    bands = sorted(set([0, 100, 1000, 10000, OFFMAX]) & set(range(OFFMAX + 1)))
    G = {b: dlaw(ks[b:b + 6000]) for b in bands}
    res = {}
    for cname, (sp, sk) in CONV.items():
        for D, dname in ((D_ENG, "eng"), (D_LP, "lp")):
            Ps = [conv(D, G[b], sp, sk) for b in bands]
            obs = sum(max(llr(C.text(s), P) for P in Ps) for s in UNSOLVED)
            res[(cname, dname)] = (obs, Ps)
    # simulate under S with the convention/plaintext model that is most favourable (highest obs - exp ratio) later
    out = []
    for cname, (sp, sk) in CONV.items():
        obs, Ps = res[(cname, "eng")]; obs_lp = res[(cname, "lp")][0]
        sims, iocs = [], []
        for t in range(TRIALS):
            tot = 0.0; txt = []
            for s in UNSOLVED:
                n = len(C.text(s)); st = rng.randrange(len(eng) - n); off = rng.randrange(OFFMAX)
                p = eng[st:st + n]
                key = ks[off:off + 2 * n]
                if sp == -1: p = [(-x) % N for x in p]
                if sk == -1: key = [(-x) % N for x in key]
                x = K.collision_skip(p, key, 0.8, rng)
                tot += max(llr(x, P) for P in Ps); txt += x
            sims.append(tot); iocs.append(ioc(txt))
        m = sum(sims) / TRIALS; sd = (sum((v - m) ** 2 for v in sims) / TRIALS) ** .5 or 1e-9
        mi = sum(iocs) / TRIALS
        out.append((cname, obs, obs_lp, m, sd, (obs - m) / sd, mi))
    return per, out

print(f"observed IoC unsolved = {obs_ioc:.4f}; offsets 0..{OFFMAX}; {TRIALS} sims per convention")
print(f"{'stream':22s} {'period':>6s} {'conv':7s} {'obsLLR':>8s} {'obsLLR(lp)':>10s} {'sim mean':>9s} {'sd':>6s} {'z':>7s} {'simIoC':>7s}  verdict")
for name in names:
    per, rows = screen(name)
    for cname, obs, obs_lp, m, sd, z, mi in rows:
        bad = []
        if z < -4: bad.append("diff-test")
        if abs(mi - obs_ioc) > 0.01: bad.append("IoC")
        if per and per <= 100: bad.append(f"period {per}")
        power = "low power" if m < 15 else ""
        print(f"{name:22s} {str(per or '-'):>6s} {cname:7s} {obs:8.1f} {obs_lp:10.1f} {m:9.1f} {sd:6.1f} {z:7.1f} {mi:7.3f}  "
              f"{'EXCLUDED: ' + ','.join(bad) if bad else 'compatible ' + power}")
    sys.stdout.flush()

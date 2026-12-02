"""Experiment 8: search the unsolved text for stream + collision rule (+ literal F) decryptions.
Starts: each unsolved segment start and each unsolved page start. For each (stream, convention, atbash, start):
greedy prefilter over offsets 0..OFFMAX on 40 runes; top 10 re-scored with the beam decoder over 300 runes.
Writes every (start, stream, conv) best result as a JSON line, and flags hits (beam score > HIT)."""
import os, sys, json, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lp import *
import decoder as Dc

UNSOLVED = [7, 8, 9, 11, 12, 13, 14, 15]
HIT = -2.55
OUT = sys.argv[1]
SEG_OFF = int(sys.argv[2]) if len(sys.argv) > 2 else 50000
PAGE_OFF = int(sys.argv[3]) if len(sys.argv) > 3 else 5000

C = Corpus()
eng, _ = english(700000)
LM = NGram(eng, n=4)


def strided(name, s, n):
    base = stream(name, n * s + 10)
    return base[::s][:n]

STREAM_NAMES = STREAMS + MORE_STREAMS
STRIDED = [("primes", s) for s in (2, 3, 5, 7, 11, 13, 29)]


def get_stream(spec, n):
    if isinstance(spec, tuple): return strided(spec[0], spec[1], n)
    return stream(spec, n)


def starts():
    out = []
    for s in UNSOLVED:
        ix = C.idx(s); out.append(("seg", s, ix[0], ix[-1] + 1, SEG_OFF))
    pages = {}
    for s in UNSOLVED:
        for i in C.idx(s): pages.setdefault(C.page[i], [i, i]); pages[C.page[i]][1] = i
    segstarts = {o[2] for o in out}
    for pg, (a, b) in sorted(pages.items()):
        if a in segstarts or b - a < 60: continue
        out.append(("page", pg, a, C.idx(C.seg[a])[-1] + 1, PAGE_OFF))
    return out


def job(args):
    spec, kind, label, a, b, offmax = args
    ks = get_stream(spec, offmax + 2 * (b - a) + 50)
    ct = C.runes[a:b]
    res = []
    for conv in ("add", "sub", "beau"):
        for atb in (False, True):
            E, D = Dc.mk(conv, atb)
            pre = sorted(((Dc.greedy(ct, ks, o, E, D, LM, 40), o) for o in range(offmax)), reverse=True)[:10]
            best = max((Dc.beam(ct[:300], ks, o, E, D, LM)[0], o) for _, o in pre)
            sc, pt, br = Dc.beam(ct[:300], ks, best[1], E, D, LM)
            res.append(dict(stream=str(spec), kind=kind, label=label, start=a, conv=conv, atbash=atb, offset=best[1],
                            prefilter=round(pre[0][0], 3), beam=round(sc, 3), hit=sc > HIT, text=to_lat(pt[:80])))
    return res


if __name__ == "__main__":
    specs = STREAM_NAMES + STRIDED
    jobs = [(sp, k, l, a, b, off) for sp in specs for (k, l, a, b, off) in starts()]
    print(f"{len(jobs)} jobs", flush=True)
    t = time.time(); best_overall = []
    with Pool(max(1, os.cpu_count() - 1)) as pool, open(OUT, "w") as f:
        for n, res in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
            for r in res:
                f.write(json.dumps(r) + "\n")
                best_overall.append((r["beam"], r))
                if r["hit"]: print("HIT", json.dumps(r), flush=True)
            f.flush()
            if n % 50 == 0: print(f"{n}/{len(jobs)} {time.time()-t:.0f}s", flush=True)
    best_overall.sort(key=lambda x: -x[0])
    print("TOP 10:")
    for s, r in best_overall[:10]: print(json.dumps(r))

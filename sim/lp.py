"""Core helpers: Gematria Primus, transcription parser, English-to-runes, key streams, statistics.

Independent of open-liber-primus code (only its pinned data files are read)."""
import math, random, re
from collections import Counter

TABLE = [("ᚠ", 2, "f"), ("ᚢ", 3, "u"), ("ᚦ", 5, "th"), ("ᚩ", 7, "o"), ("ᚱ", 11, "r"), ("ᚳ", 13, "c"),
         ("ᚷ", 17, "g"), ("ᚹ", 19, "w"), ("ᚻ", 23, "h"), ("ᚾ", 29, "n"), ("ᛁ", 31, "i"), ("ᛄ", 37, "j"),
         ("ᛇ", 41, "eo"), ("ᛈ", 43, "p"), ("ᛉ", 47, "x"), ("ᛋ", 53, "s"), ("ᛏ", 59, "t"), ("ᛒ", 61, "b"),
         ("ᛖ", 67, "e"), ("ᛗ", 71, "m"), ("ᛚ", 73, "l"), ("ᛝ", 79, "ng"), ("ᛟ", 83, "oe"), ("ᛞ", 89, "d"),
         ("ᚪ", 97, "a"), ("ᚫ", 101, "ae"), ("ᚣ", 103, "y"), ("ᛡ", 107, "ia"), ("ᛠ", 109, "ea")]
N = 29
RUNES = [t[0] for t in TABLE]
GP = [t[1] for t in TABLE]
LAT = [t[2] for t in TABLE]
IDX = {r: i for i, r in enumerate(RUNES)}
F = 0

WORD_END = set("-.&$§")
TRANSCRIPTION = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004"
ENGLISH = ["/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"]


class Corpus:
    """runes: list of rune indices. Parallel lists: seg, page, line, word (global word id), wpos (position in word)."""
    def __init__(self, path=TRANSCRIPTION):
        text = open(path, encoding="utf-8").read()
        text = text[text.index("\n\n") + 2:] if text.startswith("Delimiters") else text
        self.runes, self.seg, self.page, self.line, self.word, self.wpos = [], [], [], [], [], []
        seg = page = line = word = 0
        wpos = 0
        started = False
        for ch in text:
            if ch in IDX:
                self.runes.append(IDX[ch]); self.seg.append(seg); self.page.append(page)
                self.line.append(line); self.word.append(word); self.wpos.append(wpos)
                wpos += 1; started = True
            elif ch in WORD_END:
                if wpos: word += 1
                wpos = 0
                if ch == "$" and started: seg += 1
            elif ch == "/":
                line += 1
            elif ch == "%":
                if started: page += 1
                if wpos: word += 1
                wpos = 0; line += 1
        self.nseg = max(self.seg) + 1

    def idx(self, segs):
        segs = set([segs] if isinstance(segs, int) else segs)
        return [i for i, s in enumerate(self.seg) if s in segs]

    def text(self, segs):
        return [self.runes[i] for i in self.idx(segs)]


def to_lat(xs):
    return "".join(LAT[x] for x in xs)


_READ = sorted([(t[2], i) for i, t in enumerate(TABLE)] + [("v", 1), ("k", 5), ("z", 15), ("q", 5), ("io", 27), ("ing", 21)],
               key=lambda x: -len(x[0]))


def word_runes(w):
    w = w.replace("qu", "cw")
    out, k = [], 0
    while k < len(w):
        for r, i in _READ:
            if w.startswith(r, k):
                out.append(i); k += len(r); break
        else:
            k += 1
    return out


def english(max_runes=None):
    """English reference text as (runes, word_ids). Gutenberg header/footer stripped."""
    runes, words = [], []
    wid = 0
    for p in ENGLISH:
        t = open(p, encoding="utf-8", errors="ignore").read()
        a = t.find("*** START"); b = t.find("*** END")
        t = t[t.find("\n", a) + 1 if a >= 0 else 0: b if b > 0 else None]
        for w in re.findall(r"[a-z]+", t.lower()):
            r = word_runes(w)
            if not r: continue
            runes.extend(r); words.extend([wid] * len(r)); wid += 1
            if max_runes and len(runes) >= max_runes: return runes, words
    return runes, words


# ---------------- key streams ----------------
def primes(n):
    out, lim = [], max(100, int(n * (math.log(n + 2) + math.log(math.log(n + 3)) + 3)))
    sieve = bytearray([1]) * (lim + 1); sieve[0:2] = b"\x00\x00"
    for i in range(2, int(lim ** .5) + 1):
        if sieve[i]: sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    for i in range(lim + 1):
        if sieve[i]:
            out.append(i)
            if len(out) >= n: break
    return out


def stream(name, n):
    if name == "primes": return [p % N for p in primes(n)]
    if name == "totient": return [(p - 1) % N for p in primes(n)]
    if name == "naturals": return [i % N for i in range(n)]
    if name == "naturals1": return [(i + 1) % N for i in range(n)]
    if name == "fib":
        a, b, out = 0, 1, []
        for _ in range(n): out.append(a); a, b = b, (a + b) % N
        return out
    if name == "gp_cycle": return [GP[i % N] % N for i in range(n)]
    if name == "squares": return [(i * i) % N for i in range(n)]
    if name == "triangular": return [(i * (i + 1) // 2) % N for i in range(n)]
    if name == "pi":
        # digits of pi via spigot
        q, r, t, k, m, x, out = 1, 0, 1, 1, 3, 3, []
        while len(out) < n:
            if 4 * q + r - t < m * t:
                out.append(m); q, r, t, k, m, x = 10 * q, 10 * (r - m * t), t, k, (10 * (3 * q + r)) // t - 10 * m, x
            else:
                q, r, t, k, m, x = q * k, (2 * q + r) * x, t * x, k + 1, (q * (7 * k + 2) + r * x) // (t * x), x + 2
        return out
    ext = _extra_stream(name, n)
    if ext is not None: return ext
    raise KeyError(name)


def _sieve_arith(lim):
    """phi, sigma, d(n), omega for n < lim."""
    phi = list(range(lim)); sig = [0] * lim; dn = [0] * lim
    for i in range(2, lim):
        if phi[i] == i:
            for j in range(i, lim, i): phi[j] -= phi[j] // i
    for i in range(1, lim):
        for j in range(i, lim, i): sig[j] += i; dn[j] += 1
    return phi, sig, dn


def _extra_stream(name, n):
    if name in ("phi_n", "sigma_n", "divcount_n"):
        lim = n + 2
        phi, sig, dn = _sieve_arith(lim)
        arr = {"phi_n": phi, "sigma_n": sig, "divcount_n": dn}[name]
        return [arr[i] % N for i in range(1, n + 1)]
    if name == "prime_cumsum":
        out, s = [], 0
        for p in primes(n): s += p; out.append(s % N)
        return out
    if name == "prime_indexed_primes":
        ps = primes(n * 2 + 100)
        big = primes(ps[n] + 1) if ps[n] + 1 > len(ps) else ps
        return [big[ps[i] - 1] % N for i in range(n)]
    if name == "primes_sq": return [(p * p) % N for p in primes(n)]
    if name == "n_times_prime": return [((i + 1) * p) % N for i, p in enumerate(primes(n))]
    if name == "prime_plus_n": return [(p + i) % N for i, p in enumerate(primes(n))]
    if name == "pow3301": return [pow(3301, i, N) for i in range(n)]
    if name == "lucas":
        a, b, out = 2, 1, []
        for _ in range(n): out.append(a); a, b = b, (a + b) % N
        return out
    if name == "composites":
        ps = set(primes(n * 2)); out, x = [], 4
        while len(out) < n:
            if x not in ps: out.append(x % N)
            x += 1
        return out
    if name == "primes_mod_gp":  # prime -> rune index whose GP value it is, else prime mod 29
        return [p % N for p in primes(n)]
    if name == "prime_gaps":
        ps = primes(n + 1); return [(ps[i + 1] - ps[i]) % N for i in range(n)]
    if name == "pi_n":  # prime counting
        ps = primes(n); out, k = [], 0; pset = set(ps)
        for x in range(1, n + 1):
            if x in pset: k += 1
            out.append(k % N)
        return out
    return None


STREAMS = ["primes", "totient", "naturals", "naturals1", "fib", "gp_cycle", "squares", "triangular", "pi"]
MORE_STREAMS = ["phi_n", "sigma_n", "divcount_n", "prime_cumsum", "prime_indexed_primes", "primes_sq", "n_times_prime",
                "prime_plus_n", "pow3301", "lucas", "composites", "prime_gaps", "pi_n"]


# ---------------- statistics ----------------
def ioc(xs):
    c = Counter(xs); n = len(xs)
    return N * sum(v * (v - 1) for v in c.values()) / (n * (n - 1)) if n > 1 else 0


def lag_rate(xs, lag=1):
    m = len(xs) - lag
    return sum(xs[i] == xs[i + lag] for i in range(m)) / m if m > 0 else 0


def diffs(xs):
    return [(xs[i + 1] - xs[i]) % N for i in range(len(xs) - 1)]


def chi2_uniform(counts, n_cells=N):
    tot = sum(counts.get(k, 0) for k in range(n_cells))
    e = tot / n_cells
    return sum((counts.get(k, 0) - e) ** 2 / e for k in range(n_cells))


class NGram:
    """Rune n-gram log-prob model (add-k smoothing), for scoring candidate plaintext."""
    def __init__(self, runes, n=4, k=0.5):
        self.n = n; self.k = k
        self.c = [Counter() for _ in range(n + 1)]
        for order in range(1, n + 1):
            c = self.c[order]
            for i in range(len(runes) - order + 1):
                c[tuple(runes[i:i + order])] += 1
        self.total = len(runes)
        self.cache = {}

    def lp(self, ctx, x):
        ctx = tuple(ctx[-(self.n - 1):]) if self.n > 1 else ()
        key = ctx + (x,)
        v = self.cache.get(key)
        if v is None:
            num = self.c[len(key)][key] + self.k
            den = (self.c[len(ctx)][ctx] if ctx else self.total) + self.k * N
            v = math.log(num / den); self.cache[key] = v
        return v

    def score(self, xs):
        """mean log-prob per rune"""
        s = 0.0
        for i in range(len(xs)):
            s += self.lp(xs[max(0, i - self.n + 1):i], xs[i])
        return s / max(1, len(xs))

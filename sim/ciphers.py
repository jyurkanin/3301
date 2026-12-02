"""Encryption families for simulation. Each takes plaintext runes (list of 0..28) and returns ciphertext runes.
Convention: c = p + k (mod 29) unless noted. rng: random.Random."""
from lp import N, GP, stream


def vig_stream(p, key, rng=None):
    return [(x + key[i]) % N for i, x in enumerate(p)]


def collision_skip(p, key, q=1.0, rng=None, max_retry=50):
    """If c would equal the previous cipher rune, advance the key (consume next value) and re-encrypt;
    the rule fires with probability q. Returns cipher; key pointer advances by 1 per rune plus 1 per retry."""
    out, j, prev = [], 0, None
    for x in p:
        c = (x + key[j]) % N
        tries = 0
        while prev is not None and c == prev and tries < max_retry and (q >= 1 or rng.random() < q):
            j += 1; tries += 1; c = (x + key[j]) % N
            if q < 1: break  # probabilistic: decide once
        out.append(c); prev = c; j += 1
    return out


def collision_single_retry(p, key, rng=None):
    """Retry once only; a second collision stays."""
    out, j, prev = [], 0, None
    for x in p:
        c = (x + key[j]) % N
        if prev is not None and c == prev:
            j += 1; c = (x + key[j]) % N
        out.append(c); prev = c; j += 1
    return out


def collision_add_one(p, key, rng=None):
    """On collision, add 1 instead of consuming key (would put the deficit's mass on d=1)."""
    out, prev = [], None
    for i, x in enumerate(p):
        c = (x + key[i]) % N
        if prev is not None and c == prev: c = (c + 1) % N
        out.append(c); prev = c
    return out


def slow_second_layer(p, key, rng=None, trigger=frozenset()):
    """Layer 1: deterministic collision-skip with stream key. Layer 2: add a second key value that only changes
    when the plaintext rune is in `trigger` (Alberti-like disk turned on certain letters)."""
    c1 = collision_skip(p, key, 1.0, rng)
    out, k2 = [], 0
    for x, c in zip(p, c1):
        if x in trigger: k2 = rng.randrange(N)
        out.append((c + k2) % N)
    return out


def ct_autokey_stream(p, key, rng=None):
    """c_i = p_i + c_{i-1} + k_i (chain)."""
    out, prev = [], 0
    for i, x in enumerate(p):
        c = (x + prev + key[i]) % N; out.append(c); prev = c
    return out


def pt_autokey_prime(p, key, rng=None):
    """c_i = p_i + GP(p_{i-1}) + k_i"""
    out, prevp = [], 0
    for i, x in enumerate(p):
        out.append((x + GP[prevp] + key[i]) % N); prevp = x
    return out


def random_key(n, rng):
    return [rng.randrange(N) for _ in range(n)]

# Attempts

## Third parties
Mostly from `open-liber-primus/records/` (snapshot 2026-12). All results were negative unless noted.

| Who | What | Result |
|---|---|---|
| Community (2014+) | Shifts, Atbash, and Vigenère with themed keys (DIVINITY, CIRCUMFERENCE, Cicada vocabulary) | Nothing beyond segs 0–6, 16, 17 |
| open-liber-primus | Every Vigenère key of length 1–4 plus themed word lists, all segments | Dead end |
| open-liber-primus | Primes, totients, Fibonacci and naturals as streams, offsets 0–200 (± direction); brute force to 16,000 in progress | Dead end |
| open-liber-primus | Class tests: Vigenère 1–60, Quagmire 1–20, autokey (plain/cipher/mixed), chain keys, Gromark, order-2 recurrences | Ruled out (see facts.md) |
| open-liber-primus | Proof that any plaintext-independent key can't make the doublet deficit (segs 7–15 together) | Closes that whole branch |
| open-liber-primus | Rule-aware decoder (`retry` on collision) and stream searches under the rule | **Open / in progress**: main lead |
| micheloosterhof/aldegonde | Mod-28 math sequences as keys (54k tests); Parable and transcription as running keys; windowed integer key streams | Noise (max IoC 1.003; best z within chance) |
| Leo-Y-Zhang | Chain ciphers with sequence keys | IoC ≈ 1.0 everywhere |
| Dukotah | Key resets per page/line/section, offsets ≤ 200 | Nothing crossed threshold |
| relikd (LiberPrayground) | Interrupter patterns (F-skip variants) with autokey | Mostly flat; small unexplained bumps on segs 7–8 (IoC > 1.1) that weren't reproduced without interrupters |
| murphyaidanbusiness-ux | Totient stream with collision-skip (one span); period-13 on pages 68–69 | Null; period 13 inconclusive (low power) |
| Dauriel | Analytic bounds: Gromark, mixed-alphabet autokey, periodic Quagmire | Excluded |
| RiskAverseTech/cicada-ioc | Pre-registered tests: no shared keystream between sections at any alignment ≤ 200 | Negative |
| Discord solver (issue #299) | Alberti-disk reading of the last pages | Unpublished; can't be replayed |

## Mine (Claude)
My own code, independent of the repo's code; it reads only the pinned transcription and the English reference texts.
- `sim/` (Python): the early experiments.
- `cpp/` (C++): everything since.
- "Excluded" means the result is inconsistent with the observed text at the stated significance.

### Statistics
| # | What | Result |
|---|---|---|
| 1 | Doublet deficit inside words vs across separators; full difference histogram (`sim/exp1`) | Same deficit inside words (0.18×) and across (0.23×); the missing d = 0 mass is spread evenly over d = 1..28 (χ² 34/27 df). The rule acts on the continuous rune stream, and "+1 on collision" is out |
| 2 | Are the surviving doublets periodic, or tied to words, lines, pages? (`sim/exp2`) | No: nothing survives correction for 60 periods, only 4 across line breaks (≈20 expected), spacing geometric, no rune or F bias |
| 3 | Simulator: 15 cipher families encrypting real English, compared with the unsolved signature (`sim/exp3`) | Collision rule with q ≈ 0.78–0.80 reproduces the doublet rate. Single retry, +1 fix, chain and autokey fail |
| 4 | **Difference test** of prime/totient streams (`sim/exp4`, `exp5`) | **Excluded**, with or without the collision rule, offsets ≤ 10⁶, all 4 sign conventions. Pooled LLR −34 vs a minimum of +7 in 200 simulations; on their own, segments 8, 11, 13, 14 and 15 are excluded at p ≤ 0.005 |
| 5 | Difference/IoC screen of 22 streams × 3 conventions (`sim/exp6`) | Excluded: naturals, Fibonacci, Lucas, GP cycle, 3301ⁿ, primes + n, prime gaps, composites, π(n), divisor count, squares, triangular, π digits. Compatible: φ(n), σ(n), prime/totient cumulative sums, prime-indexed primes, n·pₙ |
| 6 | English running key + collision rule, by the difference test (`sim/exp9`) | Excluded for c = p + k (z −5.8); disfavoured for c = p − k and c = k − p (z ≈ −3.3) |
| 7 | **Word lengths** (`cpp/stats`, `cpp/chunkvar`) | **Anomaly.** Unsolved mean 4.43 runes/word vs 4.01 for solved pages and English. 2-rune words are 15.9% vs 24.8%. Across 64 chunks of 2,926 English words, the mean never exceeds 4.26 and the 2-rune share never drops below 21.8% (≈8σ). Present in every unsolved segment (4.31–4.56) |
| 8 | Word-length models (`cpp/nullfit`, `cpp/spellfit`) | No change: χ² 185 (14 df). No TH rune (T+H): 95. No digraph runes: 65. Dropped separators: 133. One null in a word w.p. 0.38: **47** (best, still imperfect) |
| 9 | Null-insertion simulation: doublet-free cipher, then nulls (`cpp/nullsim`) | One null in ~38% of words, at a random position, reproduces **both** the doublet residual (0.175 inside words / 0.167 across vs observed 0.18 / 0.23) and the longer words (4.34 vs 4.43). Nulls at word end or start are excluded (across-word ratio would be 0.36–0.39) |

### Decryption searches (all validated first on planted English; real plaintext scores ≈ −2.0, noise ≈ −3.1 to −3.6)
| # | What | Result |
|---|---|---|
| S1 | Python: 29 streams × 6 conventions (add/sub/Beaufort, ± Atbash) × every unsolved segment start (offsets ≤ 50k) and page start (≤ 5k); collision rule + literal F (`sim/exp8`) | 9,744 configs, **no hits** (best −3.28 = noise) |
| S2 | C++: 20 streams (incl. φ(n), σ(n), cumulative sums, prime-indexed primes, primes every s-th term) × 6 conventions; segment starts ≤ 10⁶, page starts ≤ 10⁵ (`cpp/search`) | 6,720 configs, **no hits** (best −3.23) |
| S3 | C++: the S2 setup plus null runes (≤ 1 per word; nulls with or without a key step); segment starts ≤ 2·10⁵, page starts ≤ 2·10⁴; 14 streams (`cpp/nullsearch`). Validated: planted text with 20–33 nulls recovered | 9,408 configs, **no hits** (best on a segment start −3.01 ≈ noise; −2.80 only on 76–91-rune page tails, gibberish) |

### What the null results mean
None of the tested number streams, from any tested start, decrypts any unsolved segment or page start under the collision rule, with or without nulls or literal F. Either:
- the key is not one of these streams, or not at these offsets; or
- the structure differs: per-line resets, a mixed alphabet, transposition, a different null rule; or
- the word-length anomaly has a different cause, e.g. a plaintext that isn't ordinary English.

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
None yet. The tools in the submodule (`bin/olp`) haven't been run here yet: auto-mode blocked running the repo's code, so the transcription isn't fetched.

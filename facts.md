# Facts: the undeciphered Liber Primus

Segment numbers follow the `open-liber-primus` submodule (rtkd/iddqd transcription, 72 pages, 18 segments). They are not the community's LP page numbers. Facts marked **[sim]** are my own results, reproducible with `sim/` or `cpp/`; see attempts.md.

## Scope
- 15,933 runes total. Unsolved: segments 7–15, **12,956 runes** (~81%).
- Solved: segments 0–6, 16 ("An End"), and 17 ("Parable").
- Segment 10 is tiny (9 runes) and is followed by a 4×4 number grid (page 30).
  - **[sim]** Fully verified (`cpp/grid`): read clockwise in a spiral from 3299, every cell is |3301 − p_k|.
  - The prime indices are k = 1, 2, 3, 4, 6, 9, 14, …, 611, 988; the steps between them are the Fibonacci numbers.
  - The last two cells (k = 611, 988) need the absolute value.
- Other number blocks:
  - Segment 6 (solved): a 5×5 square whose rows, columns and diagonals all sum to 3301.
  - Segment 2 (solved): a gematria square summing to 1033.
  - Segment 14: an unencrypted numbered list 1–5.
  - Segment 15 (pages 64–65): a block of two-character tokens (digit 0–4 plus a letter or digit), possibly base-60 data.
  - Segment 9: a lone "7".
- Alphabet: Gematria Primus. 29 runes, each paired with a letter/digraph and a prime from 2 to 109. Arithmetic is mod 29.
- Word, sentence, line and page separators survive encryption, so word lengths are visible.

## Statistics (unsolved segments)
- **Flat frequencies.** IoC ≈ 0.99–1.00 (normalized; English ≈ 1.7+). Indistinguishable from uniform.
- **Missing doublets.** A rune is followed by itself 86 times in 12,956 runes; ~447 are expected by chance (0.19× the expected rate).
  - Only lag 1 is affected. Lags 2–30 are at chance.
  - Solved pages (including Vigenère and totient sections) show the normal rate.
  - Every unsolved segment shows it separately (each p ≈ 0.001, except the tiny segment 10).
- **[sim] The deficit ignores word structure.** Doublets drop to 0.18× inside words and to 0.23× across word separators. Across line breaks there are 4 (about 20 expected), and across page breaks 0. So the rule acts on the continuous rune stream.
- **[sim] The missing doublets are spread evenly.** The rune-to-rune difference d = c[i+1] − c[i] has its mass at d = 0 removed and spread evenly over d = 1..28 (χ² = 34, 27 df). Nothing piles up at d = ±1, so a "+1 on collision" fix is ruled out.
- **[sim] Equality is the only neighbour relation being avoided.** Neighbour sums (c[i] + c[i+1]) are flat.
- **[sim] The 86 surviving doublets look random.** Spacing is geometric, there's no periodicity mod 2–60 from the segment, page or global start, and no bias toward a particular rune, F, or word position.
- **No neighbour information.** Adjacent runes don't predict each other beyond the doublet rule.
- **No period.** No repeating-key signal up to period 100, including after undoing a chain/differencing.
- A held cipher alphabet (Alberti-style) could last at most ~2 runes.

## What this rules out (on segments 7–15 together)
- Any key that **ignores the plaintext** with no rule: repeating Vigenère, running key (any text), number streams, order-2 recurrences, and 29-position cipher disks. A plaintext-independent key cannot suppress doublets.
- Transposition alone (it would keep English's uneven frequencies).
- Plaintext autokey and ciphertext autokey, including with fixed mixed alphabets.
- Chain ciphers with a plaintext-independent key.
- Gromark/digit keys, and Quagmire with periods ≤ 100.
- Short repeating keys (4–13) even under a "skip on collision" rule.
- **[sim] Prime and totient streams, with or without the collision rule** (the repo's main lead), at any start ≤ 10⁶ and in all four sign conventions (±p ± k):
  - Prime gaps are small even numbers, so consecutive key values differ unevenly, and that shows up in the ciphertext's rune-to-rune differences.
  - Pooled likelihood-ratio test: observed −34, against a minimum of +7 over 200 simulations with that stream.
  - Excluded on their own in segments 8, 11, 13, 14 and 15. Segments 7, 9 and 12 are too short to decide.
  - Since φ(p) = p − 1, the totient and prime streams have identical differences, so this test covers both.
- **[sim] Same test also excludes:** primes + n, prime gaps, composites, π(n), naturals, Fibonacci, Lucas, the GP-value cycle, 3301ⁿ, digits of π, the divisor count, squares and triangular numbers (the last two by their uneven key letters, IoC ≈ 1.025).
- **[sim] English running key + collision rule** is excluded for c = p + k (z = −5.8) and disfavoured for c = p − k and c = k − p (z ≈ −3.3).

## Still open
- **Text-dependent key** (the main lead). Example: a "collision rule" where, if the next cipher rune would equal the previous one, the key advances and re-encrypts about 4 times in 5. Simulation reproduces the doublet rate at q ≈ 0.78–0.80.
  - **[sim] The key itself must have near-uniform first differences mod 29.** Streams that pass:
    - φ(n), σ(n), cumulative sums of primes or totients, prime-indexed primes, n·pₙ, primes taken every s-th term
    - pseudo-random keys
  - **[sim]** The decryption search of these under the rule found nothing, with or without nulls (see attempts.md S1–S3).
- **[sim] Words are too long.** Unsolved words average 4.43 runes against 4.01 for solved pages and English, and only 15.9% are 2-rune words against 24.8%. That's ≈8σ outside the variation between 2,926-word chunks of English, and it holds in every unsolved segment.
  - **Best explanation so far: nulls.** One random rune inserted in ~38% of words, at a random position, after a doublet-free encryption.
  - It explains **both** anomalies at once: the 19% residual doublets (simulated 0.175 inside words / 0.167 across) and the extra length (simulated 4.34).
  - Alternatives fit worse: a probabilistic collision rule leaves word length unchanged; dropped separators χ² 133; no TH rune χ² 95.
  - The fit is still imperfect (χ² 47, 14 df), so the true mechanism may differ in detail. One example: more nulls in longer words.
- Other ways ~80% (not 100%) of doublets could be avoided: a probabilistic or sloppy rule, or a second, slowly changing key layer.
- A mixed alphabet applied **before** the key, chosen to make one step rare.
- Transposition combined with a key.
- Disks with 30 or 31 positions. Recurrences with three or more terms.
- A different cipher per section. The solved sections each used a different method, though all unsolved sections share the doublet signature.

# Facts: the undeciphered Liber Primus

Segment numbers follow the `open-liber-primus` submodule (rtkd/iddqd transcription, 72 pages, 18 segments). They are not the community's LP page numbers.

## Scope
- 15,933 runes total. Unsolved: segments 7–15, **12,956 runes** (~81%).
- Solved: segments 0–6, 16 ("An End"), and 17 ("Parable").
- Segment 10 is tiny and is followed by a number grid (|3301 − pₖ| with Fibonacci-stepped k, laid out as a spiral).
- Alphabet: Gematria Primus. 29 runes, each paired with a letter/digraph and a prime from 2 to 109. Arithmetic is mod 29.
- Word, sentence, line and page separators survive encryption, so word lengths are visible.

## Statistics (unsolved segments)
- **Flat frequencies.** IoC ≈ 0.99–1.00 (normalized; English ≈ 1.7+). Indistinguishable from uniform.
- **Missing doublets.** A rune is followed by itself 86 times in 12,956 runes; ~447 are expected by chance (about ⅕ of the expected rate).
  - Only lag 1 is affected. Lags 2–30 are at chance.
  - Solved pages (including Vigenère and totient sections) show the normal rate.
- **No neighbour information.** Adjacent runes don't predict each other beyond the doublet rule.
- **No period.** No repeating-key signal up to period 100, including after undoing a chain/differencing.
- A held cipher alphabet (Alberti-style) could last at most ~2 runes.

## What this rules out (on segments 7–15 together)
- Any key that **ignores the plaintext**: repeating Vigenère, running key (any text), number streams (primes, totients, Fibonacci…), order-2 recurrences, and 29-position cipher disks. A plaintext-independent key cannot suppress doublets.
- Transposition alone (it would keep English's uneven frequencies).
- Plaintext autokey and ciphertext autokey, including with fixed mixed alphabets.
- Chain ciphers with a plaintext-independent key.
- Gromark/digit keys, and Quagmire with periods ≤ 100.
- Short repeating keys (4–13) even under a "skip on collision" rule.

## Still open
- **Text-dependent key** (the main lead). Example: a "collision rule" where, if the next cipher rune would equal the previous one, the key advances and re-encrypts about 4 times in 5. This reproduces the doublet rate.
  - Prime and totient streams under this rule fit both the doublet count and the flat IoC on every section.
- A mixed alphabet applied **before** the key, chosen to make one step rare.
- Transposition combined with a key.
- Disks with 30 or 31 positions. Recurrences with three or more terms.
- A different cipher per section. The solved sections each used a different method.

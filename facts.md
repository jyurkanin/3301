# Facts: the undeciphered Liber Primus

Segment numbers follow the `open-liber-primus` submodule (rtkd/iddqd transcription, 72 pages, 18 segments). They are not the community's LP page numbers. Facts marked **[sim]** are my own results, reproducible with `sim/` or `cpp/`; see attempts.md.

## Scope
- 15,933 runes total. Unsolved: segments 7–15, **12,956 runes** (~81%).
- Solved: segments 0–6, 16 ("An End"), and 17 ("Parable").
- Segment 10 is tiny (9 runes) and is followed by a 4×4 number grid (page 30).
  - **[sim]** Fully verified (`cpp/grid`): read clockwise in a spiral from 3299, every cell is |3301 − p_k|.
  - The prime indices are k = 1, 2, 3, 4, 6, 9, 14, …, 611, 988; the steps between them are the Fibonacci numbers.
  - Equivalently k − 1 = 0, 1, 2, 3, 5, 8, 13, 21, …, 987: the Fibonacci numbers. The first eight grid primes (2, 3, 5, 7, 13, 23, 43, 79) are the Gematria Primus values of runes 0, 1, 2, 3, 5, 8, 13, 21 (F U TH O C H P NG).
  - **[sim]** Tested as a key in many forms, as text positions, and with segment 10 as its caption: nothing (attempts.md G2–G7).
  - The last two cells (k = 611, 988) need the absolute value.
- Other number blocks:
  - Segment 6 (solved): a 5×5 square whose rows, columns and diagonals all sum to 3301.
  - Segment 2 (solved): a gematria square summing to 1033.
  - Segment 14: an unencrypted numbered list 1–5.
  - Segment 15 (pages 64–65): a block of two-character tokens (digit 0–4 plus a letter or digit), possibly base-60 data.
  - Segment 9: a lone "7".
  - Segment 14 has a cuneiform running header on every page (scans): Babylonian numerals 17,13 and 55,1 = 1033 and 3301 (community reading). Keys generated from these two numbers give nothing (attempts N33).
- Alphabet: Gematria Primus. 29 runes, each paired with a letter/digraph and a prime from 2 to 109. Arithmetic is mod 29.
- Word, sentence, line and page separators survive encryption, so word lengths are visible.
- **[sim] The transcription matches the scans** (`cpp/ocr`): 98% of unsolved runes aligned glyph-for-glyph with no errors (attempts OCR1).
- **[sim] Image 05 ("Some Wisdom", the 1033 square page) is a near-palindrome file**: the JPEG followed by the byte-reversal of (JPEG + the 1033 square as hex text). Deliberate structure, but its numbers are the known square. Image 10 is scans 10–13 joined end to end. No other scan carries extra data, comments or unusual tables (attempts IMG2).
- **[sim] Commas are almost absent from the unsolved pages.** The scans show a 3-dot comma mark (written "-" in the transcription). Solved pages have about as many commas as periods; the unsolved pages have 5 commas against ~135 periods (attempts OCR2).
- **[sim] One 5-dot figure appears three times**: end of segment 8 (p22), mirrored top-to-bottom at the start of segment 12 (p38), and mirrored left-to-right on "An End" (p71) (attempts DOT1). Reading the unsolved text mirrored (per-line or line-order reversal) gives nothing with the tested streams (FLIP1).
- **[sim] Red runes are section titles** (as on the solved pages). The unsolved part has ~15 encrypted titles; segment 10 (page 30) is one of them, framed by dot blocks like the title on page 22. Page 68 has a whole red paragraph. Title word lengths are in attempts RED1.

## Statistics (unsolved segments)
- **Flat frequencies.** IoC ≈ 0.99–1.00 (normalized; English ≈ 1.7+). Indistinguishable from uniform.
- **Missing doublets.** A rune is followed by itself 86 times in 12,956 runes; ~447 are expected by chance (0.19× the expected rate).
  - Only lag 1 is affected. Lags 2–30 are at chance.
  - Solved pages (including Vigenère and totient sections) show the normal rate.
  - Every unsolved segment shows it separately (each p ≈ 0.001, except the tiny segment 10).
  - **[sim] The unsolved segments are statistically one process.** Leak rate, word length, 2-rune word share and IoC are all consistent across segments.
- **[sim] The deficit ignores word structure.** Doublets drop to 0.18× inside words and to 0.23× across word separators. Across line breaks there are 4 (about 20 expected), and across page breaks 0. So the rule acts on the continuous rune stream.
- **[sim] So the ciphertext is in the order the rule saw.** Any transposition of the ciphertext, of runes or of whole words, brings doublets back to the random level (86 → ~440 for runes, ~165 for words; attempts BP1). A permutation step, if there is one, came before encryption and can only be undone after decrypting.
- **[sim] The missing doublets are spread evenly.** The rune-to-rune difference d = c[i+1] − c[i] has its mass at d = 0 removed and spread evenly over d = 1..28 (χ² = 34, 27 df). Nothing piles up at d = ±1, so a "+1 on collision" fix is ruled out.
- **[sim] Equality is the only neighbour relation being avoided.** Neighbour sums (c[i] + c[i+1]) are flat.
- **[sim] The 86 surviving doublets look random.** Spacing is geometric, there's no periodicity mod 2–60 from the segment, page or global start, and no bias toward a particular rune, F, or word position.
- **[sim] The key is not English text added directly** (attempts RK1). An English running key gives the ciphertext an IoC of 1.04–1.05 under any sign, with or without fillers; the pages read 1.000 (z −8 to −12). At most ~20% of the key can be English-like. So either the key is flat (numbers, hashes, random) or a feedback step flattens the output. This also rules out the running-key explanation of the S excess. With one cipher-feedback term at any lag ≤ 30 the added key is flat too (RK2). Flat key classes tried under the filler-aware decoder (E56D1–D5): every offset of 12 books, the LP text and number streams, forwards and backwards; 46 sources built from the number clues; SHA-512, SHA-256, SHA-1, MD5 and SHA3-512 keystreams of 5,622 solved-text passphrases (E56D5, E56D7); the three mirrored readings of the cipher (E56D4) and running sums of every source (E56D6); 34 constant and number-theory streams (CONST1); seeded generators: mt19937 (two reductions; seeds to 2^22, page restarts to 2^20), Python 3 random, glibc rand (to 2^26), mt19937 mod 29 to 2^26, Java Random, MSVC rand, Python 2 random and numpy RandomState (to 2^24); and Unix-time seeds 2012-01 to 2014-02 for glibc rand, mt19937 mod 29, Python 3 and Python 2 random (PRNG1–4). All null. The decoder finds planted English in 60/60 power tests (E56P1), also when fillers consume key values (E56P2, 29/30). Further: order-2 recurrence keys on adjacent lags are excluded (LRS1); a secret alphabet σ with non-consuming fillers is null for number streams, constants and the book (M1F; the original M1 had no power against such fillers); fillers, if real, are flat (at most ~4% of runes can be plaintext in the clear, FK1).
- **Word-internal echoes (community finding, replicated here).** Inside words, runes 5 apart are equal 102 times (71.6 expected) and runes 6 apart satisfy c[i+6] = 24 − 2c[i] (mod 29) 77 times (43.6 expected). Neither holds across word boundaries. Allowing for the choice of lag and map, p ≈ 0.06 (attempts WL5, ECHO1). **[sim]** The lag-6 relation is one law spread evenly over all 29 runes (χ² 33.8, 28 df); the lag-5 excess is carried most by S (11 vs 2.5), then P and A (attempts ECX1). **[sim]** The lag-5 echo comes in runs (8 words with 2–3 runes repeated 5 later, often at the word start; L5R1), but a rebuild of the community model E56w+n (English plaintext, gated echo, fillers) gives the same runs, so they add no evidence beyond the echo itself. That model still fails the S count (4.1 vs 11; attempts E56S1). Under it, the 3-rune run word S-D-NG-G-L-S-D-NG (p66) would need a rare plaintext such as BEDAUBED (attempts E56C1).
- **[sim] The word breaks are cipher units, not English words in order.** The echoes vanish when the breaks are moved (p ≈ 0.001), so the breaks are real for the cipher. But consecutive word lengths are uncorrelated (−0.008 ± 0.018), where English and Cicada's solved text give −0.09 to −0.12 (short and long words alternate). Nulls don't remove that; shuffled word order or breaks unrelated to the plaintext do. The solved section, by contrast, behaves like English on every one of these measures (attempts SPACE1–2).
- **No neighbour information.** Adjacent runes don't predict each other beyond the doublet rule.
- **No period.** No repeating-key signal up to period 100, including after undoing a chain/differencing. **[sim]** Repeated cipher 5-grams extend this to any key of period ≲ 1000 (`cpp/ngramrep`).
- A held cipher alphabet (Alberti-style) could last at most ~2 runes.

## What this rules out (on segments 7–15 together)
- Any key that **ignores the plaintext** with no rule: repeating Vigenère, running key (any text), number streams, order-2 recurrences, and 29-position cipher disks. A plaintext-independent key cannot suppress doublets.
- Transposition alone (it would keep English's uneven frequencies).
- Plaintext autokey and ciphertext autokey, including with fixed mixed alphabets. **[sim]** Ciphertext autokey is excluded at every lag up to 6,000 (attempts LAG1).
- Chain ciphers with a plaintext-independent key.
- Gromark/digit keys, and Quagmire with periods ≤ 100.
- Short repeating keys (4–13) even under a "skip on collision" rule. **[sim]** Any repeating key of period ≲ 700 under the leaky rule, even after a plaintext transposition (attempts SLIP1–2).
- **[sim] Prime and totient streams, with or without the collision rule** (the repo's main lead), at any start ≤ 10⁶ and in all four sign conventions (±p ± k):
  - Prime gaps are small even numbers, so consecutive key values differ unevenly, and that shows up in the ciphertext's rune-to-rune differences.
  - Pooled likelihood-ratio test: observed −34, against a minimum of +7 over 200 simulations with that stream.
  - Excluded on their own in segments 8, 11, 13, 14 and 15. Segments 7, 9 and 12 are too short to decide.
  - Since φ(p) = p − 1, the totient and prime streams have identical differences, so this test covers both.
- **[sim] Same test also excludes:** primes + n, prime gaps, composites, π(n), naturals, Fibonacci, Lucas, the GP-value cycle, 3301ⁿ, digits of π, the divisor count, squares and triangular numbers (the last two by their uneven key letters, IoC ≈ 1.025).
- **[sim] Any key that is natural-language text** (running key from any English book, plain, Atbash or as GP primes; plaintext autokey at any lag), in all three conventions and with the collision rule: the cipher would keep a unigram bias (χ² ≈ 600) but the observed text is flat (χ² 26, the random-key level). Excluded at z ≈ −7 to −13.
- **[sim] A key constant within each word (one shift per word, any secret alphabet) is excluded too** (attempts WS1).
- **[sim] Any key that restarts at every word** (whatever the key): repeated cipher words are at the level of random runes, so identical plaintext words never encrypt identically.
- **[sim] Word numbers keyed by the 3301 square** (attempts WSUM1, WSK1–10): each word replaced by a number (GP sum or product, index sums, Atbash sums, place value in base 29, first/last rune, length), then decrypted with keys built from the 3301 square: cells in ~30 read orders at every phase; primes, totients, every c-th prime and multiples from each cell; running totals; decimal digits; the square as a Hill matrix; multiplication and exponentiation mod 29 / 1033 / 3301; word-level autokey; restarts per segment, clause, line, paragraph or page; the word numbers reordered by the square first. Read back as runes, letters, ASCII, English word numbers, dictionary words or a book cipher on the solved text. About 450 constructions; **none beats random keys built from the same cells**, and none approaches English.
- **[sim] Keys restarting at each line or sentence**, from the tested streams at offsets ≤ 20,000: no signal, although the test can find such a planted key easily.
- **[sim] One key restarting at every page, paragraph or red-titled section** (any key, key-blind test): excluded (SEC1 for sections). Restarting at every segment: strongly disfavoured (observed z −0.2; a shared key gives ≈ +3.8).
- **[sim] The page-30 grid values and the 256-byte base-60 block as repeating keys**: no hits.
- **[sim] 3×3, 4×4 and 5×5 spiral transposition of the plaintext before encryption**: no hits.
- **[sim] A secret alphabet before the key** (c = σ(p) ± k), using any of the 14 tested streams at offsets ≤ 200,000: no signal. The test is σ-blind, so this holds for every possible σ.
- **[sim] Any key computed from earlier cipher runes through a secret table**, k_i = f(c_{i−d}) (d ≤ 30; lag-pair IoC to d ≤ 60, attempts TA1) or f(c_{i−1}, c_{i−2}): cipher runes carry no information about their context (the test would show z ≈ +50 to +200).
- **[sim] Keys computed from the previous 1–3 plaintext runes through a secret table**: the ciphertext would keep a unigram bias (χ² ≥ 41 in every simulated table vs 25.7 observed). A 4-rune context is not excluded.
- **[sim] Any fixed pair or triple substitution table acting on the plaintext** (Playfair/Hill analogues, any bijection on 29² or 29³), at any alignment, with or without fillers (attempts PG1): pair and triple IoC sit at the doublet-rule null (|z| ≤ 2); plants read 1.7–39. With a transposition afterwards, pair tables are excluded and triple tables disfavoured by the flat unigrams (PG1c).
- **[sim] Any key read from a fixed table of page positions** (line × column, slot column or index within the page), with or without a per-page shift (attempts GK2–3): same-cell runes on different pages are no more alike than chance; plants read IoC 1.66 and LLR 5,400–6,300.
- **[sim] Progressive keys** (the keyword shifting by s each period, Trithemius-style) with fillers: excluded to period ~500, disfavoured to ~1,000 (attempts SLIP4). Affine progressions (k_{i+P} = m·k_i + s, m ≠ 1) are not decidable with the period test (SLIP5).
- **[sim] Columnar transposition of whole words with one column or row count for all segments** (attempts WT1c): English neighbour word lengths would reappear at the matching lag (plants Z 5–10); the pages read Z ≤ 3.6, at their null.
- **[sim] Seeded generators seeded with a word or phrase**: Python 3 random.seed(str) (randrange and int(random()·29)), Python 2 random.seed(str), Java new Random(str.hashCode()), over 227,298 words, digit strings and Cicada phrases, with segment or page restarts (attempts PRNG5); and calendar dates 1970–2015 in six numeric formats through all eight integer generators (PRNG6); Python seeded with the "An End" hash (as integer or string) and big powers or primorials of Cicada numbers (PRNG7).

## Still open
- **Text-dependent key** (the main lead). Example: a "collision rule" where, if the next cipher rune would equal the previous one, the key advances and re-encrypts about 4 times in 5. Simulation reproduces the doublet rate at q ≈ 0.78–0.80.
  - **[sim] The key itself must have near-uniform first differences mod 29.** Streams that pass:
    - φ(n), σ(n), cumulative sums of primes or totients, prime-indexed primes, n·pₙ, primes taken every s-th term
    - pseudo-random keys
  - **[sim]** The decryption search of these under the rule found nothing, with or without nulls (see attempts.md S1–S3).
- **[sim] 1-letter words take fillers too, at a lower rate** (attempts DS1, DS1c/d): with solved-LP word lengths a 15–30% share fits better than none (Δχ² ≈ 7). Together with the doublet arithmetic, the surviving doublets may all come from unchecked fillers (perfect repair otherwise), which would replace the community's 19% leak.
- **[sim] Words are too long.** Unsolved words average 4.43 runes against 4.01 for solved pages and English, and only 15.9% are 2-rune words against 24.8%. That's ≈8σ outside the variation between 2,926-word chunks of English, and it holds in every unsolved segment.
- **[sim] The first rune of a line is uneven because of typesetting** (attempts UC1, LS1, GW1). The pages were set to a fixed line width, so wide glyphs (ᛠ, ᛞ, ᛗ…) start lines more often than narrow ones (ᛁ, ᚾ). Fitted glyph widths correlate with the line-start excess at r = +0.76 (unsolved) and +0.44 (solved). Not a cipher feature; ignore line-initial runes in key-blind statistics.
  - **Two explanations fit about equally well, so the cause is unresolved:**
    - **(a) Nulls:** one random rune in ~38% of words. This explains both the longer words (χ² 47) and the 19% residual doublets.
    - **(b) Different style:** fewer short function words, e.g. about half of 1–2-rune words missing (χ² 47), or no "the" plus a few nulls (χ² 39). The leftover pattern, too many 1-rune and 7–8-rune words, fits style better than nulls.
  - **[sim] Doublets by word length lean toward (b) plus a leaky collision rule** (`cpp/dblbylen`). The chance of a doublet inside a word grows with word length (0.002/word at 2 runes, 0.067/word at 10+). That is what a rule missing ~20% of collisions predicts. One null per word predicts a flat rate. Comparing shapes, the leaky rule is ahead by a likelihood ratio of about 12: moderate evidence, not decisive.
  - **[sim] Cicada's own solved prose is close** (`cpp/solvedwl`): segments 1 and 4 average 4.15 ± 0.2 runes/word, only ≈1.5σ below the unsolved 4.43. Solved segments range from 3.6 (Koans) to 5.1 (short passages). Style is the simpler explanation.
- Other ways ~80% (not 100%) of doublets could be avoided: a probabilistic or sloppy rule, or a second, slowly changing key layer. **[sim]** A layer stepping on a fixed period ≤ 12 from word, clause, line, paragraph, page or segment start, or at word breaks, leaves no footprint in the doublet positions (attempts DL1); an irregularly stepping layer is indistinguishable from a leaky rule.
- A mixed alphabet applied **before** the key, chosen to make one step rare.
- Transposition combined with a key. Only a transposition applied last is excluded (BP1); one applied before the key or a feedback stage leaves no adjacency trace and is untested by the community record too (attempts CMP2).
- Disks with 30 or 31 positions. Recurrences with three or more terms. **[sim]** Order ≤ 4 is excluded for every 12–14-rune vocabulary crib (`cpp/cribbm`, attempts C2).
- A different cipher per section. The solved sections each used a different method, though all unsolved sections share the doublet signature. **[sim]** They also share the echo rates, IoC, word-length profile and doublet rate within chance (all heterogeneity p ≥ 0.6; attempts SEG1–2), so one method with one parameter set is the simpler reading.

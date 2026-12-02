# sim/: Liber Primus cipher simulator

Stdlib Python only. Reads the pinned transcription that `open-liber-primus/bin/olp fetch` caches, plus English references in `../data/english/` (Walden and Meditations from Project Gutenberg, sha256-matched to the repo's `corpus/REFERENCE.json`).

Run any script with `python3 -I <script>`.

| file | what |
|---|---|
| `lp.py` | Gematria Primus, transcription parser (segments, pages, lines, words), English→runes, key streams, statistics, 4-gram model |
| `ciphers.py` | Encryption families: stream, collision-skip (prob. q), single retry, +1 on collision, slow second layer, chain, autokey |
| `decoder.py` | Collision-rule-aware decoder (branches: normal / skip / literal F); greedy prefilter + beam search |
| `exp1_doublets.py` | Doublet deficit: within vs across words, full difference histogram |
| `exp2_doublet_positions.py` | Are surviving doublets periodic, or tied to word, line or page? |
| `exp3_signatures.py` | Simulator: which cipher families reproduce the unsolved-page signature |
| `exp4_diff_test.py` | χ² difference test of prime/totient streams per segment |
| `exp5_llr.py` | Likelihood-ratio difference test (offsets up to 10⁶) |
| `exp6_stream_screen.py` | Screens 22 streams × 3 sign conventions |
| `exp7_validate_decoder.py` | Planted-ciphertext validation of the decoder |
| `exp8_search.py` | Decryption search: every stream × convention × atbash × segment/page start, collision rule + literal F |
| `exp9_running_key.py` | Running key (English) + collision rule, by the difference test |
| `results/` | Search output (JSONL) and logs |

# History and context

## Puzzles
- **2012 (Jan 4):** 4chan image with a hidden message.
  - Steganography (OutGuess), Caesar ciphers, and book codes.
  - Led to a phone number, physical posters in several countries, and Tor sites.
- **2013:** Similar chain. Used OutGuess, book codes, and William Blake/Crowley-style references, ending at a Tor site.
- **2014 (Jan):** Ended in the **Liber Primus**: ~75 rune page images, plus the track "The Instar Emergence."
- **2016:** A verified message: "Liber Primus is the way. Its words are the map, their meaning is the road, and their numbers are the direction."
- **2017 (Apr):** A last message: "Beware false paths. Always verify PGP signature from 7A35090F." Nothing verified since.
- Recurring motifs: the prime 3301 (and 1033), primes generally, the cicada and instar, and OutGuess steganography in images.

## Solved-page methods (each section different)
Verified by decrypting the pinned transcription with `sim/lp.py`.

| Seg | Title | Method |
|---|---|---|
| 0 | A Warning | Atbash |
| 1 | Welcome | Vigenère, key DIVINITY; some F runes left unencrypted |
| 2 | Some Wisdom | Plaintext |
| 3 | A Koan (master and student at the door) | Atbash then +3 |
| 4 | The Loss of Divinity | Plaintext |
| 5 | A Koan ("the I is the voice of the circumference") | Vigenère, key FIRFUMFERENFE (= "circumference", C→F); 2 literal F |
| 6 | An Instruction | Plaintext |
| 16 | An End | Stream φ(p) = p−1 over consecutive primes; one literal F |
| 17 | Parable | Plaintext |

**Artwork follows sections, not ciphers** (images in data/lp-images are numbered transcription page + 2): Warning = vine border with cicadas (img 01); Welcome = tree-root frame (03–04); Some Wisdom = cicada + 1033 square (05); Koan 1 and its "do four unreasonable things" instruction share the old-man stone tablet (06–09) and the Atbash+3 cipher; Loss of Divinity = two women (10–13); Koan 2 (Vigenère) and the plaintext "An Instruction" share the lying man (14–16); An End = five dots + hash (73); Parable = emerging instar (74). The two Vigenère sections share no imagery, nor do the four plaintext ones, and one frame spans two ciphers.

**Pattern:** keys come from the book's own vocabulary or number theory. The **unencrypted F rune** is a recurring "interrupter." Sections never reuse a method.

## Solved text: themes and clues
- **A Warning:** "Believe nothing from this book except what you know to be true. Test the knowledge... Do not edit or change this book... either the words or their numbers. For all is sacred."
- **Some Wisdom:** "The primes are sacred. The totient function is sacred. All things should be encrypted."
- **The Loss of Divinity:** The "circumference" causes loss of divinity through consumption, preservation, and adherence.
- **An Instruction:** "Do four unreasonable things each day."
- **An End:** "Within the deep web, there exists a page that hashes to" a 512-bit hash (starting `36367763ab73783c…`). "It is the duty of every pilgrim to seek out this page." The page has never been found.
- **Parable:** "Like the instar, tunneling to the surface, we must shed our own circumferences; find the divinity within and emerge."
- Pages also contain a gematria magic square, the number grid after segment 10, and other marginalia. These may be key material.

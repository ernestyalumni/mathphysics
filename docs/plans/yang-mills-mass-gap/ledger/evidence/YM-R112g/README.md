# YM-R112g: evidence

- `lemma1_search.rs`: the search program written by the Grok 4.7 session that reviewed YM-R112 (unchanged). It evaluates both sides of Lemma 1 of YM-R112 on families of functions that are, in each of the four directions, traces of the powers of a nonnegative operator and are symmetric under permutations of the sides (gases, mixtures, surface models, tensor products of small spectra), and reports the largest ratio of the left side to the right side.
- `lemma1_search.txt`: the output of a replay by the coordinating session on December 10, 2026.

Commands of the replay (any directory that holds the source file):

```
rustc -O lemma1_search.rs -o lemma1_search
./lemma1_search > lemma1_search.txt
```

Result: 8,224 models considered, 50 left out because the seed cost is below `1e-8` or not finite; largest ratio 1 (the gas at `a = b = 0`, where the lemma is an equality); largest ratio with `a + b >= 1`: 2/3; last line `NO RATIO ABOVE 1`. Double precision, no interval arithmetic.

The review itself is `notes/YM-R112g-grok-review.md`. It was written against the note at commit `2923968`; the corrections it asks for are applied in the later version of the note.

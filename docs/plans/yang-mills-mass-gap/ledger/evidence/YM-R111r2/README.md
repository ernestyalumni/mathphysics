# YM-R111r2: evidence

- `grok_review_check.rs`: the program written by the Grok 4.7 session whose review is `notes/YM-R111r2-grok-review.md` (unchanged; one file, standard library only). It builds the field of YM-R111 from the definition in Section 1 of that note, independently of the author's program, and checks its period, its reflection symmetries and its holonomies; it tests the chessboard inequality for blocks that share their boundaries by exact computation on small systems (a one-dimensional chain of sixteen sites with blocks of five sites, with ferromagnetic couplings and with some negative couplings inside the blocks; a 4 × 4 torus with blocks of 3 × 3 sites): the largest ratio of the two sides found is 0.72; it searches for configurations of a block that would violate Lemma 3 and estimates the least energy of a bad block; and it redoes the arithmetic of the contour sum and of the threshold.
- `grok_review_check.txt`: the output of a replay by the coordinating session on December 10, 2026. It is identical, byte for byte, to the output the reviewing session had recorded.

Commands of the replay (any directory that holds the source file):

```
rustc -O grok_review_check.rs -o grok_review_check
./grok_review_check > grok_review_check.txt
```

Result: last line `ALL REVIEW CHECKS PASSED`. Among the printed values: the least energy found for a bad block is 0.282054 (one spin at first component 1/2) and 1.085081 for a block with spins of both signs, against the bound 1/1436 used in the proof; `(sqrt(116)+16)^2 = 716.650548`; the contour sum has the coefficient 132.

The review was written against the first version of the note (`87d6db8`).

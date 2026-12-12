# YM-R143. Weekend review cards

Assign one card per short session. Allow twenty minutes per card. Work on the assigned frozen revision without changing any checkout. Return the revision, exact files and line numbers, then a finding or the specific question left open. These are evidence and mathematical reading tasks. They require no Lean, Docker, network, new measurements or model calls.

## 1. Check the evidence

The owner supplies absolute variables for the October checkout `SOURCE`, the ledger evidence root `EVIDENCE` and two new directories in external scratch, `STAGED` and `TRIALS`. Read the expected manifest digest in the R143 note. Check the pin and manifest before executing scripts. Stop on the first mismatch and record expected and actual values. Do not rewrite any hash.

```sh
git rev-parse HEAD
git -C "$SOURCE" rev-parse HEAD
cd "$EVIDENCE/YM-R143"
sha256sum SHA256SUMS
sha256sum -c SHA256SUMS
python3 stage.py "$SOURCE" "$STAGED"
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
python3 test-log.py "$EVIDENCE" "$STAGED" lean-audit.txt "$TRIALS"
```

The October pin is `3456e5e75cf8d4cd558955a5c7638fba2d68f464`. Expect 52 source hashes, 167 axiom reports, 44 in the new modules and eight `REJECT` lines from edited copies. Compare the transcript digest with the note. A successful static check establishes internal consistency of the supplied records. It gives no independent kernel execution.

## 2. Identify the exact strip

Unfold `Binding.lean` lines 20–49 next to `../YM-R134S/RawWilson.lean` lines 19–23, `../YM-R134L/Realization.lean` lines 20–27 and `../YM-R56/WilsonRecursion.lean` lines 10–32. Give the period and all transverse lengths for each side, the coupling and the Haar normalization. Explain what happens to a zero length and where positive lengths enter the argument.

Read `Winding.lean` lines 59–125. List the separate fields of `Model` and identify which ones are constructed by the formal proof. Give the exact quantifier order for the eventual hypothesis and the frequent one. State whether `excludes_fast` supplies a Wilson model, a scale relation, a strip on a physical trajectory, or any assertion about the spectrum.

## 3. Check positivity against a fixed rotation

Inspect `../YM-R54/GraphHeat.lean` lines 27–34 and 69–90 and the two-law argument of the R143 note. Write the change of variables turning one Haar average into a double Haar average. Use the sign-valued vertex field in the note to check the failure of positivity if the temporal rotation is fixed. Report both entries in the resulting two-point test.

Read `Fold.lean` lines 54–123. Count the kernel factors and integration variables at indices zero, one, two and three. Decide which index gives a chain with `m` time steps. Locate the passage from a positive complex kernel to the minor for its real part.

## 4. Check the rank and area

Starting with the three based winding loops in the note, write out the eight charges, their lengths and the average squared length for the fundamental representation of SU(2). Explain why different charged words are allowed to contain the same physical links. Check the matrix order in `Gram.lean` lines 37–79 and compute the dimension multiplying the overlap after Cauchy–Schwarz.

For a word of length three, count the elementary changes from the first time to the midpoint. Give the cost for one vector increment and the bound for their sum. The relevant formal inputs are `Paths.lean` lines 39–45 and the `aligned` and `steps` fields in `Winding.lean`. Verify why conjugating each column by an unrelated matrix would leave a gap. Recompute the numerical coefficients in the six-percent threshold symbolically.

## 5. Prepare a cut lemma on paper

Read `Winding.lean` lines 23–72, `../YM-R54/GraphTrace.lean` lines 17–39 and `../YM-R55/AxisEnergy.lean` lines 55–69. Give the precise equality for the unnormalized cut field `Model.cut` when the period is two. Explicitly identify which fields are integrated and which are the two visible endpoints. Then give the inductive sublemma needed to separate the two arcs at an arbitrary positive half period. List any finite index permutation and measure-preservation proof that a Lean implementation would still need. A proposal is useful even if the general statement remains unresolved.

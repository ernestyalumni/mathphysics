# YM-A10r | Independent replay of the full twist and strict flux

## Verdict

Accepted for the stated finite Wilson integrals. The source checkpoint is d1d277af. The author's report and transcript at e4cd8155 add no changes to its proof inputs. Opus 5.5 accepted the analytic binding and strictness argument subject to checking the imports and replaying the declarations. A separate offline Lean 4.35.0 build and four binding tests completed those checks on the staged source. All 52 shared module digests and 149 shared axiom reports agree. The four extra tests use only the same three standard foundations. The verification is limited to the staged definitions.

## What the four tests say

The file `ledger/evidence/YM-A10r/FiniteCheck.lean` binds the assertions to two explicit integrals of the probability Haar product over all directed links in the positive coordinate directions. The price is \(1-\operatorname{ReTr}U/2\). Only plaquettes in the \((0,1)\) plane based at \(x_0=x_1=0\) receive the correction \(2(1-\mathrm{price})\). This changes their price to \(1+\operatorname{ReTr}U/2\).

1. For every positive period vector and \(\beta>0\), the marked integral \(V\) and the unmarked integral \(Z\) satisfy \(0<V<Z\).
2. At \(\beta\ge0\) the same two integrals give a paired Wilson trace on the first axis. The matrix sequence at fixed transverse geometry works at every positive time.
3. For \(\beta>0\) the lifted log partitions and the physical flux satisfy both finite hypothesis records, including their zero-face conventions.
4. At strictly positive lengths \(0<(Z-V)/(Z+V)<1\). This is obtained directly from the first assertion after reducing the extension on positive faces.

## Independent referee checks

The reviewer followed the cut, including the ordering of temporal and spatial links, and the equal-mass involution in the common quadrature. The two occurrences of a changed link in a repeated plaquette still carry equal central signs. A period-one marked spatial direction leaves a nontrivial central holonomy, so the orbit separation argument survives. At temporal period one the paired word has only the marked head. Strictness is transported from the second odd trace, without assuming a minimum time of two in the final theorem. An arbitrarily small odd sector is compatible with strictness. The referee explicitly checked \(\beta=0\), where equality \(Z=V\) would contradict any unqualified strict claim.

The full referee response has SHA-256 `3cd32fe3e7c48f2d5a5627aa717fa12cb08f32bf45ce2f9b34da6ecae6a7610c`. The following checks address the referee's reservations.

* At the pinned October revision 3456e5e75cf8d4cd558955a5c7638fba2d68f464, `YM/Gauge/MatrixGroup.lean` defines the normalized price at line 112 and probability Haar at lines 186–191. The product laws are in YM-R54 GraphTrace lines 11–12 and YM-R55 AxisCut lines 73–76. The probe expands the marked term against this same law.
* The comparison includes A07, A08 and the R107, R112 and R118 inputs used here. Every module from the replay, including those local modules, is bound to its SHA-256 digest in `modules.sha256`. The initial pin checks in A10 cover the October files and the local graph sources. They do not by themselves hash the later modules.
* The staging procedure extracts the required declarations, changes imports, adjusts namespace openings and elaboration limits, adapts a measurability call and replaces one product-instance proof by congruence. Source hashes in the replay refer to the actual elaborated files. This is not a build of the complete October project.

## Replay evidence

Use the A10 staging script on the pinned source into a fresh directory. From the pinned offline image run the following with external arguments for the plan's evidence directory, the newly staged directory and the independent log. Use fresh temporary storage and no prior compiled modules. Run the static comparison separately with the A10 transcript as the first argument.

```sh
sh "$EVIDENCE/YM-A10r/check.sh" "$EVIDENCE" "$STAGED" > "$REPLAY"
python3 -B "$EVIDENCE/YM-A10r/compare.py" "$AUTHOR_LOG" "$STAGED" "$REPLAY"
```

The common transcript is reproduced by changing the completion marker on each module and omitting the author's final success line. The seven additional lines are in `extra.txt`. The comparison checks those lines and both complete transcript hashes. The accepted independent transcript has digest `1fb9d7b1966d5a3544efd0e239c1ebb320ae18f658034426e987a45f09156b2b`.

Two earlier development builds failed in the new fourth probe. The first needed an explicit rectangle in the positivity claim. The second exposed an ambiguous name for the extension operator. Qualifying the operator and simplifying with the positivity hypothesis fixed the test. Both failed builds are excluded. The final run started with an empty compilation directory. No A10 source was edited.

## Boundaries of the result

The R112 theorem `seed_all_widths` still takes an upper bound on the initial cost, with \(\kappa\le1/80\). The R118 theorem `wide_induction` still takes its \(1/200\) bounds and two families of transverse inequalities. These appear separately from the two hypothesis records. No bound on how close the flux is to zero follows from strictness alone. The result supplies neither a physical seed nor continuum reconstruction.

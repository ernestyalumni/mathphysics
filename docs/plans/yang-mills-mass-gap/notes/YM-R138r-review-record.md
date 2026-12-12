# YM-R138r | Referee reports and author responses on the local entropy estimate

## Result

Opus 5.5 found no mathematical error in the local entropy bound and requested six clarifications.
Kimi K3.1 Pro accepted the abstract obstruction as a limit over arrays at one specified box and requested a clearer final cost adjustment.
The author revised the exposition in both files while retaining the same constants and hypotheses.
A separate blind arithmetic implementation, YM-R138c, placed all 11 new enclosures inside both prior ones.

## Labels

**source-claims** for the referees' assessments below. **reproduced** for the static comparison of the existing interval records. This is an author response to independent readers. The paper statements retain the label **conjectured**. No further approval by the author is implied.

## Evidence

Both prompts contained the original note and appendix verbatim. The table gives SHA-256 digests of the inputs, responses and separate arithmetic record.

| Material | Digest |
|---|---|
| `notes/YM-R138-sharp-entropy.md` before clarifications | `7f5f3e1ceec7e1ccd0b6be0c77192bf00eff3b423d1907c626461138d5b66ece` |
| `ledger/evidence/YM-R138/global-traces.md` before clarifications | `85c72631016ba2f4014c60023b5d00603789f5f0e9240017f1a92b0053810974` |
| Opus 5.5 mathematical response | `e035dd05126a73e20a81f4f621adaa62c8e1c8cdc88f3e6195124de40b8ad680` |
| Kimi K3.1 Pro obstruction response | `b67df02f5ccc7812fc964f2160a3669492842f8b152b4157a02d826f07ef6505` |
| Independent arithmetic record `ledger/evidence/YM-R138c/third.txt` | `1076735ef70e76d291125cd5e6ba896320f6730a0fb94230fdfa4c52e7d3a1b9` |

### Opus 5.5

The referee checked the collision identity, the opposite entropy bounds at one prescribed collision, the derivative and exchange signs, the four-dimensional mixed boxes, the passage through common moment limits and the final rate conversion. The scope was the abstract theorem. The referee did not audit the Lean sources for the Wilson representation. Its calibration used analytic estimates. The rigorous interval comparison is a separate record below.

The six requested clarifications were addressed in `notes/YM-R138-sharp-entropy.md`.

1. **Hypotheses and direction.** The result now states the common moment limits, symmetry, positivity, the limiting cost including zero, and the direction of decay.
2. **Intermediate inequalities.** Section 2 shows \(x_i\le\sum_j x_j\le w\), and §5 writes the derivative of \(T_v\) and uses \(x^{2v}\le x^2\).
3. **Native ratio.** Section 6 displays the ratio with coefficient \(100000/1590121\). The larger \(3/4\) only supplies strict sampling slack.
4. **Earlier allowance.** The comparison \(D>1/17\) positions the result relative to YM-R134L. It is unnecessary in the decay proof.
5. **Sharpness.** The result restricts the matching supremum to the formal local expression at one initial geometry. Several coordinated lengths and finite increments remain outside the obstruction.
6. **Derivatives.** Section 7 states how each coordinate derivative is computed from its frozen finite spectrum. No joint interpolation in the four lengths is assumed.

### Kimi K3.1 Pro

The referee checked both orientation expansions of (A3) and (A4), both integer-multiplicity corrections, the treatment of repeated short sides in (A5), the common spectra and the negligible logarithmic moments. It also checked the restoration of the exact prescribed cost and the optional upper normalization of individual arrays.

Section 5 of `ledger/evidence/YM-R138/global-traces.md` now separates \(K_m(Z)=\phi(v)+O(1/l)\) from the subsequent strict inequality. The difference \(\phi(w)-\phi(v)\) is positive of order \(l^{-1/2}\), so the error of order \(l^{-1}\) cannot erase it eventually. The full grid specifies where the arrays are defined. Approximation to the entropy bound occurs at the chosen boxes only. No fixed local action or uniform rank is provided.

### Arithmetic

The blind third enclosure is described in `notes/YM-R138c-exact-review.md`. Its implementation uses range reduction and a positive Taylor series with a tail bound. The analysts' two mathematical reports are separate from that independent exact computation. From the plan folder the author ran

```sh
python3 -I -B ledger/evidence/YM-R138c/compare.py
```

The output was `PASS all 11 new enclosures lie inside both earlier enclosures`. This is a static comparison of the digest-checked arithmetic records. It executes neither numerical implementation.

## Not done / not checked

This author response cannot serve as a third independent review. The summaries do not establish a full rerun of the original script by either mathematical referee or a replay of the external Lean sources. No assertion of full protocol sign-off, kernel checking of the new argument, Wilson-specific obstruction, physical initial bound or physical mass gap follows.

## Resume here

Use the new explicit hypotheses and display in §6 when reviewing applications to native transfer estimates. If the local obstruction is cited, preserve the distinction between the frozen first variation and a finite change of side.

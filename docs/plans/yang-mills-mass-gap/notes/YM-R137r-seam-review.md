# YM-R137r | Review of the periodic seam response

## Result

The finite response and ordered heat-bath budget in YM-R137 survive two independent readings. For a mean-preserving average, the loss plus the remaining vector variance is exactly the original variance. The sweep test pays for only the loss. Estimating the other term on physically growing boxes remains open.

## Labels

**source-claims** for referee judgments and **conjectured** for the paper implications, including the additional checks below. No measurement or formal verification is reported.

## Evidence

The reviewed text at `a784d650` has SHA-256 `2540c3787fc5ab2271b3066d3ea5f22484d903171fa0a7552d542f4f540ed6e6`. From the plan folder check the original with `git show a784d650:docs/plans/yang-mills-mass-gap/notes/YM-R137-thermal-seam-response.md | sha256sum`.

| Mathematical reader | Response SHA-256 | Disposition |
|---|---|---|
| Opus 5.5 | `51cf07a22cfd8b18948aa524a6c739e46b969bb04b9d7e73b2a041eaf6df1735` | Accept the finite chain. Clarify the unit metric, action, sharp loss allowance and unresolved second test. |
| Kimi K3.1 Pro | `d4d52ef6feada9bcf0751e463c928f93c0d3e7ab08cf02b699a3b9341653c475` | Accept. Make the fixed sum of loss and remaining variance explicit. |
| Grok 4.7, separate projection exercise | `56fac635723fd0120c5edd831a7131539e49ecd727cdd0cc9810666962c05b4f` | Proposed a residual-only argument. The assertion of necessity fails for the aggregate bound. |

### Three points checked

1. **Endpoint conventions.** Differentiate the two endpoints of a positive open bridge separately. At time two, the left and right electric layers have a common interior spatial slice, but distinct temporal links. No term of the log weight depends on both endpoints, hence the mixed log derivative is the covariance. At time one there would be a direct mixed derivative of the electric term. The two endpoint score means agree by symmetry, giving half the diagonal log derivative. A predictor using the interior path can invalidate (6). The force normalizations, periodic Haar integration by parts and score restriction are all needed.
2. **Original or updated vector.** For \(V_i=P_iV_{i-1}\) the losses telescope by orthogonality. They cannot be charged one at a time to \(V\). For example take \(V=(1,0)\), first project onto the line at angle \(\pi/4\), then back onto \(V\). The second step loses \(1/4\) while \((I-P_2)V=0\). Nevertheless the total loss is \(3/4\), with \(S=1/2\) and \(4S/(1+S)^2=8/9\). The identity \(\langle V,a_i\rangle=\langle(I-P_i)V,a_i\rangle\) holds for each lost vector \(a_i\), and Cauchy–Schwarz on the sum proves (9). No gradient estimate for the residual is needed in that argument. The conditional tilted-sphere constant concerns one link given the entire rest of the configuration.
3. **Remainder.** For independent stationary outputs \(P=\mathbb E H^2\), so \(a^2\le P\le a\) with \(a=\mathbb E H\). A comparison of the first moment with a single chosen threshold is generally only sufficient or only necessary. The coupled output in (12) can have different joint moments. The proposed path integral samples a law for intermediate configurations. Its kinetic cost need not be controlled by the periodic gradient average.

The author text now includes these distinctions and the improved rational allowance. The conditional implication to the wider Wilson calibration uses \(L=2m\), \(m\ge512\), fixed coupling on the compared tori and the inequality \(\log(53/50)<1/17\).

## Not done / not checked

The separate-family readers did not rebuild the tilted-sphere result or the Wilson transfer formalization. There is no bound here on a sequence of actual predictors, on the coupled remainder, or on the limit of the physical seed. In particular the small-loss criterion alone is satisfied by the identity map regardless of the spectrum.

## Resume here

Test a direct path comparison against the periodic law. State its measure domination explicitly, with an exceptional-set allowance, and check whether it can hold for a useful family of paths on the quotient.

# YM-R166r | Which cold and heat estimates survive the phase and coverage tests?

## Result

**Conditional paper pass with corrections.** The two modified actions in YM-R166 have different physical-width spectra, even though they share the specified cold and heat estimates. They use additional variables. YM-R167 proposes a stronger cold Wilson estimate on growing tori. A first reading rejected its chart coverage. Both readers accepted the distinction between the image and parameter estimates on the second reading, with one further step required for the integration domain. That step is now explicit.

## Labels

**conjectured**. These are independent paper readings. There was no executable replay or new measurement. They do not certify the cold estimates to the standard of a kernel proof. The finite comparison in YM-R165 has a separate replay. Codex compared the readings, checked the corrections below and wrote this disposition. Neither reader reviewed the final editorial changes afresh.

## Evidence

### 1. How to read the records

The first reading of YM-R166 preceded its changes to the auxiliary cube premise, the scores, the measure and the density proof. The first reading of YM-R167 preceded the chart clarification. R167a in the table denotes the second reading of the revised YM-R167. It is not a different theorem. Hashes cover each public prompt, including the selected source excerpts, and the returned text.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R166 | Kimi K3.1 Pro | 4c5af03ef7329a19d03c0c575ac26760df27804bd98e41784c0ba15c5523e50d | 5c9a86a0bee6eca0b97779b16c78b3da61d4093f9e3540263f5ba3c9aa1c9a64 |
| R166 | Opus 5.5 | 4c5af03ef7329a19d03c0c575ac26760df27804bd98e41784c0ba15c5523e50d | 81a48d2e1676267144c734ca8a0eb3fa7923feda3b12fb1ebdccbabf8f3f5ab5 |
| R167 | Kimi K3.1 Pro | d204752802de54ef411e842cd6293e00912368a291f6c72330748316b5d05a46 | 61374b8cb54879e6ff64771c320f2fde7245ba068d8eeb278fc0507273a81e1a |
| R167 | Opus 5.5 | d204752802de54ef411e842cd6293e00912368a291f6c72330748316b5d05a46 | 2ce3ebc730d6ebba6bcc0227992c52d2648d6dd1d72a1b22ab8f775f892a233a |
| R167a | Kimi K3.1 Pro | 7ec39ddfea07fe18622e555842963f50dd488d3f109b0e79ca24095156a30ead | 6052f546b90401940326fc1840ca7355987db6b6ddac1beb643691b8b92cb7f4 |
| R167a | Opus 5.5 | 7ec39ddfea07fe18622e555842963f50dd488d3f109b0e79ca24095156a30ead | a86271865ad13427ceb4a14ec7caa412b6485c64f0d7cb05d424ee9deb863183 |

### 2. The fixed actions of YM-R166

Both readers accepted the following calculations subject to the cited Wilson estimates.

1. In the crossing kernel (3) the scalar terms \(e^{-t}-e^{-Jt}\) and \(d(t)-e^{-Jt}\) are nonnegative. Positive tensor powers and products of features preserve positivity. Temporal links apply the common slice-gauge projection on the right. It commutes with the unprojected kernel by simultaneous invariance, so the projected operator is positive semidefinite. Strict entry positivity gives a simple top level. Period two has separate positive links in each direction.
2. Repeating a slab under the trace Hölder bound uses the same two spatial face patterns on its ends. For example at period three it bounds the absolute trace of a product by the product of the three Schatten 3-norms. No even-period assumption is made there. The charge of four quarters on each face recovers the original Wilson integral. In (5) at most four cells per mixed face are lost. The factor lost per such cell is at most a constant times \(t^{9/2}\), giving \(t^{18}\). A disagreement edge is incident to six mixed faces, each with at most four edges. The resulting count controls the disagreements of a spanning tree in (6).
3. In the conditional variance proof, subtract **half** the sum of the zero-cell scores and **all** of the centered sign scores. For a score with equal pairing and second moment \(d\), subtracting half gives \(3d/4\) in the variational estimate. That would be too small in the sign phase. The interior estimates of YM-R161b remain a paper input.
4. Removing \(p_0^W\) is independent of the coupling. The factor \(j(t)^{3W}\) used in YM-R162 varies with the coupling. Both cancel in the log ratio with equal total site counts. The choices of the sign density and of \(J>\max(2,4/a)\) are made at fixed \(a>0\). No single \(J\) is claimed to handle arbitrarily small \(a\).
5. The upper bound in (13) needs a test cube of side \(h=\lfloor t^{1/p}\log t\rfloor\). At the bare endpoint \(h=\lfloor t^{1/p}\rfloor\), the term \((\log t)/h^4\) can exceed the sign advantage \(A t^{-4/p}\). The revised text states the extra premise explicitly and identifies the strict powers in the proof of YM-R162 for \(p=48\). The full estimates in that proof were not independently replayed in these readings. The \(p=15\) variant is conditional on YM-R167.
6. For the physical spectral comparison, the first three transfer moments after common rescaling equal \(q+O(M^{-\xi})\) with \(0<\xi<Ja-4\). Positivity gives \(\sum y_i(y_i-1)^2=O(M^{-\xi})\). The levels below \(1/2\) contribute \(O(M^{-\xi})\) in the first moment and the others lie within \(O(M^{-\xi/2})\) of one. The number in the latter set is integral, so eventually equals \(q\). This explains the opposite behaviors of the rescaled first excitation. The density along the physical path follows already from the two finite cost limits. Neither reader was supplied the complete general density proof. The revised note gives the separate spatial argument.

**Scope qualification by the investigator.** In section 7 of YM-R166 with \(p=15\), the cold match uses \(b\le t^{1/15}\), so \(Wt^{-4/15}=O(1)\). It is the *ordinary* Wilson estimate that is needed on the larger auxiliary cube. Extending the match of the two modified actions themselves to all \(b\le t^{1/15}\log t\) would fail for that density. At its upper end the competing sign advantage in the total log partition is of order \((\log t)^4\). Keep this distinction in comparisons with YM-R167.

### 3. The enlarged window of YM-R167

The first Kimi reading objected that \(bE\) need not be \(o(b^{-2})\). That arithmetic is correct. It would invalidate the coverage proof if \(bE\) bounded the image displacement and no sharper estimate were available. The actual argument in the revised note is as follows.

* In each wrapping comparison, every grid has at most \(C b^2\) distinct faces. The cost in chord distance is at most \(Cb\sqrt S\) per link, also after comparison with the trial roots. Sum **squares** over \(4W\) links. With \(l=(\log t)/t\) this gives image displacement \(\|y\|\le CE\) with \(E\le C_A b^5\sqrt l\). The relevant test is \(b^2 E=o(1)\). An absolute sum over links would lose this slack.
* The solution of \(y=D_m u+N(u)\) in the parameter ball of radius \(c/b\) has \(\|u\|=O(bE)\). Indeed the Lipschitz constant after applying the inverse is at most \(Cc\). Only the projected rows, with bounded inverse norm, give \(\|v\|+\sqrt W|\Delta a|=O(E)\) since \((bE)^2=o(E)\).
* The two second readings both required the next step. The preliminary transverse estimate alone does **not** place the parameter inside \(R=C_* b\sqrt s\). It keeps the entire segment in the range of the Hessian lower bound. The zero-sum first variation vanishes. Hence \(S\ge S_0+c b^{-2}\|v\|^2\), so \(\|v\|\le C b\sqrt S\le R\). The corrected section 2 gives this implication explicitly.
* Fix \(0<c_0<1/2\), then \(C_*\), then \(A\), then a sufficiently large lower threshold for \(t\). This ensures the symmetric cutoff lies in the action domain. Re-pinning is triangular, and the Jacobian power of \(W\) is unchanged. The transverse sign flip under rotation annuls the first determinant variation about the commuting comparison field. On the symmetric domain the linear and cubic terms integrate to zero. Extend the comparison Gaussian before estimating the error from the amplitude against the centered mean \(tS_0-3\).
* With \(H=\log t\) and \(b\le t^{1/15}H\), coverage and the exponential moment use \(O(t^{-1/30}H^{15/2})=o(1)\). The two bracket errors \(O(t^{-1/15}H^{15})\) and \(O(t^{-1/10}H^{15/2})\) are \(O(t^{-1/128})\). The slope uses the exact insertion. No numerical value of the unspecified threshold follows.
* For \(m=\lfloor t^{1/15}\log t\rfloor\) the logarithmic count uses \(n\ge m\). The Euclidean entropy comparison uses \(n\ge2m\). The logarithm of the number of levels and the entropy are divided by \((2n)^3\). Even a vanishing bound on those densities still permits an unbounded total.

## Not done / not checked

GAP: the Fourier and angular inputs of YM-R162 and the interior estimates of YM-R161b retain their paper status. The example adds a label sector and does not show a defect of the ordinary Wilson action. The physical absolute cost, uniqueness, nontriviality and a continuum mass gap remain open.

## Resume here

Require any argument from the enlarged cold estimates to specify the largest width at which the modified and ordinary models agree. In the ordinary model target the term of order one after restoring the full four-volume in the pressure comparison.

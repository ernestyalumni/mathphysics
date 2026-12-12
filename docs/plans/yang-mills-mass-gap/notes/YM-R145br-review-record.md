# YM-R145br | Review of the observable rotation correction

## Result

Opus 5.5 and Kimi K3.1 Pro independently checked the finite \(\mathrm{SU}(2)\) Wilson appendix. Both accepted its Taylor, positivity and strict-gain arguments with requests for detail.
The four plaquette terms surviving a one-link average give exact Haar squared norm one, so \(D_e(\beta)=(\beta^4/256)^j(1+O(\beta))\) at fixed geometry.
The separate full-cut operator \([C,w\otimes w]\) has a strictly positive leading coefficient at every positive coupling. Its implementation changes the full slice.
A separate Kimi review of YM-R145c accepted the matched-path proof and requested precision on fixed-geometry versus uniform bounds and the required population moments.
None of the arguments bounds the size of the gain from below on the physical sequence.

## Labels

**source-claims** for the assessments and **conjectured** for the mathematical arguments. This is the author's disposition. The two original readings of the Wilson appendix are separate from the full-cut review. No reading covers the revised text in its entirety.

## Evidence

### 1. Reviewed material

The reviewed files were checked in the parent revision before author edits with the following command from the plan folder.

```sh
sha256sum notes/YM-R145b-cut-rotations.md ledger/evidence/YM-R145b/{wilson,columns}.md
```

| Input | SHA-256 |
|---|---|
| `notes/YM-R145b-cut-rotations.md` | `ccbe014508356ba847c4b7a381056cac25b76b316ae6730acb8f64a5db4fdfd4` |
| `ledger/evidence/YM-R145b/wilson.md` | `7d46d5b9f7c746123b5f2031cf4f4e2f75bd4d68ab741b9aed7163946ca1b5d6` |
| `ledger/evidence/YM-R145b/columns.md` | `6f9e4e775eda30d090e4187ef7d35f6eba57a9b9e7c952b3a47f901637245737` |

The responses are held separately. The Opus 5.5 report has SHA-256 `93d7f8339b2ee1cbff98b02f5a109f2431a12da11049717a17a079a5ee5f018b` and the Kimi K3.1 Pro report has SHA-256 `0a19d3f69ac584d29086c3c218fd0fbe3c5a4399ca18eca658614c0697836f1a`. These were paper readings. Both focused on (W2)–(W6). They do not certify the main angular argument or the column example. Opus explicitly reserved the reliance on the main Gram identity.

### 2. Wilson proof changes

1. **Fourth order.** Both readers recovered \(1/64\), including the four inverse dimensions from normalized traces and four more from integrating the cycle, followed by multiplication by four to normalize the two surviving traces. The revised appendix states the uniform coefficient bound that justifies a differentiated remainder and the restriction to real defining traces.
2. **The open endpoint.** The transverse graph now specifies the two periodic directions and the open time segment, including its empty time-edge set for \(k=0\). With \(A(\lambda)=\operatorname{Tr}(S_\lambda S^{B-1})\), the fixed scalar of the chosen plaquette gives the exact unnormalized \(Q_k=A'(\beta)\). The positive second derivative and nonnegative derivative at zero imply strict positivity at \(\beta>0\).
3. **The tangent.** Normalization terms vanish against the skew tangent by skewness. The scalar part paired with itself also vanishes. Pairing the derivative of the scalar part with the nonscalar part contributes at most \(O(s^4)\). The coefficient \(1/16\) in (W4) comes from differentiating the fourth power in (W2). The revised text identifies this inner product with the left-trial coordinate from (6) and spells out the Cauchy argument for \(G_{LL}>0\).
4. **One link at a time.** The change of variables in (W5) swaps the current link and the auxiliary link, with every spectator fixed. The nonzero square found for some edge therefore gives the same positive integral at every orientation and site by spatial symmetry. The particular concentrating polynomial approximants are gauge invariant. Arbitrary monomials in their expansions can first be tested without imposing invariance, since averaging the operator preserves the linear term.
5. **Leading gain.** In (W6) the constant term of the next ratio is the current weighted mean and the denominator is \(1+O(\beta^2)\). The normalized trace on an elementary plaquette has mean zero and second moment \(1/4\) under product Haar. Four distinct incident plaquette traces survive in \(C-P_e C\) and are pairwise orthogonal. This gives the leading coefficient one in the Result. Any positive zeros of \(D_e\) are isolated. If a zero occurs, higher orders in \(s\) might still give a strict gain. When either gap vanishes the corresponding cut has a trial without such zeros.

### 3. Additional full-cut trial

See `ledger/evidence/YM-R145b/full-cut.md`. For the known weight \(w\), the skew operator with kernel \(w(x)w(z)(C(x)-C(z))\) gives in (W4) the Gram determinant of \(wC,w\) for \(\langle\cdot,T^j\cdot\rangle\). The injectivity argument of the Wilson appendix makes this determinant positive for every \(\beta>0\) and \(j\ge0\). This observation avoids the unknown slab function \(T^j(wC)/T^jw\) in the specification of that particular generator, at the cost of replacing every link in the cut.

A separate Opus 5.5 reader received the full-cut note at SHA-256 `bafbfaa85c396f3698caba562cc2489e7580f2bd651f4f0d1a0eae591e483e1d` and the original main and Wilson notes. The response, SHA-256 `34c7ee5f5e437eccc1bed2ece55adc1f64982bc016b804ba7ed00c05022daea2`, accepted the algebra and sign assuming the inherited Wilson results. It did not independently audit (W3). The revision distinguishes \(P\) from its normalized projection, and states the size of the replacement and the limitation to small positive \(s\) at fixed coupling and geometry.

The reader's connected-correlation interpretation is useful. The open-strip covariance and inserted plaquette expectation identify the positive sign. For the magnitude one must also retain \(S_j^2/S_{2j}\) in the chosen operator normalization, as shown in the revised addendum. The report's estimates for the variance of a sampling implementation and the large-volume scale of the gain were not established by the finite argument. No such rates are used here.

### 4. The distinct review of YM-R145c

Kimi K3.1 Pro reviewed the subsequent matched-moment manuscript in a separate reading. The response has SHA-256 `5cf17573225e107f0b4e5ea34999b6152cae6e7d63114f6b38609f49f4a03cad`. The two original inputs in addition to the YM-R145b main note and Wilson appendix were verified in the plan folder with `sha256sum notes/YM-R145c-matched-cuts.md ledger/evidence/YM-R145c/spins.md`.

| Additional input | SHA-256 |
|---|---|
| `notes/YM-R145c-matched-cuts.md` | `56fc4765af82e13ef1eb47ef5a39fc22c5817394bdffd5d24e3367e943cd8310` |
| `ledger/evidence/YM-R145c/spins.md` | `4883cec70ac3c6371c88bc80fb14c4046f33a69ee9919c29778265a2dadbb8e3` |

The reader accepted the fit and its moving-law derivative, the factor of two in the density, the opposite-arc covariance, and the artificial spin calculation, with the following qualifications now incorporated.

* The coercivity bound is uniform in the path parameter at each fixed geometry. The covariance inverse is also bounded on that compact interval. Neither statement is uniform as the regulator changes.
* The original period-\(m\) marginal supplies the desired means. The parameter choice and the residual require additional population moments on modified tori. In the finite matrix example the positive root for \(z^2\) also uses the intermediate block entries. Neither argument assumes the final partition ratio.
* The artificial example's variance is at most \(4p(1-p)=O(m^{-1})\). The scalar variance thus degenerates even though the scalar condition number in the usual relative matrix norm is one. The proof uses a variation bound instead of a uniform inverse estimate. It gives an \(O(1/m)\) upper cost with a large coefficient, without any corresponding Wilson estimate.

## Not done / not checked

No independent review of the original main Gram argument and product-column example is recorded here. The paper calculations do not establish a lower bound on the amount of improvement over a growing sequence. There was no numerical verification or proof that any fixed threshold is passed on actual Yang–Mills regulators. The two-state column demonstration concerns a distinct finite-state system.

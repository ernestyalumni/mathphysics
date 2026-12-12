# YM-R190r | Review of the fixed-coupling heat estimates

## Result

The two checks on YM-R190 and two on YM-R192 support the conditional finite-volume calculations. For the fundamental periodic \(SU(2)\) integral with unit quaternion metrics, YM-R192 reaches \(0<t<\sqrt{60/473}\) at sufficiently large even widths. The uniform example \(t\le7/20\), \(m\ge2^{20}\) is conservative. The proof uses the separate YM-R187 comparison, including its absolute normalization. The running-coupling proposal in YM-R190 Section 7 remains a hypothesis.

## Labels

**conjectured**. Paper review. The separate finite algebra replay YM-R195 does not check heat on manifolds, orbit disintegration, the transfer operator or any limit in the lattice size. Source overlap and the edition of the earlier parity matching are addressed in YM-R211. No inference of priority is intended.

## Evidence

### 1. Operator and measures

There are \(12(2m)^3\) observed spatial links in the lifted four-slice law. A chosen index must satisfy \(1\le n\le m/2-2\), so all four layers are distinct. The matching is applied on the original periodic field. Fixing the two temporal crossings separately is legitimate by rotations of their new slices, including the change of every other edge meeting the rotated sites. In the resulting factorization \(D_{\rm tem}\Pi=\Pi D_{\rm tem}=T\) and both unprojected steps have the same spatial half-weights as \(T\). Each other step integrates its temporal links and supplies the projected kernel. This is the lift in YM-R187 (2). Replacing all lines of the parity matching by identity on the periodic lattice is a different operation with residual holonomies.

On the lift, changing all observed variables costs at most \(12tN\) in log density. Taking its Laplacian gives the lower bound \(-18tN\) because the conditional variance adds a nonnegative term. Thus the conjugated potential is bounded below by \(-9tN\). On one sphere the integral plus the maximum of \(x^2e^{-vx^2}\), times \(e^v\), suffices for the diagonal at \(0<v\le1\). With \(v=(1+t)^{-1}\), \(9tv+\log\sqrt{2\pi}<10\), giving the claimed initial smoothing cost together with the density conversion. Subsequent hypercontractivity is needed only for simultaneous-invariant tests. The order of composition first takes \(2\) to \(1+\exp((\tau-v)/C)\) and then smooths for \(v/2\). The evaluation row bound integrated on a probability space gives the trace at \(\tau\) with the constant included. Only then is one subtracted. Under (3) the exponent in (2) is at most \(1/51\le\log(51/50)\).

### 2. Matching and return to the physical law

The eight binary edges account for the 24 squares without duplication. At each vertex the selected axis is one of four, leaving six incident residual directions. For the six transports around an eliminated link, \(r=6\) gives the maximum of the squared norm of their sum. Consequently \(J_e\le0\) there. The formula with \(d_i\) applies only at \(r<6\). The Grok concern about using the denominator at \(r=6\) is covered by the explicit separate case. Its second concern was the name of the exponential moment coefficient, now explicit as \(L^2=108t^2|v_x|^2\).

The signed junction is \(|V_{\bar e}+V_f|^2\) when both velocities are taken away from the intermediate vertex. Each pair on distinct residual axes fixes one plaquette and one interior junction. Three opposite pairs give the lower bound \(2A_*\) per vertex and hence four times the residual energy after summation. In (6) the determinant after subtracting \(14/5\) has 36 times its value bounded below by \((\kappa-33/5)^2+27/25\). The bracket in (7) stays nonnegative, allowing \(2H'\le t^2/4\) to be used even when \(J_e\) is negative. This yields \((108-112/5)t^2/4=107t^2/5\).

The conditional log moment estimate is applied to the centered derivative of the conditional action. The entropy chain rule and optimization over the exponential parameter charge its covariance by \(L/\rho_Y\) times the square root of the conditional energy. This avoids assuming that the selected variables are independent of the residual field. On pulling the lifted test back, the two bounds on the temporal energy are 12 times each corresponding bank energy. Their minimum is at most six times the sum. Including the spatial derivatives gives seven. In the direct argument with two crossings fixed from the start there is no such pullback charge. Its range \(t<1/12\) is consistent with Shen, Zhu and Zhu, arXiv:2204.12737, (1.2)–(1.3) in dimension four with \(t=4\beta\). That comparison is a normalization check.

### 3. Weighted sphere and exponential rate

The measure divergence adds the negative inner product with the gradient of the log weight. With the notation of YM-R192 this gives \(4D/3=-U-Q\) and \(\int(d^2-|H|^2-2X)=Q-2D/3\). The two trace-free tensors have squared norms \(|v|^2X/2+Y^2/6\), \(2X^2/3\) and pairing \(2XY/3\). The square completion loses \(9Y^2/44\) from \(15Y^2/64\), leaving \(21Y^2/704\). The substitution \(f=\sqrt h\) multiplies the integrated estimate by four in the Fisher identity. The separate variation of the conditional weight within each site is the full coordinate derivative, since its conditional normalizing integral does not depend on that coordinate. Smooth heat converges to the constant and integrates the Fisher bound.

For a selected spin the separated estimates cost \(6t+3t/2\), giving \(3-15t/2\). As Opus pointed out, keeping both terms together leaves \(3+3u/4-3(r^2-u^2)/64\) with minimum \(3-3r/4\) for \(r\le8\). This improvement is used in YM-R201. It leaves the limiting condition in YM-R192 unchanged. For each residual coordinate the correction costs \(9t^2/4\) by the shared \(z,\kappa\) inequality. Together with \(107t^2/5\) this gives \(473t^2/20\). The full Hessian input is YM-R190 (8), now cited directly.

At \(t=7/20\), \(\rho_X=823/8000\), \(\rho_Y=3/8\) and the inherited coefficient after lifting is less than 7000. At \(m=2^{19}\), \(5m/7-1>7000(18+57)(7/10)\), with the derivative margin increasing. For the uncut rate YM-R187 supplies the normalized mixture and comparison \(K_m\le2\log(1+\chi^2_{\rm last})\). Each compact log trace including the constant at heat time at least \(\tau\) is at most \(2B e^{-(\tau-v)/C}\). The Gaussian log trace is at most \(384m^3e^{-m/8}\). Uniform bounds can be multiplied before integration and give (9). The rate deteriorates at the endpoint.

### 4. Physical proposal and reading record

For YM-R190 (11) the orbit-averaged heat rows have normalized square root of the squared norm \(e^{y/2}\). Truncating the unit row at \(e^{y/2}/4\) leaves at least \(1/2\) in norm on a set of measure at most \(4e^{-y}\). This gives the superlinear differential inequality as stated. Equation (12) ensures \(\tau\ge2s_*\), so the subsequent use of the gap has nonnegative time. The proposed superlinear profile would be stronger than the elementary logarithmic estimate. The comparison with a localized Gaussian bump in the revised text illustrates why this is a substantive extra input. No Gaussian tail for the actual orbit marginal was established.

The table records SHA-256 identifiers. The scope, notation and attribution changes following these reports were checked against the objections above.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R190 | Grok 4.7 | 2e3497aa7a8fd5f739e06291642005a854f13cceca5bdd37eb26a9a274eb777c | 9a69a839d275bcc2418341837a169ff46809741791b4112304a992a3835bb5b0 |
| R190 | Opus 5.5 | 2e3497aa7a8fd5f739e06291642005a854f13cceca5bdd37eb26a9a274eb777c | f992d6e9c3134c2964b3ac151cbff5ca4afbe012345f172bfbdec2a2fca72733 |
| R192 | Kimi K3.1 Pro | d1e637cbf6eeb58068dca7cc380a8009c00443699d85ef6a41ce152fabf3126b | f12490a068fbc540ea0fad506ffd08a9637976fc11e15d0fb1b85cb61c6d5ab0 |
| R192 | Opus 5.5 | d1e637cbf6eeb58068dca7cc380a8009c00443699d85ef6a41ce152fabf3126b | c8ae8b64484991b4c3ce7a6d2ecc4931526d179962c97b99576f3a37d7282ae3 |

## Not done / not checked

GAP: the four-slice estimate at physical running has no proof. This review uses the YM-R187 implication and the stated compact heat theory. It does not construct a continuum measure or verify a mass gap.

## Resume here

Use YM-R201 for the joint curvature estimate. For a physical argument compare the strength of the uniform small-support condition with averaged information estimates which can ignore some rare states.

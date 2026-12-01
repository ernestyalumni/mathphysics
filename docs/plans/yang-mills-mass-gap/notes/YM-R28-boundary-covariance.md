# An upper test using a covariance of the two Wilson slab boundaries

For even n=2b with b≥2, the proposed observable is a covariance of left and right boundary forces in a finite Wilson slab, averaged over two ordinary short-period paths. It concerns the complete transfer trace. No full slab kernel value is needed in the definition of the force. In a regular conditional simulation, obtaining equilibrium outer paths and independent tilted interior draws is still necessary. [Preregistered test](../ledger/evidence/YM-R28/design.md) · [Endpoint identity](YM-R13-replica-swap.md).

## Linear upper test

Normalize the strictly positive symmetric half-slab kernel K=Tᵇ using Z=Tr T²ᵇ. Draw (x,y) and (u,v) independently from K²/Z against the two spatial Haar measures. Put A=K(x,y)K(u,v), B=K(x,v)K(u,y), ℓ=log(A/B). Their joint density Q is A²/Z². Swapping y,v exchanges A and B. The complete purity P=Tr T⁴ᵇ/Z² is ∫AB/Z². Thus the deficit 1−P is the expectation of 1−sech ℓ.

**Kernel-checked finite involution inequality.** For positive x,y one has 2(x−y)²≤(x²−y²)(log x−log y). When x≥y, the function log x−2(x−y)/(x+y) has derivative (x−y)²/[x(x+y)²]. Compare it at y. Exchanging the two arguments gives the other order. Integrating the inequality for A,B and using the measure-preserving swap yields

    1−P ≤ (1/2) E_Q ℓ.

Indeed ∫(A−B)²=2Z²(1−P), and the integral of (A²−B²)ℓ is twice ∫A²ℓ. If q is the normalized joint law of one pair and h its marginal, then E_Q ℓ is also the sum of the relative entropies of q against h⊗h and of h⊗h against q. Separate boundary-normalization factors cancel in both differences. This observation explains how the *signed* linear average can be nonnegative. An independent product of four Haar endpoints generally gives the wrong answer. [Finite scalar and covariance declarations](../formal/YMFormal/BoundaryCovariance.lean) · [Linear design](../ledger/evidence/YM-R28/linear-design.md).

## Computing the mixed ratio without normalizing a slab

**Conjectured continuous Wilson application, with a paper derivation.** With x,u held fixed at the left and y,v at the right, discard each endpoint's spatial half-plaquette factor. It cancels exactly in ℓ. Keep the same unrestricted interior product Haar coordinates at all corners. In log-weight convention write H₀ for the interior and F_x and G_y for the contributions of the two boundary layers. For s,t in [0,1] use the exponent

    H₀ + F_x + s X + G_y + t Y,     X=F_u−F_x,   Y=G_v−G_y.

For Wilson nearest-time plaquettes with b≥2, no individual plaquette touches both endpoints. Differentiating the log integral once gives a normalized force average, and differentiating in the other parameter gives Cov(X,Y). At fixed finite volume bounded forces and compact Haar justify differentiation under the integral. The fundamental theorem of calculus, evaluated at the four corners, gives ℓ=∫₀¹∫₀¹ Covₛₜ(X,Y) ds dt. For b=1 a mixed endpoint term can survive even without interior spins. In a binary transfer exp(βxy), the endpoints (1,1,−1,−1) give ℓ=4β while a covariance over empty interiors is zero. This exception matters for the shortest boxes.

Sample one uniform parameter pair. Given that pair and the four endpoints, take two independent interior draws and set W=(X₁−X₂)(Y₁−Y₂). Its conditional expectation is twice the covariance, so E W=2 E_Q ℓ. In particular

    1−P ≤ E W / 4,      E W ≤ 4[1−exp(−1/45)]  implies  −log P ≤ 1/45.

One needs a mathematical upper estimate of this complete expectation for the C44 implication. W itself can be negative. A correlated Monte Carlo pair need not have the required expectation. The finite independent-pair identity, tilted-force derivative and final threshold implication are kernel-checked. The integrated Wilson application is a paper argument. Separately picking the gauges of the four ends preserves the integrated corner ratios but can change intermediate variances.

The earlier, more expensive upper test uses W′ with independent interpolation parameters and independent interior draws conditional on the *same four endpoints*. Then E(WW′)=4 E_Q ℓ² and 1−P≤E(WW′)/8 by 1−sech ℓ≤ℓ²/2. Neon independently recovered the factor 1/8. Kimi recovered the mixed-derivative term that can survive in a one-step slab. DeepSeek gave signed finite covariance examples; its supplied examples have equal point masses. The independent program control also checks unequal point masses.

## Deterministic and sampling controls

**Reproduced.** On a four-dimensional Z₂ spatial one-site torus the three link chains decouple. The directly integrated covariance agrees with the known mixed ratio over all 16 four-sign boundary choices at each of the six registered cells. On the Q₈ torus, the three spatial commutators couple the three holonomies. Simultaneous conjugacy reduces 512 triples to 176 orbits; the restricted transfer includes orbit multiplicities and both temporal and magnetic plaquettes. Integer matrix powers give each true complete purity. A directed logarithmic comparison gives the linear upper statistic. It made the correct threshold decision in all nine cells. Six passed. For exp β=3 and b=4 the true deficit is about 0.014066, and the linear upper statistic is about 0.014191. At b=2 the direct microscopic covariance, with both temporal-link sums, matched the mixed ratio at the registered boundary configurations to within 8×10⁻¹⁵. The spatial one-site geometry does not test a physical scale sequence. [Binary controls](../ledger/evidence/YM-R28/binary-controls.tsv) · [Quaternion controls](../ledger/evidence/YM-R28/quaternion-controls.tsv) · [Implementation](../ledger/evidence/YM-R28/quaternion_control.py).

**Exploratory statistics.** Two separately registered continuous SU(2) experiments on the 2×4 sheet target E_Qℓ/2. One differentiates the integrated layer weight. The other uses the forces of elementary temporal Wilson plaquettes before integration. In the elementary version the two middle spatial links are independent tilted Haar quaternions conditional on the remaining temporal links. If X,Y have conditional means m_X,m_Y and conditional covariance c, the conditional mean of the two-replica W is (m_X−m′_X)(m_Y−m′_Y)+c+c′. Omitting the last terms would bias the result. Each pilot has a group-level readout and a separate analytic outer reference. A nondegenerate four-dimensional middle slice also has spatial plaquettes, which couple its links. [Integrated-layer design](../ledger/evidence/YM-R28/sheet-pilot-design.md) · [Microscopic design](../ledger/evidence/YM-R28/microscopic-design.md) · [Elementary-force implementation](../ledger/evidence/YM-R28/microscopic_pilot.py).

The original 64-group reductions reproduced all twelve three-standard-error agreement decisions. Eleven met the standard-error target 1/240. The raw microscopic product at β=4 missed it (SE 0.009534). Conditional integration gave 0.065535 (SE 0.003192), with a paired difference of −0.006076 (SE 0.002443) from the same-endpoint reference. These are exploratory two-dimensional statistics.

The outstanding dynamical estimate is E W≤4[1−exp(−1/45)] at bounded physical short size on the actual bare coupling trajectory. In a large transverse volume the two forces sum many plaquettes. Even where their connected mean is small, the signed product can have substantial variance.

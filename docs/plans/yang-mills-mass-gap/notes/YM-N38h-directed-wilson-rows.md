# YM-N38h. Certified whole-slice corner comparison at temporal 2.3898 and spatial 1

## Result

At temporal beta=11949/5000 and spatial beta=1 on the three-face open SU(2) corner, the N38g normalized full-Wilson row variance e is at most .092258650. This is below 1/8, giving the N35 one-stride all-pin comparison at q=1/2 for every ordinary periodic time geometry admitting the two ancestors. The prior analytic bound holds for all |beta_s|<=.30. The additional result is at spatial beta=1 specifically; this calculation interpolates no interval.

The finite-point controls all met the local row target at each of the five spatial couplings. At spatial beta=2 and 2.3898 the whole-slice bound remains above the threshold. In particular at equal spatial and temporal beta=2.3898 the largest of eleven tested row uppers is .029621213, but the all-x upper is .195354775. The isotropic stride-one sufficient test is unresolved. The previously certified ordinary stride-two result on this corner is unchanged.

## Labels

Finite-regulator derived sufficient test using the proof of YM-N38g and the directed N39d magnetic Gram. The method includes all spins and the actual positive return arc. It does not evaluate the normalized conditional pencil, identify a worst pin, or establish spatial-volume scaling. Independent arithmetic verification is reported below.

## Evidence

The N38e raw basis supplies all 47 states with cap two and their Haar norms; each coefficient is the product of full Wilson Bessel ratios with radial lengths one and rim lengths two. The exponential magnetic Gram is the exact-CRT N39d interval fixture with SHA-256 8d0b5a13d9b213cce2da7e6bfc958ede56ca4b5c885e7117315bf802a10cf90f. The checker verifies these inputs. It contracts signed covariance intervals G-mm*, with the exact constant direction centered out. For the global upper it instead sums absolute covariance contributions against per-state sup bounds, and subtracts absolute mean departures from one. The normalized full D floor .307147677 is available from N38d. All omitted states with maximum twice-spin 3 through 7 are charged individually with squared eigenvalues and spanning-tree bounds; all higher labels use a positive factorial union tail. The square root of the weighted squared tail bounds the error both in means and in standard deviations by N38g (3). The positive ratio is compared to 1/8 only after squaring and outward propagation. All primary comparisons use rational endpoints.

| Spatial beta | Full-profile L² tail upper | All-x variance ratio upper | Fixed rows passing / tested |
|---|---:|---:|---:|
| 0 | .000519266 | .045107729 | 11/11 |
| .3 | .000800770 | .056728309 | 11/11 |
| 1 | .001936559 | .092258650 | 11/11 |
| 2 | .005198964 | .162241976 | 11/11 |
| 2.3898 | .007115273 | .195354775 | 11/11 |

At spatial beta=1 the all-x e bound alone suffices: integrate the squared undressed kernel in the actual magnetic slice weight, divide by its squared actual row mean, and subtract one. The N38g convex-mixture estimate bounds both actual directed row diameters by [sqrt(e(1+e))+e]/(1-e). Applying both contractions to centered K1 and using K2>=0 gives the claimed q sign. A finite-point pass proves only a row bound, independent of how small its reported number is.

The decision design is at 514cc6360 and primary reader at bc004b663. In ledger/evidence/YM-N38h run python3 -B row_bounds.py GRAM_CSV N38E_DIRECTORY OUTPUT_CSV. The small single-core primary completed once and its complete 60-row table is pinned at 77985af62. No adaptive cover, change of coupling, or additional pin search was performed.

**Independent replay and original failure.** The Grok-family reducer was generated from the blind specification. Its interface and Bessel denominator handling were repaired before either primary or independent acquisition. The first independent reduction on ARM64 used a tighter union-tail expression than the one registered. It matched all 60 decisions, but **410 of 420 numerical endpoints failed** the preregistered 1e-7 absolute tolerance. The largest difference was .000242486903342 in the isotropic global ratio upper. That run is preserved as a failed numeric comparison. The independent reader was then separately frozen with the registered union-tail formula restored, and rerun on ARM64. It matched all 60 keys and decisions and **all 420 endpoints** within tolerance; maximum absolute difference was below 9.90e-19. No primary input, source, acceptance rule, or result changed between the two comparisons. Both comparison transcripts record the independent file digest and the worst exact rational difference. The corrected independent result checks these finite enclosures numerically; the physical sign also requires the analytic hypotheses and argument of N38g.

## Not done

A stronger all-x bound or a separately registered certified cover is needed at the unresolved couplings. No interpolation between the discrete couplings, physical spatial-volume extrapolation, or inference about the continuum mass gap was made.

# YM-R239r | Seven-link estimates and the exterior moments

## Result

The conditional coefficients and the finite inverse-moment estimates pass with the stated inputs and one fixed packing. The strict upper endpoint for the moment remains excluded.

## Labels

**conjectured**. Paper audit. Opus and Kimi read YM-R239 at f716e5d5. Grok, Kimi and Opus read YM-R241 at afd2423d. The coordinating checks cover clarifications cda0f835 and 08da53a5. No measurement or formal replay.

## Evidence

The block reviews recover the four favorable rows, including \(436/t\) for \(t\ge100\) with \(E_*\le81/20\). In the radial comparison the lower ratio uses decreasing \(b(r)/r\) and the upper ratio uses increasing \(b(r)\) and \(R_i\ge r_i-1\). The weak-vector row needs the separate reversed integration. No lower bound on every effective radius is needed there.

Opus correctly noted that a log partition ratio per volume alone does not imply an exponential bound per specified face. The missing step in the supplied excerpt was YM-R174 (1). One must use the union of all incident four-cells and its fraction of the volume, with at most four cells per face. The clarification in YM-R239 Section 6 invokes exactly this input before applying the uniform log ratio and Markov. The estimate concerns prescribed sets.

For the two exact factors the projected fibers are circles, with the boundary case a point. The path through maximizing points and the lifted chord costs at most \(3\pi\). The exponential oscillation of the remaining terms is paid once. The ordering of the two retained deficits gives the threshold \(p_*=14013/1600\). A strict \(p<p_*\) permits a tilt \(\gamma\) strictly between \(p/p_*\) and one. The resulting exponential slack absorbs the polynomial terms. Equality at the endpoint would lose this argument.

Grok raised two objections. The disjointness requirement is valid and is now explicit. In one packing every face is assigned by its unique selected edge to one block. A product over exterior links additionally requires disjoint sets of incident blocks. No estimate is claimed for a product with repeated blocks. The proposed larger lower cutoff \(t\ge436/3\) is unnecessary. The favorable charge obeys \(C_b\min(108,36 C_b)\le36 C_b^2\) also when \(C_b>3\). Thus the six incidences and prefactor four give \(864\cdot436^2\) without selecting the quadratic branch as the minimizing branch. The exceptional charge uses the other upper bound \(108C_b\). These two inequalities are unconditional.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R239 | Kimi K3.1 Pro | 80509f48eb5b706b56ea24204b9e0095f5d495983e94dd8d8accee3f11a3cf10 | 78e12652eecba6ff02f23ecbbad222cd1d3e7844516c5dcd776c56429900a592 |
| R239 | Opus 5.5 | 80509f48eb5b706b56ea24204b9e0095f5d495983e94dd8d8accee3f11a3cf10 | e1d5df08144af933cdf789805d54e3653f471a43f8c8e478da8468b92cafe97f |
| R241check | Grok 4.7 | d77f0f7542eac1bfa41066086bf0ae93612ad32ac327264287874f41a29d0ddb | bc49e0ed6642724038e25ca8ca5e083273fa39aed9dbe33f969b8f02c544465d |
| R241check | Kimi K3.1 Pro | d77f0f7542eac1bfa41066086bf0ae93612ad32ac327264287874f41a29d0ddb | 4f534c19ca667136d94172b96e0d097561100f51bcde3fe5fffa6fa0d9f7b81e |
| R241check | Opus 5.5 | d77f0f7542eac1bfa41066086bf0ae93612ad32ac327264287874f41a29d0ddb | e8cb2f5cf9fac89e7f03f30ed699176242442ea92b996c71adb7650dd2bc26b5 |

## Not done / not checked

GAP: The proof uses the specified descent, one-spin and localized moment inputs. Inverse moments of the diagonal majorant do not establish the entropy inequality for the interacting exterior or a mass gap.

## Resume here

For a residual estimate keep the exponent of every repeated face or block and record any required conditional tilt.

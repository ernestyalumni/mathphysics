# YM-R244r | Central barriers and the residual gauge forest

## Result

The conditional sphere and block estimates pass. The forest count uses the specified packing, periods and component-size cap. The form bounds have distinct directions.

## Labels

**conjectured**. Paper audit. Opus and Kimi examined YM-R244 at 4e4e1d2e. Opus and Grok examined YM-R245 at 6b9a52d6. The clarifications are at fafdaa64 and 93fa95d9. No measurement or formal replay.

## Evidence

The central-sphere semicircle argument gives the scale \(3/7\) in the comparison and the uniform loss \(2\log 19\) per factor. In the secant comparison the two integrals of deviations from the average slope over the full chord agree. This handles a partial chord and gives zero excess at zero width. Deletion and interpolation yield two upper bounds. Taking their minimum at fixed block size gives the smaller admissible exponent. The six-vector obstruction uses freely chosen vectors, with an equatorial maximum \(6\sqrt{1+\sqrt{2/3}}\) below \(6\sqrt2\).

Kimi questioned the transverse period for growing block lengths. The period itself is at least \(LM\), including at fixed \(L>0\). For \(\ell=O(M^\gamma)\), \(\gamma<1\), \(2\ell/(LM)\to0\). The amended version states the strict geometric hypothesis and the limiting calculation. The conditional charge also needs the stated slope restriction.

For the forest, Grok asked for the missing-direction divisibility and explicit verification of connectivity. The stated fourth side \(2m\) is divisible by four for every even \(m\). The listed three paths in each transverse layer include the six distinct interior vertices and exhaust its nine surviving edges. The two layers join by an available link. A spanning forest on all sites with at most 16 sites per tree removes at most \(15V/16\) edges. This construction attains that number. Subtract it from \(23V/8\) to obtain \(31V/16\), i.e. \(31/64\) of the original \(4V\) coordinates.

Retained-link derivatives alone give the diagonal lower bound because left and right translations are isometries. The opposite comparison pays for walk lengths and repeated tree incidences. With at most \(4s+1\le33\) incidences downstream of an elementary edge the upper bound is \(1+8\cdot33=265\). The exact Haar quotient acts on the root-invariant class. A form-order bound on the diagonal blocks of the inverse passes their scalar moments, without implying a corresponding order for arbitrary positive powers of the full inverse.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R244 | Kimi K3.1 Pro | 42a79d95aedac879b7d1f155097303a7cc98d2749f1717e948ac09eebf673965 | 4446b377b3daa9c1d0ff8017291bfa7b8fff32405cdde1d77ece1545441fc461 |
| R244 | Opus 5.5 | 42a79d95aedac879b7d1f155097303a7cc98d2749f1717e948ac09eebf673965 | 1cdf2fbea23dacb04fd27b8ac372815611663174df3195ecc25ceebf86872327 |
| R245 | Grok 4.7 | a1f38f4fbe472f6cb52887c7ca975dbdb4f0982976d81fda0f8a3eeacb428c2f | e783ec854cc273444af549779c99d7795775a9e707a401ee729293c940463e32 |
| R245 | Opus 5.5 | 1fa139251ba9fb245c24b0650713df12f8ac5bf266553ae14e9aa15d31cc531c | dd6c865d2ef98282f12c0886eacd0d158fe395bc2fce2368d00f422ad4c5b705 |

## Not done / not checked

GAP: The interacting exterior entropy, alignment of large gradients with small coefficients and the physical return remain uncontrolled. The geometry and metric inputs of YM-R238 and YM-R240 are imported.

## Resume here

Retain actual periodic side conditions and test the remaining weighted law after disjoint reductions.

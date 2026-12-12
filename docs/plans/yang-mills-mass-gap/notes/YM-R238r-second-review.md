# YM-R238r | Block geometry, conditional cost and the explicit packing

## Result

The block estimate in YM-R238 and the construction in YM-R240 survive the checks. The latter removes exactly \(9V/8\) of \(4V\) links by conditional integration and works for every even physical \(m\ge8\). The former pays for their conditional entropy under its stride conditions. The two statements leave a weighted gradient on an interacting marginal.

## Labels

**conjectured**. Paper checks with five independent readings from three model families and a Codex adjudication. No kernel claim or measurement.

## Evidence

The readings of YM-R238 use a598f191 and those of YM-R240 use 730b8057. The clarifications at 01525be8 and e2c91616 preserve the constants and the chosen packing. The hashes below cover the public mathematical inputs and the individual replies. Agreement between readers does not establish the unverified physical hypothesis.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R238 | Grok 4.7 | 35beefbb955225cc1b9f9f9cc2979308f027db6d684513c6444d8ace6700ccfb | ee1b577dd14084d16a7089db12c1709b9ea5d83a0494905f876adb1fd6a86eec |
| R238 | Kimi K3.1 Pro | 35beefbb955225cc1b9f9f9cc2979308f027db6d684513c6444d8ace6700ccfb | 728035b41c644c83aa03f498a31ddce495d7548bcb5524e9ba802f84e28e4f51 |
| R238 | Opus 5.5 | 35beefbb955225cc1b9f9f9cc2979308f027db6d684513c6444d8ace6700ccfb | 58d3f84b90ff1435cad9ea5382a7d5cdcf1e262b6f20dacb38b976d3dc171310 |
| R240 | Grok 4.7 | cf94aa07879dd18fe395a07a7cd44fc019523a1f0c7977c52d34072f9ff24e7b | 665698af88fbffd4efadb7259ef0e4603577dc8d7cffeaeb79189dbea89e7668 |
| R240 | Kimi K3.1 Pro | cf94aa07879dd18fe395a07a7cd44fc019523a1f0c7977c52d34072f9ff24e7b | 7ea469ab694ae7c70b2027b1a86c808ad9cca0189fe0a9866534695410b1e1a6 |

### 1. What is actually independent

On the parity matching, opposite parallel edges of a single unit square cannot both be matched. Eight matched edges have three incident binary squares each, covering the 24 squares once. The two directions of traversal of one oriented lattice edge give the same spin with inversion. Its six plaquettes use six different three-link detours. Period at least four prevents the two adjacent levels of any transverse axis from identifying. Thus a residual center occurs once around each of six distinct selected links. Requiring at most one center on each list of detours excludes every face coupling two different blocks. Grouping by the unique selected link is a partition of the faces. Each seven-link group accounts for 36 faces and each singleton accounts for six. At fixed exterior the full Haar measure and the Boltzmann weight then factor over these groups. This argument gives no independence of different exteriors.

Inverting a center or a selected spin in a detour is a fixed real orthogonal conjugation in quaternion coordinates. Each centered route is linear in its center after all exterior links are fixed. Consequently the relevant normalizing factor really is \(j(t|v_i+O_i x|)\), even with reversed links. The scalar excess for \(R=\sqrt{1+a^2+2au}\) above its chord \(A+Bu\) is \((B^2-(R-A)^2)/(2A)\), where \(A=\max(1,a)\) and \(B=\min(1,a)\). This is valid at the zero-length endpoint. The concavity of the log spin integral in squared length and of \(s-\log j(s)\) in length gives both sides of the corresponding bound on the log weights. The chord slope vanishes when \(a=0\) and its unit direction is immaterial. The oscillation is at most \(t\sum B^2/(2A)\le3t\). Normalization cancels in the ratio of maximum and minimum densities. Thus a single-tilt Poincaré coefficient \(1/3\) costs at most \(e^{3t}/3\) here.

### 2. Differentiation and the budget

The independent conditional spins have variance at most \(1/4\) on unit linear observations. The squared score of their sum at a unit center velocity has variance bound \(6t^2/4\). Multiplication by the conditional variance coefficient \(1/3\) gives \(t^2/2\). The ordinary variance decomposition supplies the extra \(1/3\), giving YM-R238 (4). Its slack at \(t=0\) is harmless.

At the exterior derivative, a seven-link group has \(6\cdot2+30\cdot3=102\) exterior occurrences, bounded by 108. The mixed derivative sees at most \(6\cdot3\) incidences at one interior link, and each face is counted at most twice on summing over interior links. This gives the two upper bounds with constants 108 and \(36C_b\), respectively. The factor \(t^2\) is paid once. Each exterior occurrence carries its multiplicity \(n_{be}\), with sum six over all blocks. As uniform upper bounds, these constants also cover the smaller singleton lists.

Conditional oscillation of \(\log h\) by at most \(\log2\) gives \({\rm Var}_b h\le8C_b(\mathbb E_b h)\mathbb E_b|d_b\sqrt h|^2\). Cauchy on a single block and then on the remaining blocks bounds the differentiated covariance divided by \(2\sqrt g\) by \(\sqrt{2 C_b V_b[v,v]\,\mathbb E_z|d_b\sqrt h|^2}\). Reserving half the block energy gives the factor four in the inverse metric. The unused half absorbs the entropy price at \(\theta\ge16\max C_b\). Averaging preserves the exact pointwise mean. No derivative bound on the original time-zero posterior enters here.

The shortest distance is of order \(m/\log m\) on the indicated list with \(m\ge16\cdot 2^J\). The optimizer slope gives \(7\cdot72\pi t/\alpha<\log2\) at \(\alpha\ge2800t\). At fixed multiplier the full time allowance grows at least as \(M^2/(\log M)^3\), against \(M^{3a+o(1)}\). Thus the sufficient uniform comparison works for \(a<2/3\). A reader requested that the size condition on the list be restated. It now appears explicitly. Suggested smaller counts in the score estimate would change only the slack.

### 3. Parity, seam and dimer checks

For the class with center axis 1 and missing axis 4 the eligible lines have transverse parity \(001,110\). A selected link along axis 1 is between the candidate lines shifted in the two signs of axis 4. Their half-coordinates are cyclic neighbors modulo \(n_4/2\) and have opposite parity since \(4\mid n_4=2m\). At a selected direction 2 or 3 exactly one endpoint is on a candidate line. The choice alternating along axis 1 selects exactly one center there. No selected link of direction 4 is used. The candidate vertices number \(V/4\), and the selected centers pair them within their lines. Thus \(V/8\) centers use \(3V/4\) selected links, leaving \(V/4\) singletons. The remainder is \(3V-V/8=23V/8\). Each same-direction center consumes two selected neighbors in that direction, so there cannot be more than \(V/8\). The unrestricted counting bound is \(V/6\). Complete coverage would require \(V/24\) centers omitting each given axis, hence \(3\mid m\) for \(V=8m^4\).

One report objected to the count of 27 batches on the other parity of \(m/2\). That objection uses the wrong period. When \(m\equiv2\bmod4\), the missing direction \(c=1\) has \(n_c/2=m/2\) odd. A proper three-coloring of that cycle separates parallel candidates, and the addition of the starting parity along the center axis separates candidates sharing an endpoint. Three ordered classes use three batches. The other nine have \(n_c/2=m\) even and use two each. The resulting bound is \(3\cdot3+9\cdot2=27\). When all four periods are multiples of four the bound is 24. The wording about ordinary integer differences across a seam was corrected to modular adjacency.

The translation by the sum of the first two coordinate steps flips the partner bit, up to complementation on each transverse triple. It maps matched lines to disjoint lines of residual links through every site. For the alternating dimer choice each original selected edge sees two endpoint dimers and one parallel dimer, the latter by the same half-coordinate parity. They are distinct. A subset meeting every triple once would therefore cover all the selected links. No existence of such a subset is asserted.

## Not done / not checked

GAP: the exterior marginal includes the block partition functions. No argument makes its entropy cost small at the required simultaneous distances. The several batches each concern the original conditional structure and cannot be integrated successively using the same estimate without new work.

## Resume here

For contrasts between the uniform bound and typical blocks, check the aligned criterion and the joint moments on one fixed disjoint packing. Retain the score of its conditional law when differentiating any further projection.

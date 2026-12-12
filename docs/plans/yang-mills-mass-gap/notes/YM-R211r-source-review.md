# YM-R211r | Review of coupling, parity and source scope

## Result

The two independent readers support the arithmetic of the comparisons in YM-R211. They identified a direction label error, a possible ambiguity in the bad-cube event and missing qualifications on the volume limits and the transfer input. These have been corrected. The sphere inequality for the first positive eigenvalue, the covariance bound and the matching have explicit earlier statements. A citation of those statements does not cover the remaining finite-volume calculations.

## Labels

**conjectured** for the analytic comparisons. Source consultation and mathematical review had different scopes. Codex consulted the versioned preprints for the locators. The other readers tested the transcribed statements and their consequences. Neither independent reader authenticated a versioned source or replayed an external certificate.

## Evidence

### 1. Edition and normalization

The direct checks included the v1 one-spin statement on printed p. 7 and the v4 cover, small-coupling statements, matching table, sphere results and bad-cube discussion. The project should cite v4 by the three names on its cover and keep its date distinct from the initial deposit. In particular the numerical endpoints in the versions must not be pooled into a single estimate. The locators and the different values are in YM-R211. The report is limited to what the cited editions state.

For \(SU(2)\), \(N\beta\operatorname{ReTr}=4\beta\operatorname{ReTr}/2\). An action constant independent of the links disappears on normalization. Thus \(t=4\beta=\beta_W\), and the six staples have joint coefficient of norm at most \(6t\). A unit quaternion has squared matrix distance from identity \(4(1-\operatorname{ReTr}/2)\), so the bad-face threshold in the scalar price is \(\rho^2/4\). These two factors of four arise from different operations.

The positive test functions in the v4 first-gap comparison yield a lower bound three with an excess proportional to \(\kappa^2\sin^2\theta\) in the interior. Strictness for the first positive eigenvalue at nonzero tilt is consistent with that proof. A comparison of **all** ordered eigenvalues requires the separate domains, multiplicities and iteration in YM-R201. A covariance bound on the linear coordinate functions does not automatically control all Lipschitz tests.

### 2. Which periodic links may be removed

The R190 pair \(0010,0110\) differs in the second position from the left. The correct labels are direction 2 in the one-based convention and direction 1 after shifting to zero-based labels. Swapping the last two axes gives \(0001,0101\). Applying the same permutation to every vertex and direction gives the stated table comparison. Opposite parallel edges in a matched direction differ on all three transverse coordinates. They cannot lie in a common binary square. Adjacent matched edges would share a vertex, also impossible. The 24 incidences therefore give exactly one match per square.

On an even periodic lattice the lifted selected edges are entire straight lines. The product around each line retains its conjugacy class under every site rotation. We checked the free-box and residual-holonomy qualification in v4, §III, including its note on p. 8. The periodic integral factors conditional on the remaining variables by the one-selected-link property. Replacing each link integral by evaluation at the identity would change the law. This distinction is essential for applying the tilted-sphere estimates in YM-R190 and YM-R201. The latter restores all selected variables by conditional variance and uses YM-R198 for the finite strip.

### 3. Large fields

An elementary hypercube has 24 square faces. The event used here is a bad plaquette **among those faces**. In the pattern with every cube bad, each face can witness at most four cubes. Combining the multiplicity four with the scalar cutoff gives the factor \(1/16\) in the per-cube lower action. There are \(3^4-1=80\) neighboring cubes under corner adjacency. Recording a depth-first traversal of a rooted spanning tree uses \(2(r-1)\) moves for \(r\) cubes. This checks the animal upper bound conditional on the printed joint probability inequality.

For fixed \(B,\rho>0\), \(t=(B+o(1))\log L\) gives exponent \(4-rB\rho^2/16+o(1)\) in powers of \(L\). A fixed integer above \(64/(B\rho^2)\) thus suffices asymptotically, without any assertion of a feasible onset. With only \(t(L)\to\infty\), \(q\to0\) at a fixed cutoff. Eventually one can for instance take \(r=\lceil 10\log L\rceil\) since \(6400q\le e^{-1}\). This gives vanishing physical diameter at fixed physical side, allowing the number of lattice spacings to grow. The occurrence of at least one bad plaquette concerns a separate lower bound. No inference of worst-exterior control or of small global relaxation time is valid from these estimates alone.

The stated single-face tail reduces to a prefactor of order \(t^6\) times \(e^{-tu/4}\) for \(0<u\le1/4\). Integrating \(2u\,\Pr(c_p>u)\) with the minimum of that bound and one gives an upper estimate \(O((\log t)^2/t^2)\). This is a limitation of direct integration of the printed expression. A log-free exponential moment as used in YM-R207 has a different proof in YM-R174 and a different geometry.

### 4. Reading record

SHA-256 identifiers refer to the mathematical packets and replies. The original packet preceded the corrections in YM-R211. Its transcriptions were subject to the separate checks above.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R211 | Kimi K3.1 Pro | 554ac5a2c52a75d1324236b82d4a59f2e4718f2bcb61faf137fededbeeaece13 | 469055e278350a6e7ef74129b9a330debe6f41f610689fbc3d251af2ab8c05bd |
| R211 | Opus 5.5 | 554ac5a2c52a75d1324236b82d4a59f2e4718f2bcb61faf137fededbeeaece13 | 347fca428c1b8858d9121aa11958369294d65b025629b32bbcff7699882ec77d |

## Not done / not checked

GAP: no independent interval replay, audit of all external arguments or transfer to a running-coupling gap was made. Edition-specific statements remain attributions. No claim of priority follows.

## Resume here

For a manuscript retain the source list in YM-R211, put the normalization next to the first use and state the periodic boundary conditions wherever the free-box argument is discussed.

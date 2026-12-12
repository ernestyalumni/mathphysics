# YM-R177r | Audit of wall histories and the exact discrete separator

## Result

The arguments in YM-R177 and YM-R179 support an approximate reconstruction from the walls, with a total error tending to zero. YM-R183 and YM-R186 instead give exact conditional reconstructions at the expense of auxiliary labels. The final construction permits a countable prefix code with an expected \(o(V)\) bits and includes the wall data. This conclusion is compatible with an unbounded amount of information about the opposite collar.

## Labels

**conjectured**. Eight paper readings across Opus 5.5, Kimi K3.1 Pro and Grok 4.7. This audit resolves objections to the specified finite-volume steps and checks the revisions against the readings. The imports on price moments, spatial growth and transfer remain separate. No numerical or formal verification.

## Evidence

### 1. Wall witnesses, assignments and total error

The Opus reading of YM-R177 recovered the endpoint frame change, the conditional spin chain and its use for relative entropy. Conditional on the walls and the unordered pairs of spatial paths at each time, a temporal-link-integrated transition has two product weights, for keeping and for interchanging the paths. Their normalized difference is the signed transmission \(\rho_j\). With fixed boundary assignments the central signed bias is \((a+b)/(1+ab)\) for the two signed transmissions from the ends, so it suffices to bound the absolute products on the halves. For \(a,b\) of opposite signs the ratio has magnitude at most the larger magnitude, and for equal signs at most the sum. This also covers a single perfect transmission when the posterior exists.

What matters for (7) is the existence of a low-price realization giving a cross-ratio bound. Absolute transmission is invariant under reassignment. The *sampled* low-price events use both original temporal fields, and need not be invariant. Conditioning on those events before computing the assignment probabilities would give an unjustified chain. The revision distinguishes the witness from the subsequent unconditional probability estimate. Choose the price moment parameter and its constant first, then the good threshold, then the width coefficient in \(R\lesssim c_\delta(\log M)^{1/6}\). It must make \(q\exp(-C_bR^6)\) grow as a positive power of \(M\), where \(q=\lceil M^\delta\rceil\). The polynomial number of columns and the entropy conversion then preserve faster than inverse-power decay.

The two disjoint center costs add by relative entropy before forgetting the outer data. Marginalization costs nothing. For the affinity of two copies and their swap, distance of square roots is at most \(\sqrt{2\epsilon}\) on the two-copy space if the one-copy divergence is at most \(\epsilon\). Taking the difference of two unit-vector inner products costs at most \(2\sqrt{2\epsilon}\). This gives YM-R177 (11) with the stated unscaled error.

### 2. Dirichlet slab

Opus and Kimi both distinguished the coordinate space for the Gaussian integral from the space for minimizing its exponent. The boundary frames depend on the common wall. Each end frame then depends only on that wall and end. Haar changes of the free links apply to each of the four kernels. A cap coordinate cannot be chosen afresh in a frame depending on the opposite cap. The determinant for the four integrals is the same full tree-coordinate determinant. The transverse projection after temporal minimization is used only for the minima.

For the quadratic inverse, the transverse spatial energy has lower bound of order \(R^{-2}\). The Chebyshev approximant of degree below the distance between the first and last interior time layers has zero block there. The remaining kernel is bounded by \(2\alpha^{-1}\exp(-2k\sqrt{\alpha/b})\) on the indicated spectral interval \([\alpha,b]\), giving the \(e^{-c h/R}\) in YM-R179 (13). The determinant comparison and the tail outside the small chart require the separate compact estimates. Taking \(h\) of order \(R\log t\) and the cutoff in the order stated in YM-R179 yields the claimed log cross ratio. The \(O(M^{-D})\) reconstruction charge uses sufficiently many good slabs for that particular \(D\) and \(m=LM\) with fixed \(L\). With \(q\) of order \(R\log M\) a wall fraction of order \(1/R\) costs order \(V\log M\) links.

### 3. Exact conditional reconstruction and the challenged normalization

Opus and Grok considered YM-R183, including a second Grok reading. The required product \(\mathcal E\times\mathcal B\) can contain expensive pairs. A cheap partner for each end and the two-pair bound on the mixed term show that the exchanged *quadratic* minimum is small as well, because the other exchanged minimum is nonnegative. This allows the compact comparison on the whole product. The cap tags control the low frequencies, and the high frequencies incur the Dirichlet attenuation. Both half-cylinders include their closed end layers. The intervening factor has only crossing faces. The realized halves below the price threshold themselves witness membership in the two projections with the given closed tags. This explicit inclusion, now in Section 4, allows the separate price tails and a union bound, with no independence assumption.

The initial Grok objection to the common density supposed that the integral of a maximum on \(B_*\) needed to be at least one. It need not be. For \(b(z)=\mathbf1_{B_*}\max_{e'}p_{e'}(z)\), the cross-ratio bound at \(z,z'\in B_*\) gives
\[
        b(z)p_e(z')\le e^\eta p_e(z)b(z').
\]
Integrate in \(z'\) over \(B_*\). When \(\int b>0\) this proves \(p_e\ge e^{-\eta}p_e(B_*) b/\int b\) for admissible ends. In the zero case no success is used. The second reading independently recovered this step. Given the walls and full caps, column randomness is independent. A success has this same normalized law for all admissible end data of its tag, and failed center data are recorded. Therefore averaging out the true caps, which can be correlated after the flags, leaves the given product reconstruction. YM-R183 has both an \(o(V)\) expected count of **continuous** labels and an \(o(V)\) discrete cost. This is different from a bit count for the whole record.

### 4. Passing to strings

Grok requested the exact link between the representative-wall kernel in YM-R186 and the short slab in YM-R183. In YM-R186 (5), \(L^0\) factors into the two **exact** compact half integrals and the middle kinetic factor, up to wall-only factors. Those factors and the middle factor cancel in the cross ratio. Gaussian integrals only estimate the compact integrals. The error is already in the exponent \(\eta\). Replacing an exact half integral by a Gaussian in the decomposition itself would spoil exactness. The revision displays this factorization. The additional shrinkage gives residual at least \((1-e^{-\eta+\delta_t})L\) with \(\delta_t=o(\eta)\), hence a uniform lower bound \(c\eta L\). This controls relative oscillation on refinement cells after the eligibility bit has been fixed.

Both readers supported the countable expansion and separate treatment of the wall labels. Zero mass branches are irrelevant, and positive-measure representatives are selected through the finite coarse partition and the measurable residual scheme. The dyadic refinements have a length tail with the explicit scale in (18). With \(R\) of order \(t^{1/40}\), \(R^{-3/4}=O(t^{-3/160})\), giving (17) including the base labels and private randomization estimate. Finiteness is almost sure. A fixed maximum length would imply finite rank for the opposite-slice law by a finite mixture of products. The infinite-rank argument applies once the other slice belongs to the exterior. It has no implication that the mean length must be infinite.

### 5. Enlargement and remaining charge

The endpoint bounds in YM-R183 (17) and YM-R186 (20) use \(4\log S_d-2\log S_m\). In particular one needs the step \(\log S_d\le K(d;m)\) before the spatial comparison, using \(S_{2d}\le S_d\). The Opus reading of YM-R183 requested this step. Kimi requested an explicit growing hit scale in YM-R186. The amended notes specify \(m_0=L_0 M\) at a fixed positive multiplier, with \(M\to\infty\). For \(m=6j m_0,\ u=m/3\), the collar thickness is eventually less than \(jm_0\), so \(u\le d\). The spatial factor is \(5^3\). The fixed \(j=600\) gives an upper bound on \(2I\) of \(4\cdot5^3/[(1699/100)400^2]<1/40\). The same mesh and bare parameter enter both costs. The multiplier is chosen before asking for arbitrarily fine hits.

By data processing in the other direction \(K_m\le k(S_X,S_Y)\le2I(S_X;S_Y)\). The upper bound \(2(\log 2)\mathbb E Q\) can grow like \(Vt^{-3/160}(\log t)^{7/4}\). No estimate in these papers makes that upper bound small in absolute units, and no failure label may be silently omitted.

### 6. Reading record

Hashes identify the public mathematical packets and replies. R183a is the follow-up on the common part. The replies cover the versions supplied to the readers. The later corrections described above were checked against their mathematical arguments.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R177 | Opus 5.5 | 3edf0dc33d25c06340ee04e508e3506130fa9680c7d82269f58c845e1c7182f1 | 92d1637515e018a13ba8843d249917ee02e39422a4286124f7272c9c29d7466f |
| R179 | Kimi K3.1 Pro | 4445ed7ca6e770afbb73a67d05ab3f898da5a79dddedba46f46a7177b4a946b5 | a5de500c43641122624086d022f12ac052ed66c2fee5e651fab05462e260dfd3 |
| R179 | Opus 5.5 | 4445ed7ca6e770afbb73a67d05ab3f898da5a79dddedba46f46a7177b4a946b5 | 1413bff9e2fde7f4b862399e7b928a80dd9311666511adf23234d88947269d9e |
| R183 | Grok 4.7 | ef564bfb2813845e23da5571ebf39ed9f98e367edcaf4bf471645faf0afb8e73 | b88be4713f4758aaafa01957bbbfd62b5a15481c791ba5aa9210ccec39618998 |
| R183 | Opus 5.5 | bf04ae201de81c16c74c9946df2b78f73b70f0346c3b3194343a66b1b43cf245 | abf7cefbe5586535d9d668d282c54efaa75d5165edb673dc410c5a92ca6a3301 |
| R183a | Grok 4.7 | 1ee753adf07da7d68318c17b50eb8aabfa1ebb2970347759160268bda0745806 | fabcab113d9fbe311640564e3ac45f05da022896e64814a5fca64a1852c5eab0 |
| R186 | Grok 4.7 | 02ffd2529a087fdddcb1ebbcbcced561883c6b57b67ef84f80feb8fa37700e1c | 7864432f38af2766488de42c9495cee9ac56734fe06102c23c8499385e8e1cf8 |
| R186 | Kimi K3.1 Pro | a5a412dc5179d6a1490be315454d0d7de38fedb9fa2d0383747a1adc3f57ea9c | bc5b776028581dbeb5fb222f2129decb8a4e499db2cd5d47e06121f9cfc62a14 |

## Not done / not checked

GAP: the total dependence of the two separated records remains uncontrolled. Neither a bounded finite alphabet, a feasible exact sampler, a physical seed nor a continuum mass gap follows.

## Resume here

Use the small-gradient and actual-law screening tests to study the total cost, allowing the full alphabet and retaining exceptional contributions.

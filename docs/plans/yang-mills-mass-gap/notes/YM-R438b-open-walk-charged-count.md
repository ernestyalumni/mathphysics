# YM-R438b. Open-walk electric counts for charged Wilson traces

## Result

Assume the nonbacktracking electrical-rank comparison of K4a and the charged thermal comparison of YM-R438. There is a free electric bound for two external fundamental charges which removes the ambient volume penalty in YM-R438. It is the product of the closed-walk rank envelope and a sum over nonbacktracking open paths between the sources. At fixed spatial mesh, this gives area suppression whenever the closed-walk envelope stays bounded and the effective electric fugacity tends to zero. Winding sectors are bounded by the same envelope times a sum over marked winding circuits.

## Labels

**Conjectured**, conditional on both inputs and their independent audits. The added argument concerns the exact dimensions of charged Fourier blocks. It has no measurement, and no continuum scaling conclusion.

## Evidence

### 1. Adjoin one labeled bond for the sources

Fix distinct source vertices \(a,b\) on the original loopless graph. Add one dummy bond \(e_*\) between them, even if there is already a physical bond with these endpoints. The added bond has its own identity. A gauge-invariant Fourier block with twice-spin one on \(e_*\) has the same dimension as the external fundamental source block on the original graph. At each endpoint the extra representation factor is \(V_1\) or its dual, which are equivalent for SU(2). All remaining invariant-space factors coincide. This is the dimension of the entire Fourier block, with one invariant-space factor per vertex as in K4a.

Give the dummy bond a formal marker \(y\) and all original bonds a common marker \(z\). Apply K4a to the augmented graph and take coefficient \(y^1\). In its primitive unoriented nonbacktracking orbit product, a term linear in \(y\) chooses exactly one primitive circuit using \(e_*\) exactly once. All other circuits live in the original graph. Fix the orientation of the dummy arc from \(b\) to \(a\) and cyclically root the circuit there. This choice is unique, because the original unoriented circuit has one dummy occurrence. Removing that arc gives a nonbacktracking open path \(a\to b\) in the original graph. Conversely adjoining the dummy arc to such an open path gives a cyclically nonbacktracking circuit; at each join the dummy identity differs from every physical edge. The circuit is primitive since the dummy occurs only once.

Thus, writing \(m_{a,b}(\alpha)\) for the charged block dimension,
\[
 \sum_\alpha m_{a,b}(\alpha)z^{|\alpha|}
 \preceq \mathcal G(z)\,\mathcal P_{a,b}(z),
 \qquad
 \mathcal G(z)=\exp\left(\sum_{j\ge1}\frac{\operatorname{Tr}B^j}{2j}z^j\right),
 \quad
 \mathcal P_{a,b}(z)=\sum_{\gamma:a\to b,\ {\rm nb}} z^{|\gamma|}.
 \tag{1}
\]
Here \(B\) is the original nonbacktracking adjacency operator and \(\gamma\) ranges over open paths including revisits, with immediate reversals excluded. The comparison is formal coefficientwise. Even on a graph with parallel edges the distinct identities ensure the claimed joins. For instance if there are two parallel links between the sources, there are two distinct length-one open paths and two different primitive dummy circuits.

### 2. Wilson periods, paths, and winding

Use the charged Wilson trace comparison of YM-R438 with \(z=e^{-cn\kappa}\), so each free label \(\alpha\) contributes at most \(z^{|\alpha|}\). The Polyakov-line insertion is the charged-to-ordinary trace ratio with the factor \(1/4\) from two normalized fundamental traces. Since \(Z_n\ge\lambda_0^n\), (1) gives
\[
 0\le \mathbb E_{\rm per}[\ell(a)\overline{\ell(b)}]
 \le \tfrac14 \mathcal G(z)\mathcal P_{a,b}(z)
 \le \tfrac14\mathcal G(z)\frac{6(5z)^R}{5(1-5z)},\quad 5z<1 .
 \tag{2}
\]
Here \(R\ge1\) is graph distance and the number of nonbacktracking walks of length \(j\ge1\) from one vertex is at most \(6\cdot5^{j-1}\). The open-walk generating function gives a finer estimate when the geometry is fixed. On the even cubic tori with \(L\ge4\), \(\operatorname{Tr}B^j=0\) for \(j<4\) and \(\operatorname{Tr}B^j\le 6L^3 5^j\). Thus
\[
             \log\mathcal G(z)\le
                \frac{3L^3(5z)^4}{4(1-5z)}.
 \tag{3}
\]
These formulas remove the use of the ambient all-link trace, which charged a term proportional to \(\log L\) at every source separation.

For nonzero winding parity, the K4a circuit image must contain a primitive word with nonzero seam parity. This follows because the parity of a multiset is the sum of the elementary parities, and reducing repeated walks to primitive copies preserves it. Each such marked word has length at least \(L\). Removing one marked occurrence from any such multiset bounds its generating series by \(\mathcal G(z)\sum_{\gamma\ {\rm winding}} z^{|\gamma|}\). Each primitive loop of length \(j\) contributes \(2j\) distinct arc sequences to \(\operatorname{Tr}B^j\). Consequently
\[
             Z_{n,\sigma}/Z_n \le
             \mathcal G(z)\frac{3L^2(5z)^L}{1-5z}
                   \qquad(\sigma\ne0).
 \tag{4}
\]
The first edge-wise version of K4a can instead retain the exact sector parity and sum its positive coefficients. The common bound (4) charges only one marked circuit.

As a fixed-mesh asymptotic control set \(L=2n\) and suppose \(cn\kappa=\frac34\log n+\frac34 b+o(1)\) for fixed \(b\). Then \(\mathcal G(z)\to\exp(24e^{-3b})\). For all sufficiently large \(L\), the length-four unoriented circuits are exactly the \(3L^3\) elementary squares. The contribution of every term with \(j\ge6\) in the logarithm tends to zero by the geometric bound in (3) with the sum begun at six. For fixed sources on this family, if \(n_R\) is their number of shortest paths, then \(\mathcal P_{a,b}(z)=n_Rz^R+O(z^{R+2})\) uniformly for large \(L\), using bipartite parity and the path count. Equations (2)–(4) give a polynomial upper bound on the normalized two-line correlator and a faster-decaying upper bound on winding probability. The assumption on \(cn\kappa\) concerns the actual drift margin. In particular it cannot be deduced solely from \(c\to1\) when \(n\kappa\) is of order \(\log n\).

## Not done / not checked

GAP: The dummy-edge extension, charged trace comparison, and Polyakov identification need independent checks. The effective fugacity and drift margin are controlled only in the stated anisotropic strong-electric regime. There is no result for the weak-coupling spatial continuum or for neutral thermal counting beyond K4b's own scope.

## Resume here

Recompute (1) by a direct external intertwiner count on a graph with parallel edges and a revisited endpoint. Audit the normalization of (2) and the marked-unoriented count in (4). Compare the critical control using the precise low-band drift input, without replacing the assumed effective scaling by a weaker estimate.

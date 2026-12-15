# YM-R455b. Magnetic area selection in the joint twist pressure

## Proposed result

Under the connected-history and local ground-log hypotheses of R455 and K7/K7b, allow any of the eight spatial magnetic center backgrounds on the same even periodic spatial cube. Let \(m\in\mathbb F_2^3\) label the spatial backgrounds in the coordinate planes, and \(z\in\mathbb F_2^3\) the electric insertions. Let \(\mathcal Z_p[z,m]\) be the physical trace including its vacuum factor. Write
\[
 f_{e,b}=2^{-6}\sum_{z,m}(-1)^{e\cdot z+b\cdot m}
                                \log\mathcal Z_p[z,m].
\]
With the same fixed-mesh rotor or Wilson windows as R455 and all sufficiently large \(q=p\kappa\), there are constants \(\omega\in(0,1)\), \(C_0,C_1<\infty\) independent of volume, real couplings and \(t\), such that, for \(\zeta=C_0e^{-(1-\delta)q}\),
\[
 \begin{aligned}
 |f_{e,b}|&\le C_1 L^3\zeta^{Lh(e)}\omega^{L^2 h(b)}
                               &&(e\ne0),\\
 |f_{0,b}|&\le C_1 L^3(1+q)\omega^{L^2 h(b)}
                               &&(b\ne0).
 \end{aligned}                                                     \tag{1}
\]
This is a joint electric perimeter-order and spatial magnetic area-order bound on nonconstant coefficients of the logarithm. The \(q\) term belongs to the magnetic dependence of the vacuum scalar. In particular each of the 64 raw twist ratios to zero background has logarithm bounded in absolute value by a constant times \(L^3\{\zeta^L+(1+q)\omega^{L^2}\}\). On sequences \(q\) of order \(\log L\) that bound tends to zero. Fixed regulated coupling scope is essential.

## Termwise center selection

For every individual spatial link ℓ, the operation \(U_\ell\mapsto -U_\ell\) is a unitary Haar change of variables. A physical Fourier block \(\alpha\) is an eigenblock for this operation, with eigenvalue \((-1)^{i_\ell}\). Every multiplication node in the expansions adds the link parity vectors: each irreducible output of \(V_i\otimes V_j\) has parity \(i+j\) mod two. Electric generators, their jump multipliers, projections to single output labels, the removal of the constant and the time inverse are diagonal in that parity. The individual multilinear Wilson defects are sums of electric multipliers acting on products or on partial products of their inputs. Each of those summands has the same total parity, so keeping an entire defect intact for absolute norm estimates does not alter this selection rule. Singular refinements within a fixed label likewise retain its parity.

A leaf belonging to a fundamental plaquette has link parity exactly its boundary. Every surviving term in a ground-log or drift coefficient with n leaves has the parity sum of those boundaries, plus the parity of the variable being acted on when there is a drift input. This proves the charge selection needed in R455 at the level of every Fourier history term. A closed history returns to the same block, so the mod-two sum \(\Sigma\) of its ancestral plaquettes is a spatial two-cycle. The same is true for a constant-output term of the scalar vacuum restoration. These assertions do not use cancellation between different ancestral lists.

Signing the magnetic background multiplies each occurrence of a plaquette leaf P by \((-1)^{m_P}\). Trivial extension and addition or removal of constant block terms preserve the sign of each surviving term. The absolute convergence estimates on the original full lattice and each subgraph hold with the same majorant, as multiplying each leaf by a unit sign leaves every termwise norm unchanged. The positivity of the elliptic rotor ground state or positive Wilson kernel at real coupling still identifies the scalar with the physical vacuum. The ground logarithm is electric-neutral in every magnetic background.

## Area requirement and thermal part

Let \(b\in\mathbb F_2^3\) denote the homology bits of \(\Sigma\). For a nonzero \(ij\) bit, project \(\Sigma\) to the \(ij\) coordinate torus, sending other two-cell orientations to zero in degree two. This is the cellular chain map on degree-two cycles. A nonzero mod-two top cycle has all \(L^2\) plaquettes. Therefore at least \(L^2\) distinct \(ij\) ancestral faces occur in \(\Sigma\). Counts for different orientations are disjoint. Counting all n leaves with repetitions can only increase their number. Hence
\[
                              n\ge L^2 h(b).                       \tag{2}
\]
The background factor on the term is \((-1)^{b\cdot m}\). An electric insertion gives, independently, \((-1)^{e\cdot z}\) with \(d_\beta\ge Lh(e)\) at every cyclic cut as in R455.

Use the product charge group \(\mathbb F_2^3\times\mathbb F_2^3\), with submultiplicative norm weighted by \(R^{h(e)}S^{h(b)}\). At a cut of degree d and order n, the weights in K7b (6) gain at most \(R^{d/L}S^{n/L^2}\). Write \(X=48C_a e^{3a}e^{-(1-\delta)q}\), \(\nu=e^{12a}w/v<1\), and \(B=e^a\) for the rooted constants of K7b. The charge-weighted local polymer sum for the vacuum-normalized trace is bounded by
\[
                      B\sum_{n\ge0}(\nu S^{1/L^2})^n
                          \sum_{d\ge4}(XR^{1/L})^d .                \tag{3}
\]
Select \(\nu'=(1+\nu)/2<1\), set \(S=(\nu'/\nu)^{L^2}\), and choose fixed \(r>0\) with \(B r^4/[(1-\nu')(1-r)]\le\min(1/8,a/4)\). For sufficiently large q take \(R=(r/X)^L\ge1\). The group-algebra deletion proof of R455 now applies with both weights. The absolute Fourier coefficient of the logarithm of the vacuum-normalized trace is at most \(C L^3 R^{-h(e)}S^{-h(b)}\). This holds for the \(e=0\) coefficients as well.

## Restore the scalar

In the rotor, the ground-transform equation identifies the missing scalar as \(-\int[\Gamma(g,g)/2+uM_m]\,dU\). In Wilson time it is the logarithm of the top multiplier, namely \(c_m(1)=\int_0^1\int\mathcal N(g(\tau))\,dU\,d\tau\) in K3b; the kick has zero Haar mean. In both cases the constant-output multilinear sums are bounded by \(C\kappa N\) at radius v by the same one-edge merge budgets as K7 §1, this time before the free inverse. In detail, the order-a merge at a specified edge has output-sum norm bounded by \(c_a\kappa^{1-a}\) times the product of the a incoming link budgets; each budget is at most \(\kappa r(v)\). Summing over edges and factorials yields \(\kappa N F(r(v))\). Taking the constant coefficient can only reduce that absolute sum. The rotor's linear fundamental term has zero constant and Wilson's scalar multiplication integrates over just one unit phase.

After weighting each coefficient in order n by \(S^{n/L^2}\) and evaluating at \(|\xi|\le w\), the factor relative to radius v is at most \((wS^{1/L^2}/v)^n=(\nu'e^{-12a})^n\le1\). Thus the weighted magnetic Fourier norm of the restored scalar is still at most \(C\kappa N\). Multiplication by period p contributes at most \(CqN S^{-h(b)}\) to magnetic coefficient b, only at electric index zero. Adding this to the thermal estimate gives (1), with \(\omega=\nu/\nu'\).

Status: author derivation conditional on the pinned K7/K7b rooted majorant and the ground-log constructions. This is a fixed-spatial-mesh statement and gives no neutral seed estimate. Independent review should separately check the termwise Wilson merge, parity of the scalar restoration, the magnetic two-cycle projection and the joint-weight deletion.

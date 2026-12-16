# YM-R551. A three-delay certificate for native coarse predictions

## Result

Apply the R105 matrix criterion to the exact ordinary coarse predictions
of R546 and R549. This needs three matched delays per fixed finite
dictionary. The finite comparison can be tested using an additive upper
bound on a Hermitian matrix defect, without inverting an ill-conditioned
Gram matrix or assuming finite-thermal positivity of a single reading.
The resulting target is a sufficient condition. Its nonpositive sign in
ordinary \(4D\) Wilson theory remains open.

## Evidence

Fix physical \(t>0\), \(d\ge0\), and one \(q\in(0,1)\). Choose positive-time native
words with a finite number of separated insertions. Use the same reference
labels, reflected adjoints and physical translations at every reading.
At fixed issued outer period take the cutoff limit first. Apply the
annular replacement to each separated insertion at the ordinary cutoff,
then take the same issued outer return. Use a radius of order
\(\beta+\log(1/a_N)\) with coefficient chosen to bound the replacement
error for that fixed dictionary and delays. The one-step reduction
says that the returned matrices are the native \(C_j=C(d+jt)\) for
\(j=0,1,2\). It does not compare unmatched time placements.

For finite outer period \(p\) and cutoff \(N\), denote the matched
prediction matrices by \(C_{j,N,p}^{c}\). Define
\[
 B_{N,p}=\operatorname{Herm}
       \left[-qC_{0,N,p}^{c}+(1+q)C_{1,N,p}^{c}-C_{2,N,p}^{c}\right].
\]
For each increasing finite prefix of a determining native dictionary
the sufficient sign condition is
\[
            \limsup_{p}\limsup_N \lambda_{\max}(B_{N,p})\le0
                   \quad\text{with the same }q.
\]
The outer limsup is on the issued return. If entry \(ij\) of each
computed \(C_j^c\) has certified absolute error \(\varepsilon_{j,ij}\),
set \(D_{ij}=q\varepsilon_{0,ij}+(1+q)\varepsilon_{1,ij}
+\varepsilon_{2,ij}\). Replace \(D\) by \((D+D^T)/2\) for the
Hermitian comparison. The maximum row sum of this nonnegative symmetric
matrix is an upper bound on the error in \(\lambda_{\max}\). This uses
Schur's bound and the min–max principle. The statistical, tensor and
observable errors used here must be genuine enclosures, or proved to
vanish in the stated order. Fixed positive tolerances are insufficient.

For the returned chamber put \(X=e^{-tH}\) and
\(S=e^{-dH/2}(1-X)^{1/2}\). For a linear combination \(v\) of
native word vectors the returned defect is
\(\langle Sv,(X-q)Sv\rangle\). It follows from the sign on the
determining prefixes and density of the \(S\)-images in the
positive-energy subspace that \(X\le q\) there. Use R105's
chamber rules and R106's continuous, full-support character
comparison to conclude the same positive-energy exclusion in
the actual physical characters. This is a use of R105 and R106,
with the inputs identified by R549, and does not assert priority
for the spectral criterion.

### Two discriminators

1. A certified positive defect \(b\) for a fixed word combination falsifies
   the proposed rate. If \(\sigma_v\) is its original positive-energy
   measure, then
   \[
   \sigma_v((0,-\log(q)/t))\ \ge\ \frac{4b}{(1-q)^2}.
   \]
   The kernel of the defect is \(e^{-dE}(1-x)(x-q)\), \(x=e^{-tE}\).
   It is nonpositive off the open subgap interval. Its positive maximum is
   at most \((1-q)^2/4\). The statement applies to a certified lower
   bound on the *returned* defect, with native return errors paid.
2. Take \(G=I\) and \(K\) with diagonals \(q-\eta\) and off-diagonals
   \(2\eta\), where \(0<q-3\eta<q+\eta<1\). Both diagonal
   tests pass, yet the symmetric combination has positive defect
   \(\eta\). These are positive spectral readings by taking \(X=K\)
   and word vectors \(S^{-1}e_i\) in the finite two-level model.
   A weakly coupled hidden direction is also possible with
   \(G=\operatorname{diag}(1,\epsilon)\),
   \(K=\operatorname{diag}(r,s\epsilon)\), \(r<q<s<1\).
   Any fixed additive experimental tolerance can miss its
   defect \((s-q)\epsilon\).

## Next input

Use the grade-four unselected trace of R545 as a first calibrated
one-word gate, with R550's exact ordinary prediction construction.
Then add mixed readings for a declared finite dictionary and use a
genuine common sign estimate. For the proof conditional on R546 and
R549, the open obligation is the nonpositive limit sign on every
determining prefix. R528b supplies a complementary positive
finite-window test for specified shell readings; matched folding and
quantified raw and native return error remain its own inputs.
No numerical acquisition ran for this note.

# YM-R69b. A matched coefficient test for the actual two-period terminal matrices

## Result

At every active level of a selected November run, the map from bare insertion coefficients to their stored coefficients is a linear equivalence. A finite sum of one-step differences gives the exact change in the relative terminal matrix on any prescribed vector. At the first active level, both periods are tested on the identical finer coefficient, and the smaller period's coarse output is the prescribed vector. For connected two-point functions, subtraction of the native Wilson mean removes the entire unit coordinate exactly at finite cutoff. This gives a test with one nonunit vector and one separated word. Its size on the actual pair of volumes is open.

## Labels

**Kernel-checked** for the intermediate equivalences, the exact vector and projected telescopes, the first-step identity, unit conservation, and pointwise removal of the unit from the centered Wilson cylinder. The theorem `run_core_sum` uses the selected run's stored maps and certificates. **Source-claims** for their identification with the public period companion. **Conjectured** under the program's paper-proof standard for the following application to smeared connected moments. **Inconclusive** for cross-volume convergence.

## Evidence

Source paths refer to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/`. Write \(r=R.t(d)\) and fix \(N\ge r\). The two periods \(p,q\) belong to one `PhysicalNext.Repeat.Legato.Run` \(R\). For \(s\in\{p,q\}\), take \(T_s\) to be the terminal equivalence in `R.stories d N s` and put
\[
 E_{s,m}v=(\mathrm{entries}_{s}(m,v)).x,\qquad X_{s,m}=E_{s,m}T_s^{-1}.
\]
Here \(v\) is a bare coefficient and \(X_{s,m}\) takes a reference coefficient to its level-\(m\) value. The common frame is a finite-dimensional complex vector space. The `Based.linear` field gives linearity. If \(E_{s,m}v=0\), `Based.back` and definiteness of the coefficient \(\ell^1\) norm propagate this zero through level \(N\), where `bare_coord` gives \(v=0\). Finite-dimensionality gives an inverse. The endpoints satisfy \(X_{s,r}=1\), \(X_{s,N}=T_s^{-1}\). At every active level \(X_{s,m}\) maps the reference unit to the same physical unit on both periods. See `Source/Insertion.lean:73–87,89–114`, `Labels/Reference.lean:17–18,123–128`, and `Work/G08.lean:25–26,41–45`. The certificates and matrices used in `run_core_sum` come directly from `FullVolume/Cross.lean:30–53`. The period companion identifies its lattice family with this run's family in `ledger/evidence/YM-O10/ExistencePeriods.lean:30–49`.

**One difference at one matched input.** Define the downward coefficient transport \(B_{s,m}=X_{s,m}X_{s,m+1}^{-1}=E_{s,m}E_{s,m+1}^{-1}\). Given one reference vector \(u\), write \(z_m=X_{q,m}^{-1}X_{p,m}u\). Thus \(z_r=u\), \(z_N=T_q T_p^{-1}u\). The kernel-checked identities `coarse_difference` and `native_sum` give
\[
 \delta_m=z_{m+1}-z_m
 =X_{q,m}^{-1}(B_{q,m}-B_{p,m})X_{p,m+1}u,\qquad
 T_qT_p^{-1}u-u=\sum_{m=r}^{N-1}\delta_m .
\]
Both \(B\)'s act on exactly the same coefficient \(y=X_{p,m+1}u\). Reversing \(p,q\), exchanging either inverse or using a common bare vector changes the formula. For \(N>r\), the first term takes a particularly direct form,
\[
 \mathrm{core}(\delta_r)=\mathrm{core}(B_{q,r}y-u),\qquad
 y=(\mathrm{entries}_p(r+1,T_p^{-1}u)).x .
\]
This is `first_core`. A comparison of the two resulting entries at \(r\) starts with a common coefficient \(y\) at \(r+1\). Their fine bare inputs are \(E_{s,r+1}^{-1}y\). Their regular and forced entries and their background histories can differ. The same selected step, with its full inserted density, is present in `Based.unnormalized`. The stronger retained record `Run.books` gives `Freight`, which identifies the entries with one `Music.draft` and records `Sung` and `Carol` for that period. See `MergeProof/Marco.lean:25–28`, `Extra/SOURCE_HISTORIES/Song.lean:22–31,94–103`, `Replay.lean:26–42,53–55`, and `MergeProof/Largo.lean:12–17`. The scalar reset in `YM-R69b-reset-tail.md` controls a different quantity.

**One connected observable.** Take smooth real tests \(f,g\) with compact supports in disjoint physical slabs, at fixed positive separation, and a common reference label \(u\) whose `core` is nonzero. Let \(C_{N,q}[v,w]\) denote the normalized bilinear covariance on \(q\) of the two corresponding cylinders smeared against \(f,g\), using the native \(\beta_{N,q}\) and the actual \(q\) insertions. Each covariance subtracts the product of its one-point means. For a change of action or box, recompute both means in its Wilson law. The label condition alone makes no assertion about the value of this covariance.

In the frame coordinates the unit is a nonzero multiple of \(e_0\), and `core` sets coordinate zero to zero. The pointwise identities `centered_add_unit` and `centered_core` prove that replacing either label by its core leaves its centered cylinder unchanged. They use `Source/Construction.lean:99–101,113–126` and the probability normalization and continuous integrability in `Wilson/Law.lean:87–103`. Linear smearing preserves these identities. The insertion contribution at fixed \(N,q,\beta_{N,q}\) when replacing the native \(q\) coefficients by \(p\)'s is therefore
\[
 I^c_N=\sum_{m=r}^{N-1}
 \left(C_{N,q}[d_m,\bar z_{m+1}]+C_{N,q}[\bar z_m,d_m]\right),
 \quad \bar z_m=\mathrm{core}(z_m),\quad d_m=\mathrm{core}(\delta_m).
\]
Indeed each summand is \(C_{N,q}[\bar z_{m+1},\bar z_{m+1}]-C_{N,q}[\bar z_m,\bar z_m]\). This identity retains all cancellations across levels or between the two slots. It applies to a connected version of the insertion term in `YM-R69-tuned-volume-rows.md` §3.5. Recovering an uncentered two-point word additionally requires its two one-point functions.

**First test for a two-period estimate.** Fix one dyadic pair with smaller physical period \(P_k\) and larger period \(2P_k\), with both large enough for the tests. At each \(N>r\), extract the two retained coarse outputs for the matched \(y\) above. Test
\[
 \mathrm{core}\left[
  E_{q,r}\, E_{q,r+1}^{-1}y-u
 \right].
\]
A bound on this vector at \(m=r\) measures one step in the actual run. The complete sufficient target for the insertion term is that the limsup as \(N\to\infty\) of the absolute value of the displayed signed covariance sum is at most \(e_k\) with \(\sum_k e_k<\infty\). The cutoff threshold may depend on the pair and the tolerance. This target uses a single observable and preserves possible cancellations. An alternative sufficient estimate is \(\|C_q\|\kappa_k(2\|\mathrm{core}(u)\|+\kappa_k)\), where \(\kappa_k=\limsup_N\|\sum_m d_m\|\) is finite and \(C_q\) is the fixed-volume limit in bilinear norm. This last assertion assumes the fixed-volume one- and two-point limits for these tests. On this finite-dimensional frame they give convergence in bilinear norm by taking a finite basis. Neither estimate follows from the rowwise column bounds.

**Replay.** With the November library mounted read-only at `/nov` inside the isolated container and the standard matching Mathlib build, run from the repository root:

```sh
plan=docs/plans/yang-mills-mass-gap
YM_LEAN_TTY="-i --read-only --cpus=0.7 --memory=4500m --memory-swap=4500m -v ${NOVEMBER_LIB}:/nov:ro" \
  "$plan/bin/ym-lean" offline lake env sh -c \
  'export LEAN_PATH=/nov:$LEAN_PATH; exec nice -n 15 lean -j1 --stdin' \
  < "$plan/ledger/evidence/YM-R69b/NativeTerminalTransport.lean"
```

The axiom reports are in `ledger/evidence/YM-R69b/terminal-audit.txt`. Set `YM_REPOS` and `YM_LEAN_WORK` as for the Part B replay. The definitions depend on classical choice. The test specifies coefficients mathematically and does not supply executable values for the selected run.

## Not done / not checked

GAP: compare the two actual coarse readouts at a matched nonunit coefficient, including their differing regular and forced terms. The retained `Responds.tally` bounds a single chosen history. Its leading linear equivalence is under an existential quantifier in `Bid/Loan.lean:54–61`. The first-step identity isolates what a two-period estimate must pay there. Higher levels, the bare-coupling response, the fixed-tuning change of box and the one-point comparisons remain open. The connected identity for one word does not establish a hierarchy-level uniqueness result or an unconditional mass gap.

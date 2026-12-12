# YM-R142 | A shorter torus controls a one-sided difference

## Result

One second moment on the short torus and two pairs on the long torus suffice for a conditional support exclusion. The proof uses a nonpositive term in the difference, so it has no reflected fourth-moment test. The pairs must have the same pulse. Different windows may use different pulses. A sparse, growing cost is allowed.

## Labels

**kernel-checked** for YMR142.rows_bound, sample_pair, haar_pair, one_box, returning, second_moment_band, budget_factor, normalized_cost and ordinary_band in that namespace. **reproduced** for the common YM-R139 build. **source-claims** for the referee readings. The physical identification is open.

## Evidence

### Finite estimate

Keep spatial side \(2n\) fixed. Use \(K\) for one step, \(A\) for a continuous complex pulse with nominal width \(d\), and \(Z_h=\operatorname{tr}K^h\). The notation denotes the corresponding closed Haar words by the quadrature limit. Put \(q=99/100,\ \theta=q^2,\ t=2jm\). Assume \(t\le n,\ t\le u,\ 2d+u\le 2n,\ 2d\le n\). Define
\[
 C_t=\Re{\operatorname{tr}(A^*K^t A K^{2n-2d-t})\over Z_{2n}},
 \qquad B_0=\Re{\operatorname{tr}(A^*A K^{n-2d})\over Z_n}.
\]
For \(\beta\ge0,\ 512\le m\le n\), require \(50Z(m,2m)^2\le53Z(2m,2m)\) on the **seed** geometry, where \(Z(h,s)\) has time \(h\) and common spatial length \(s\). The earlier rational log comparison and wide transfer give \(\kappa(m)\le99/1699\), the margin \(w_i^m\le q\) off the distinguished index and \(Z_n^2/Z_{2n}\le16/15\). Thus for \(0\le B,\ B_0\le B\),
\[
 C_t-C_u\ \le\ \theta^j B_0 {Z_n^2\over Z_{2n}}
 \ \le\ {16\over15}\theta^j B .
\]

Indeed divide \(K,A\) by the same positive scale raised to powers \(1,d\), respectively. In the common eigenbasis a summand has weight \(w_i^tw_l^{2n-2d-t}|A_{il}|^2\) in the scaled variables. For the leading interior index \(i\), the exterior factor increases with the delay. This row contributes nonpositively. For each remaining row discard the subtracted term, pay \(w_i^t\le\theta^j\), then replace the exterior exponent by the smaller \(n-2d\). This includes zero powers at zero eigenvalues. Multiplying by the normalized trace at time \(n\), which is at least one, allows restoration of the common scale. The extra unmarked \(Z_n\) in the numerator of the unnormalized cost is essential. The samples converge for fixed geometry before any regulator limit.

The sign cannot be reversed in this argument. Take \(K=\operatorname{diag}(1,0), A=E_{12}, n=3,d=m=j=1\). Then \(C_2=0,\ C_4=1,\ B_0=0\). This checks the abstract row inequality at a zero power and refutes its absolute-value version. It is no example of a Wilson regulator.

### Return and quantifiers

Take positive integer \(L\), \(m=LM\to\infty\), eventually \(m\le n\), and the nonnegative-coupling seed frequently on the regulator filter. At a selected \(j\), take \(u=2(j+1)m\). For every \(e>0\) require eventually some \(A,d\) obeying the room conditions, \(B_0\le B\) with one fixed \(B\ge0\), and
\(X_j\le C_t-C_u+e\).
Require this for unboundedly many \(j\). The frequent seed meets the eventual tests. Alternatively, for each \(r>\theta\) allow a constant \(D\) and an unbounded set of \(j\), with nonnegative \(B_j',e_j\) obeying \(\theta^j B_j'+e_j\le Dr^j\). At each such \(j\) require the eventual comparison with that tolerance and the bound \(B_0Z_n^2/Z_{2n}\le B_j'\). These are the separate Ordinary and SparseCost hypotheses.

Let \(\sigma_i\) be supplied finite positive measures on nonnegative energies, and let \(X_j\) average
\[
 D_j(i)=\int e^{-2LjE}(1-e^{-2LE})\,d\sigma_i(E)
\]
under a finite full-support law. Require continuity and integrability in \(i\) at each \(j\). A ratio above \(\theta\) for a nonnegative log-convex sequence forces persistent growth relative to some \(r>\theta\), contradicting its sparse bound. Apply this to the average and use continuity and full support as in YM-R139. Then every \(\sigma_i((0,b])=0\) when \(\theta<e^{-2Lb}\). An atom at \(\log(100/99)/L\) saturates the bound and zero is invisible to the differences.

### Checks

Registrations 1bb143cf and the extension in fd9ac633, source through 571658b3. From ledger/evidence use the October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464, a fresh staging directory and the prescribed offline image for the middle command. Arguments are symbolic.

```sh
python3 -B YM-R134S/stage.py OCTOBER STAGED
sh YM-R142/check.sh EVIDENCE STAGED
python3 -I -B YM-R142/verify.py EVIDENCE STAGED YM-R142/lean-audit.txt YM-R139/lean-audit.txt
```

The clean 65-file check gave 194 reports with SHA-256 6ce468aeffd51b92df62e81fdd780879b1f7180dabd1542a5cbd61c9ba2ed041. All 57 shared digests and 168 reports matched YM-R139. The eight additions passed without warnings. Requested reports use only subsets of propext, Classical.choice and Quot.sound.

Kimi reviewed the design (28ed995de5a5493fe730ab3148b0bda859ced895064bda7d338ae23d455ee8c8). Opus 5.5 reviewed all eight modules (1518f0fe8cbea74f7e4afad24ebd9c53f0483c66719a2c52cc0e4f89ff69d326). Both accepted the conditional calculation subject to its imports and scope. In particular the labels \(d\) and \(M\) alone do not certify a physical width or scale. The clean driver checks for duplicate module names.

## Not done / not checked

GAP: no proof of the frequent seed, no physical matching, no proof that the supplied measures come from a continuum theory or span the physical space. Arbitrarily fitted pulses could satisfy a scalar comparison without representing the proposed observable. The theorem does not require cold coupling or fix a scale-setting trajectory. Those requirements must be supplied for the intended application. No existence, uniqueness or physical mass gap follows here.

## Resume here

Fix a single family of genuine slice observables per word, identify its ordinary second moment and formulate comparison on expanding, cold geometries.

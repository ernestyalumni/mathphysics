# YM-R124r. Review of YM-R124: the quantifiers of a finite-box certificate, the controlling sector sum, and the enclosure of its Haar integrals

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-R124r.md](../tasks/YM-R124r.md). Reviewed: [YM-R124](YM-R124-crossover.md) at `930fee5a` (SHA-256 of the note `cac5886a7b5a03989b02ddfb8d8b6aaba6437d49b488e4fb679edb13c55535c1`), with its controls at `1b3c9dcf`. As assigned, this review covers three questions: what a single-box certificate would imply about the returning family; which excitation-sector sum controls the purity; and how the rational Haar integrals of the certificate would be enclosed. The entropy inequality (2) was reviewed by another session and is not re-derived here.

## Verdict

**Accept the statements on these three questions, with three additions.** The truncation envelope, the moment formula, the rationality of the two integrals and the two-sided comparison are correct. So are the thresholds on the excited-state sum and the free Maxwell control. The registered controls rerun byte for byte. The additions follow.

1. A certificate on one box does more at its own coupling than the note says. By the program's fixed-coupling chain, it would give the full conditional package at that coupling. It does nothing for the returning family.
2. The necessary threshold on $s$ in the note is sharper than the one in YM-R115r.
3. The exact contraction is not merely "prohibitive" at $n=6$; no known method performs it. A rigorous enclosure there would need an analytic truncation bound of the same kind as the missing estimate (1).

## 1. What a single certificate implies

A certificate is an existential statement about one regulator: at one rational $\beta$ and one even $n$, the upper endpoint of an enclosure of $\kappa_\beta(n)=p_1(n,2n,2n,2n)$ lies below the threshold. By the isotropy of the action and the axis symmetry of YM-R57, one box covers every short axis of that regulator, as the note says.

*At the certified coupling the certificate has the right quantifier.* It is exactly the hypothesis "seed at $t=n$" of YM-R112, YM-R118 and YM-R119, because those results hold at a fixed bare coupling. A certified $\kappa_\beta(6)\le\frac1{80}$ at $\beta=\frac{23}{10}$ would therefore give, conditional on those notes and on the repaired YM-R126:

- a unique limit of the periodic states along all rectangular periodic boxes;
- exponential clustering with a rate of at least $\log(1/\theta)/6$ per lattice unit;
- an area law with a coefficient of at least $1/(28\cdot36)$.

All three hold for that one lattice theory. Rigorous statements of this kind are known only at strong coupling (YM-R59, YM-R60 and the classical expansions). At an intermediate coupling such a certificate would be a new lattice result, not a continuum one.

*For the returning family it has the wrong quantifier.* YM-R56 asks for the threshold frequently along the ordered mesh–volume filter, that is, on infinitely many regulators $(\beta_k,n_k)$ with $n_ka(\beta_k)$ returning to the fixed physical length. A finite set of certificates proves finitely many instances and never a "frequently" or "eventually" statement. Nothing transports a certificate along the family. The program's propagation moves only to larger boxes at a fixed coupling, and no monotonicity of $\kappa$ in $\beta$ at fixed physical length is known. Each member of the family would need its own certificate, on a box with $m_k=6n_k(2n_k)^3$ plaquettes. The truncation is not what grows. At $\beta=\frac{23}{10}$ the least degree $k$ with $2m\,\epsilon_k\le10^{-3}$ is $24,26,27,29,30$ for $n=6,12,24,48,96$, and with $2m\,\epsilon_k\le10^{-6}$ it is $28,29,31,32,34$. The cost lies in the contraction (Section 3). The family needs an estimate uniform along it, such as a bound on (1) of the note uniform in $k$. The note's last sentence on certificates says this; the point added here is what the certificate does give at its own coupling.

## 2. Which sum controls the purity

The note is correct. With $s=\sum_{j>0}(\lambda_j/\lambda_0)^n$ over all gauge-invariant states (every flux sector and the excitations without flux, counted with multiplicity) and $q=\sum_{j>0}(\lambda_j/\lambda_0)^{2n}$, one has $\kappa=2\log(1+s)-\log(1+q)$, with $q\le\min(s,s^2)$. Hence:

- $s\le e^{d/2}-1$ is sufficient for $\kappa\le d$;
- $\kappa\le d<\log2$ forces $s<1$ and then $s\le y/(1+\sqrt{1-y^2})$ with $y=e^d-1$.

Recomputed: at $\frac1{80}$ the two bounds are $6.2695720038\times10^{-3}$ and $6.2894745563\times10^{-3}$; at $\frac1{45}$ they are $1.1173068766\times10^{-2}$ and $1.1236906182\times10^{-2}$. The necessary bound uses $q\le s^2$. YM-R115r, Section 2, stated the weaker necessary bound $s\le e^d-1$ ($1.258\times10^{-2}$ at $\frac1{80}$) from $q\le s$. Its statement remains true, and the note's is sharper. The sufficient and necessary bounds differ by $0.3\%$. So near the threshold a certificate or a measurement must resolve $s$, or $\kappa$ directly, to a relative precision of that order to decide.

## 3. Enclosing the rational Haar integrals

**What is correct.** For $z\in[0,x]$, $x=2\beta<k+2$, the geometric majorant gives $1\le e^z/S_k(z)\le1+\epsilon_k$. The pointwise sandwich of the integrands gives $Z_B/C_B\in[1,(1+\epsilon_k)^m]$ and $Z_D/C_D\in[1,(1+\epsilon_k)^{2m}]$, so $|\kappa-\log(C_B^2/C_D)|\le2m\log(1+\epsilon_k)\le2m\,\epsilon_k$. At $n=6$, $\beta=\frac{23}{10}$, $k=24$: $\epsilon_{24}=2.903085\times10^{-9}$ (exact rational, evaluated) and $2m\,\epsilon_{24}=3.611901701\times10^{-4}$, the value of the registered control. The constant shift $z=\beta(1+\frac12\operatorname{Tr}U_p)$ cancels from $\kappa$. The moment formula $E\prod_iq_i^{2r_i}=\prod_i(\frac12)_{r_i}/(2)_{\sum r_i}$ is right. For a single coordinate it gives $\operatorname{Catalan}(r)/4^r$, the semicircle law of half the trace of a Haar $SU(2)$ element (checked for $r\le8$), and for example $E[q_0^2q_1^2]=\frac1{24}$, $E[q_0^2q_1^2q_2^2q_3^2]=\frac1{1920}$. So $C_B,C_D$ are rational. A positive decision needs a rational $r\le e^{d}(1+\epsilon_k)^{-2m}$ with $C_B^2/C_D\le r$. A negative decision needs the reverse with the lower endpoint. Equality may be undecidable, as the note says.

**The size of the contraction.** In the character basis a plaquette factor $S_k(z_p)$ is a combination of characters of spin at most $k/2$, so the truncated one-link kernel has rank $\sum_{j\le k/2}(2j+1)^2=5525$ at $k=24$. A slice of the box $n=6$ has $3\cdot12^3=5184$ links. The spin assignments to the links of one slice alone number $25^{5184}\approx10^{7247}$, and the rank of the truncated slice kernel is about $10^{19400}$ before the gauge projection, which does not change the order of the difficulty. Exact rational evaluation at $n=6$ is therefore not an algorithm that can be run. A rigorous enclosure at the crossover would need a contraction with certified truncation of the character sums, including a bound on everything discarded. That is an analytic estimate of the same kind as the missing estimate (1). On the smallest boxes ($n=1,2$) an interval evaluation at small degree may be possible, but at physical couplings those boxes are far from the crossover; at strong coupling YM-R59 and YM-R60 already certify the seed by other means. So the deterministic alternative does not bypass the open problem; it moves it into a truncation bound.

## 4. The free Maxwell control

Correct. One transverse oscillator with $L\omega=\pi$ has $\kappa=\log[(1+e^{-\pi})/(1-e^{-\pi})]=8.6481696567\times10^{-2}>\frac1{80}$, and independent oscillators add nonnegative costs. This agrees with the abelian filter of YM-R115r, where the free photon field has a cost near $2$ at every $n$.

## Labels

| Statement | Label |
|---|---|
| Sections 2–4: the thresholds, the truncation envelope, the moments, the control | **reproduced**: recomputed exactly or in double precision; the registered controls rerun byte for byte |
| Section 1: the quantifier analysis and what a certificate would give at its coupling | a reading of YM-R56, YM-R112, YM-R118, YM-R119 and YM-R126 (with the repair of YM-R126r) |
| Section 3: the size of the contraction and the reduction of an enclosure to a truncation bound | a reading; the counts are computed |

## Evidence

- Rerun of the registered controls: `rustc -O ledger/evidence/YM-R124/checks.rs` and run; the output is identical to `ledger/evidence/YM-R124/checks.txt`.
- New checks: from `Rust/exact-transfer`, `cargo run --offline --release --example ym_r124r_certificate`; output [ledger/evidence/YM-R124r/certificate.txt](../ledger/evidence/YM-R124r/certificate.txt).

# YM-R283r | Conditional scores at the two ends of a path

## Result

The information comparison and its single-observation consequences survive review, including the growth of the heat time when the contraction approaches one. Both forms require quantitative inputs to become effective on physical sequences.

## Labels

**conjectured**. Paper audit. Two independent readings of YM-R283 at 6571a1a1. Clarifications at 88db8645. The gauge matrices of YM-R273 and their extension to merged ends are checked separately in YM-R273r and YM-R280r. The observation and binary inputs are included in YM-R268r and YM-R273r. No measurement or formal replay.

## Evidence

### 1. Two different conditional derivatives

Under the reference law the Gaussian cancels the only cross term. With a general input law, conditioning its posterior mean on the extra variable and applying Jensen is essential. Only the reference is known to split. Removal of the known shift leaves an increasing log amplitude for the old signal at fixed outer side and a decreasing one for the new signal at fixed inner side. Thus the charge is \(2(a'-b')\). Replacing it by the derivative of the output divergence alone need not work for these tilts.

For the end weight, \(\phi(0)=1/2\) and the two halves of \(|\phi'|\) have mass \(1/2\) each. Its square multiplier is \(16W^2=8\phi\). The integration by parts against \(D_{[i]}-a\) uses the negative half-line in the upper bound and that against \(D_{[i]}-b\) uses the positive one. They therefore give one total deficit after multiplying by 16. There is no extra charge at zero because \(\phi\) is continuous. Conditional divergences are finite and their Gaussian derivatives locally dominated by bounded-signal estimates.

### 2. Weights, optimizer and interior observations

Revealing the central triple before the two tails works for an arbitrary competitor because the reference is Markov and projecting each conditional cost downward uses convexity. At an interior index each one-sided sum is at least \(M_d p_i^2\). The smaller is equal. At an end \(16p_i^2=2p_i/M_d\), including for the singleton. The factor 2 on the total deficit is thus enough for every length. The recurrence for \(S_l\) gives \(S_l\ge l^2/10\) and \(\sqrt{S_l}/l\to1/2\), hence both the stated lower bound and \(M_d/d^2\to1/8\).

At the optimizer the input is the exponential of its fixed output potential divided by the penalty, with prior normalization and a common pointwise denominator. The gradient of the latter subtracts a posterior mean. For square roots the cost is at most \(1/(4q^2)\) times the potential energy. This gives \(t Q_0/(2q^2 M_d)\) times the lost information. The comparison with physical labels uses a Haar average at the merged initial level and otherwise the projected bank factorization. The Haar average preserves the priors and the final joint law and can decrease the initial information. Pins on the two distinct frames at the first and last crossings count endpoints twice and no temporal variable more than once.

Summing over blocks charges the internal shared levels once extra. Projection gives each block divergence at most the whole divergence, so the sum of block deficits is at most \(k(D-\Phi)\). The available coefficient after subtracting the observation cost is \((kq-1)/(k-1)\). The time grows like \(1/(1-q)\) with the additive coefficient \(1-q\) intact. Taking \(q=1\) in this computation would be invalid.

### 3. The finite one-observation test

For even \(m\ge8\), \(l=\lfloor m/4\rfloor\ge m/5\). At \(q=997/1000\), \(q^2(2q-1)>125(1-q)(63/25)\). This suffices for time \(m^2/t\) in (8). YM-R275 (11) uses only its small-pressure and trace assumptions. The larger size requirements elsewhere in that note do not enter this bit construction. Its variance bound gives entropy greater than \(0.61\), and the opposite prediction loss is at most \(h_2(23\cdot10^{-6})<276\cdot10^{-6}\). Division by \(1-q\) costs less than \(0.092\). The contradiction with an upper return of \(1/2\) has slack. In (10) the normalization by \(K_m\) precedes the limit. No continuity of the full label entropy follows from a total variation estimate uniform in the label count.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R283 | Kimi K3.1 Pro | bebf418c25c744669dc3519e3926165d043a41426437535b8f800b4850c2613d | 1eab37979ef42ae082d57dbe20c6a61d8223af3d8be9760c981025514a85e94e |
| R283 | Opus 5.5 | bebf418c25c744669dc3519e3926165d043a41426437535b8f800b4850c2613d | df435bc2cfcc891bf197ca73b433d899193212dc6c6a2ac69fd70eef52d48416 |

## Not done / not checked

GAP: The log-Sobolev coefficient, pressure threshold and heat return remain unestimated at physical sizes. No physical mass gap, continuum construction or uniqueness.

## Resume here

Compare the optimized likelihood argument with a prescribed-source construction. Preserve the distinction between pointwise mixtures and endpoint-only constraints.

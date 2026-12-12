# YM-R135r | Review of ordinary entropy and the rare-cell obstruction

## Result

Two Opus 5.5 sessions reviewed the Codex results. The first accepted the mathematics of R135 and requested measure and Wilson-positivity clarifications. The second accepted R135 as amended and the mathematics of R135b, requesting a precise statement of the scope of the obstruction. The final edits state mesh growth and parity explicitly and distinguish two kinds of linear bound. Accept (1) and (2) of R135 as paper implications. Accept R135b for **increments** under abstract positive matrix powers.

## Labels

Independent paper review, edited and checked by the coordinator. The physical bounds on both boundary quantities remain open.

## Evidence

The first session received the author argument at 0f1080c6 with excerpts of the transfer, compression and growth statements. The follow-up received the two papers at 7174b5c2 with the transfer and growth hypotheses. Their respective response SHA-256 digests were
`24e60780a4c740a5be391d7007f5466e8e318de3f65bd6ea344cc6f3c87eaeec` and `f501c58468d60c862975272dec2948a5c0f1f949d31377032d5d0787fae4bdc8`.

### Positive result

Writing the lift as \(JMK^*\), the two normalizations \(J^*J=I,\ K^*K=I\) give the compressed pairing in R135 (4) even in the presence of nonuniform reconstruction. The referee recovered the matched estimate from the cycle law by Cauchy–Schwarz with the bounded loss \(1-h\). One qualification to the referee's alternative calculation matters. If \(M_{ab}=0\), the entry \((MM^*M)_{ab}\) may be positive. Thus the squared discrepancy divided by the cell probability, summed only on positive cells, is **at most** the squared norm in (3). No equality is needed. Conditional Jensen and the scalar derivative in (6) give the \(1/4\) coefficient. The rational endpoint holds because \(225^2<320\cdot159\) and \(77/7200<31/2880-(31/2880)^2/2\).

One adversarial check used three independent fair bits \(U,V,\eta\). Put \(X=(U,V)\), \(Y=(V,\eta)\) and reveal \(U,V\) respectively on the two sides. Conditional mutual information given both labels is zero. Coarse purity is one, whereas the fine amplitude splits into two equal orthogonal blocks of rank one and has purity \(1/2\). The discarded information is \(\log 2\) because one fine side knows the other coarse label. This rules out a tempting misreading of the second premise.

The amended argument specifies dominated disintegrations of probability measures and the pointwise positive kernel on normalized slice Haar measure. A positive semidefinite matrix alone need not be entrywise positive. The Wilson case uses both properties. R135 also requires even short sides on the good regulators so that its two equal half transfers are defined.

### Obstruction

A Grok 4.7 session independently anticipated the order of the loss. Its proposed fine lift remained an assumption, so that response was not used as a proof. The Opus referee checked the explicit path construction in R135b instead. At \(t=0\) the shortest missing pair has distance \(r+1\), while the power \(3r\) reaches it. The derivative of its block norm is strictly larger than the projection of the derivative because the invisible component survives the \(j=0\) insertion. The two orientations and the fourth-power derivative give the factor eight in (2). Normalization cancels. The lower information estimate uses the actual single-label marginal, while the upper estimate can use a uniform trial. The \(r=1\) specialization also leaves the Schur complement positive since the smaller visible eigenvalue stays above \(1/3\).

The referee emphasized a necessary qualification. For fixed \(r\), the example rules out a uniform coefficient on \(\Delta I\) when the coefficient on the coarse cost is exactly one. It leaves open linear **threshold** bounds with more allowance for the coarse term. For example, a bound on a mixed square root by a weighted arithmetic mean trades the two allowances. It gives no counterexample to a Wilson-specific estimate.

Read the actual claims and supporting definitions from the plan directory with

```sh
sed -n '1,46p;90,138p' notes/YM-R135-unweighted-entropy.md
sed -n '1,85p' notes/YM-R135b-rare-fiber.md
sed -n '11,15p' notes/YM-G02-C23-codex-2026-11-30.md
sed -n '1,13p' notes/YM-R52-sufficient-coarse-endpoints.md
```

## Not done / not checked

No new formal check was performed on these papers. The two inputs of the physical sufficient criterion still concern entire boundary distributions. The result of a finite swap experiment is unable to prove that premise along the returning family.

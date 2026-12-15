# YM-R454. Earlier-period information in a sector-resolved lift

On a fixed transverse slice, let \(A_e(u)=\operatorname{Tr}_{H_e}T^u\) on invariant electric blocks of a positive transfer, and \(A(u)=\sum_e A_e(u)\). For \(0<s<t\), convexity of \(\log A_e(u)\) gives
\[
 \frac{A(2t)}{A(t)^2}\ \ge\ \sum_e
     \frac{A_e(t)^{(2t-s)/(t-s)}}
          {A_e(s)^{t/(t-s)}A(t)^2}.                           \tag{1}
\]
A zero block contributes zero. This is a lower endpoint for the ordinary purity in R449. It uses no direct contraction at period \(2t\), and s can be closer to t than \(t/2\). The older R449 collision lower endpoint still applies with its required two inputs. Taking the maximum over valid certificates preserves the bound. The upper endpoints of R452 from the measured proportions remain available.

For exact data and a fixed grouping the lower endpoint increases with s because the secant slope toward fixed t increases. It also increases under refinement of the blocks: within each group, weight the ratios \(A_e(t)/A_e(s)\) by the normalized \(A_e(s)\) and use convexity of the power \(r=(2t-s)/(t-s)>1\). Equality in (1) holds when every sector's positive spectrum lies at one eigenvalue; multiplicities may vary. A common time normalization \(c^u\) cancels.

In terms of \(p_e(u)=A_e(u)/A(u)\) and \(k=t/(t-s)\), the right side is
\[
 \left(\frac{A(t)^s}{A(s)^t}\right)^{1/(t-s)}
   \sum_e p_e(t)^{k+1}p_e(s)^{-k}.
\]
One electric cut supplies two proportions. In interval arithmetic a zero lower endpoint at t contributes zero. Use upper denominators and lower numerators. For ungrouped log partition intervals the loss in the log bound is bounded by \(\frac{s}{t-s}\epsilon_t+\frac{t}{t-s}\epsilon_s\), where \(\epsilon_t,\epsilon_s\) are the one-sided log errors. Grouped inputs each independently enclosed within factor \(1+\epsilon\) of the truth on either side degrade the exact lower endpoint by at most \((1+\epsilon)^{-(2k+3)}\), including the upper enclosure on \(A(t)^2\). Fitted proportions need a separate error model.

For a directional lift from \(2n\) to \(4n\), take \(t=2n\) and an earlier \(s<2n\) at the same transverse box. This keeps the maximal period among the input tensor networks at \(2n\). Choose s from the accuracy budget; \(s=t-1\) gives the strongest exact secant but amplifies errors with t. Use \(s=n\) and both R449 and R452 as baselines. This is standard log convexity applied to a sector-resolved finite-size transfer calculation. A weak-coupling estimate of the required inputs remains open.

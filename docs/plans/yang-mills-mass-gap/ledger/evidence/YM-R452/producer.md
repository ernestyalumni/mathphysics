# Running the R452 primary reducer

Use the complete independently matched R447 table and its SHA-256 seal. The reader hashes the exact bytes before parsing any partition. Freeze both interval implementations and log the low-priority resource claim before generating results.

```sh
python3 -I -B intervals.py "$R447_ROWS" --sha256 "$R447_SHA256" \
    > "$OUTPUT/r452-primary.rows" 2> "$OUTPUT/r452-primary-audit.txt"
```

The source uses Python 3.10 or later and the standard library. It emits 27 rows in case, policy and variant order. The path field is four axis digits starting at the \(2^4\) cube. Ties in the exact product are settled in lexicographic order before rounding. The leg columns are the directly closed intervals. Statuses and diagnostics use stderr. Zero lower denominators leave the corresponding upper updates at one.

In integer units \(G=10^{40}\), let \(a,b,c,d\) denote the scaled endpoints in one mixed identity \(A B^2=C^2D\). Solving for \(A\) gives endpoints from \(c^2d/b^2\) in these units. Solving for \(B\) gives endpoints from \(\sqrt{c^2d/a}\); the other two solves exchange the roles of the corresponding sides. Products and quotients are formed exactly before rounding the completed endpoint. For the upper square root, the integer floor is increased by one precisely if its square times the denominator is below the numerator. The longitudinal inverse at scaled child upper endpoint \(u'\) uses the lower radical \(\lfloor\sqrt{2G(G-u')}\rfloor\) and rounds the final reciprocal upward.

A sweep forms all candidates from the same previous state. The count includes the terminating unchanged sweep when convergence occurs before the 64-sweep cap. The number of narrowed edges is evaluated relative to each variant's own initialization. The backward comparator omits only the longitudinal upper implication. The charge comparator retains the grouped basic lower endpoints and sets their charge upper endpoints to one. Neither comparator omits mixed equations. Directional threshold decisions use rational brackets and the cube diagnostic reports no upper-endpoint exclusion.

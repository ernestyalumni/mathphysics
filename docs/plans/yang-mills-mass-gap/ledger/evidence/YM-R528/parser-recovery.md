# YM-R528. Exact receipt parser recovery

The original frozen command group produced all four predeclared exact
reader files. Their folded rows compared successfully. The comparator
then stopped before comparing shell rows because a zero raw shell mass
was serialized as a JSON integer, whereas the comparator assumed every
field used a hexadecimal rational pair.

The decoder now reads a JSON integer as an exact rational integer and
still parses the canonical hexadecimal rational tokens. Replay the
comparison on the original unchanged reader files. The shell fixtures,
arithmetic, decisions and predictions stay as in the preregistration.

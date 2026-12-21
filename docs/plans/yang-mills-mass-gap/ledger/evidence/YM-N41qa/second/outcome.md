# Second outcome

**Failed**. Pin `202b30080`, exit 1.

```text
AssertionError: [('check_crt', 'AssertionError((-1, [2], 1))'), ('check_product', "AssertionError(('expected ValueError', 'sparse_product', ([(0, 0, 0, 0)], [], 5)))")]
```

The second function reached the first invalid-denominator case
after all 16 valid ordered product checks. The CRT group stopped
on its first case. Static inspection also disproves correctness
away from ties. For residues (1, 1) modulo (3, 5) the two updates
add 1 and 6, yielding 7 instead of 1. No combined candidate
accepted. Neither broad source is approved for integration.

## Implementation correction before recording any rows

The original producer at 635a6df7 rejected its first barrier.
It multiplied sinh(h_j) by 1/t instead of t after clearing
denominators. Replace 10000/n by n/10000 on that side of
both comparisons. The registered inequalities, independent
reader, predictions and output format are unchanged. The
first producer file was empty and the other reader did not
start. Preserve the failure log before replay.

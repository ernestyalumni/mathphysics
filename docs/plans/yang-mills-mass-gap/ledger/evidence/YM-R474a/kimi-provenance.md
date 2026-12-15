# YM-R474a Kimi mixed-moment reader

Kimi K3.1 supplied an independent standard-library reader for design
`d0bcc785`. The response SHA-256 is
`95f1b45c6899bf0a665eb39cc84932ae60ce429e40582b6ed50ae6fed724cffb`. The frozen Python
SHA-256 is `9a90e1a2272046afcc5b3fca9527443e82a31295a4a30ea4f026a90bb4c51830`.

The extraction removed the Markdown fence. The source audit removed
the literal schema header from the output and moved the unequal-heat
asymmetry check to the combined four-residue rows. The schema requires
a differing row for the fixture. The underlying dyadic transfer,
modular contraction, and scalar checks are unchanged.

The reader constructs `S` and `W` as exact dyadic matrices before
reduction. It forms `B = S**d @ A @ S**g`, then reads
`mu[a][b] = Tr((B* @ W**b) @ (B @ W**a))`. Forward differences in
the two exponent variables multiply the two sides by the registered
powers of `I-W`. The internal `q=1` scalar check sums the three
allowed insertion entries with the initial index on the `i` side and
the final index on the `j` side. The reader checks the full binomial
sum independently of this scalar check.

After both sides are frozen, run `python3 -B marked_binomial_kimi.py`
from this evidence directory with no arguments or input. It emits
9,576 numeric `MARK` rows with no header. The source parses under
Python 3.9 grammar and needs only Python 3.9 standard-library features.
The cached power chains need fewer than 24 million modular matrix
multiply-adds before zero skipping, plus moment traces and finite
differences. No timings or numerical outputs were collected in the
source audit.

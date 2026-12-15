# YM-R477a Kimi shell and pair reader

Kimi K3.1 supplied this independent C++ reader for design `39cf5ef0`.
The response SHA-256 is `f21d8eb78abb0323588b47aa4b6b2c697a289f9b282388ac51bd8bb993c68034`. The
extracted source SHA-256 is `ee14b76a5ecfdb6ef7f7cc003438e0220cd9b1d8d05b80c5a9512195edc92b18`.
Only the Markdown fence and its line breaks were removed.

The Jacobi sieve adds four times the odd-divisor character modulo four
and separately assigns one representation to zero. The signed third
coordinate has multiplicity one at zero and two for each positive
magnitude. The pair prefix starts at the first positive shell.
For a cut at integer $T$, exact squaring first checks $n<T^2$ and
$a=T^2+n-m>0$, then compares $4T^2n<a^2$. The eligible positive
range starts at one and ends below $(T-1)^2$, so it always permits
partner $m=1$. The largest allowed partner decreases as $n$
increases. Subtracting the two strict cumulative counts includes
equality with the lower bin edge.

The reader emits 262,145 `SHELL` rows followed by 480 `PAIR` rows
with no input or options. Build with a C++17 compiler after the source
freeze and record the deployed binary digest before execution.
The audit used a syntax-only compile. No numerical output was opened
or produced during the audit.

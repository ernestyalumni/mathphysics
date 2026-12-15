# Local independent model and implementation provenance

The independent CPU summation was generated locally on
the Mac by the Qwen3.8 9B Q4_K_M model. The initial local
Qwen3.5 attempt accumulated a two-dimensional rather
than a four-dimensional denominator and was discarded
before anything was run. The second completion supplied
the direct four-dimensional loops, pointwise denominator
and long-double 1D tables kept in maxwell_qwen.cpp.
Codex added the missing vector include, removed an unused
local scalar, and added the command-line driver, output
format and registered bound checks. The independent
source and the CUDA source use different aggregation and
window calculations. No numerical result was opened
before the independent source was frozen.

Raw selected completion SHA-256 `091a1dc700add8aca6716776b8276303c7bed620265e32c25faacdfb71644b61`.

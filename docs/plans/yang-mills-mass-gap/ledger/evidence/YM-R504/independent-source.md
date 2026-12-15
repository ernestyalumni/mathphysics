# Independent cyclic mark arithmetic

An installed local Qwen-family model generated the scalar
cyclic moment routine from a generic four-plane array
definition. The output was extracted without changing the
arithmetic. Its return type annotation was corrected from
four to five entries, and trailing source whitespace was
removed before the freeze. The model saw no raw data or
primary implementation. The binary reader and joint
comparison were supplied separately. The reader uses
Python binary structs, a Cartesian parity reconstruction,
and independently decodes every audited marked link.
The primary uses long-double C++ arithmetic. The two
outputs retain both original and reconstructed audit
values before the comparator calculates any pooled
statistics.

Run the independent reader with `python3 -B independent_reader.py RAW`.
Run the comparator with `python3 -I -B compare.py PRIMARY INDEPENDENT`
after both complete reader streams have been sealed. It
checks complete tagged record sets, paired per-frame
arithmetic and the cyclic identity before producing the
registered block and half diagnostics.

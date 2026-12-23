# GLUE6q independent directed binary64 review registration

The registration-only exact rational/represented binary64 parser and arithmetic oracle froze at 3c4f92734 before opening the generator/harness. The accompanying independent_gpu_reader.py reconstructs the normal and special fixture tables, their directed normalization endpoints and every dyadic query using only the frozen fixture definitions and ABI. It independently checks the producer's input and oracle JSON, including the exact table/query counts and prescribed flags, before any GPU launch can be accepted. It does not import the producer generator, verifier or CUDA code. The host source reading was to define exact ABI field names and registered query sequence.

Decision: require 17 datasets, 198 exact queries, 594 expected unique outputs across widths 64/128/256, exact outward-normalized host data, exact mathematical rational oracle endpoints, target underflow flags from independent binary64 rounding-grid calculation, and complete metadata/precision/positive-lower predictions. If actual GPU TSV later supplied, compare every GPU hex endpoint to the independently recomputed exact enclosures, exact expected status flags and all normal precision/fail-closed/positive-lower checks. No weaker result interpreted as a pass. No post-result changes without distinct registration.

Run on one nice-19 CPU, max 60 s / 128 MiB, fresh ym-mon sample and claim/release. First input-only gate:

    python3 -B independent_gpu_reader.py harmonic_overlap_fixtures.json SEALED_INPUT SEALED_ORACLE

Later separately replay same command adding --results SEALED_TSV, if the primary runs the preregistered synthetic GPU diagnostic. Preserve receipts and SHA hashes; no GPU launch by this reviewer. No Wilson data, physical q, actual approximation envelope or throughput conclusion.


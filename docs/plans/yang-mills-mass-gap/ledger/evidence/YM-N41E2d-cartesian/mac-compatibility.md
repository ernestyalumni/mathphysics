# Full Cartesian oracle interpreter compatibility

The sampled authorized Mac's available system interpreter is Python 3.9.
Its standard library supports all required exact arithmetic functions,
but zip(strict=True) was introduced in Python 3.10. Before any independent
reference execution, replace the two strict zip usages with explicit
equal-length assertions and ordinary zip. The same mismatch checks are
retained. No contraction or coefficient formulas, key schema, fixtures,
limits, controls or output decisions change. The original source freeze
1376d0c73 is retained. Use this compatibility-only amended pin for
both Mac stages.

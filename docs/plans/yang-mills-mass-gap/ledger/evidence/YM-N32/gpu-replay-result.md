# N32 dual RTX exact integer histogram replay

December 19, 2026. The same frozen CUDA source (9d219a932, sm86 static binary SHA-256 cfdb6e12ac4a78d2bb3e08471e8c26ea3bbbc107cf7f83ad96b4d17fe5d5c494) was run on the RTX 3070 laptop and RTX 3060 desktop after actual release and fresh resource checks. The primary CPU and desktop raw byte streams matched via cmp for dimensions 2,3,4. The laptop streamed its histogram to SHA-256 without a disk data write and matched all three digests. Four-dimensional byte count 280166400.

| Dimension | SHA-256, all readers |
| --- | --- |
| 2 | adb0187ee8478d2587e0ba07bc1ca4b5e83c9b73fc07fecd6b06749c901fb1d3 |
| 3 | feecb5ce1aea6681ac1c9ad23e0c1bcd4a1e3c11a5fe886bc56cc652109798ae |
| 4 | 0c48f0d280f8fe722fbaa21d4c3eea59e681f81680a50c94b0097dc08247e678 |

The laptop GPU was released after its short replay, and the desktop after the subsequent exact byte comparison. This validates the integer conditional projection contraction against the independently reduced CPU results. The Z2 finite geometry and auxiliary block-generator claim boundary are unchanged.

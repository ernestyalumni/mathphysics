# N29A host-only synthetic checks

Source frozen at efe3f541d and synthetic registration b081c9f11.
The small standalone C++17 direct reader was built with O3 and Wall,
Wextra and Wpedantic enabled on one low-priority CPU. Build time was
1.91 seconds and peak resident memory 120,572 KiB. The complete
synthetic control run took 0.16 seconds, peak resident memory
14,412 KiB, after a fresh hardware claim. The CPU was released.

All twelve registered combinations (four fixtures, two modular
channels and FP64) agree with the independently constructed exact
rational expectations. The three real nonzero values are 8467200,
2.859246614937679e27 and 1626242.4313659668. The zero fixture is
exactly zero. All seven malformed parser fixtures are rejected.
The signed modular fixture is rejected as invalid unsigned input.
The raw synthetic scalar receipt is supplied as the JSON evidence.
No gauge table, physical tensor values or other archived
measurements entered these controls.

The case generator may include the normalized marked-trace factor
1/4 by premultiplying one vertex tensor. The scalar reader always
returns the product encoded by its input, with no additional
normalization. For such gauge fixtures its value is consequently
already normalized. The CUDA source is frozen but has not been
compiled or executed yet. Separate independent-family review and
physical-case reductions remain pending.

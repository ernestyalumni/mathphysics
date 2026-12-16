# R522 executable seal

Design `9ceb67d2` and exact center-flip supplement `bd4655ca`.
Primary solver, independent reader and comparator `d28a0b92`.
All five input checksums in `sources.sha256` passed before the
desktop build. The build was successful with C++17 and warnings
as errors. The standalone solver SHA-256 is
`1b997f178cab75076c507fae64f29396d2bb5c8ceea0a76308a078ad9713dc22`.
The CPU run uses this exact binary and the sealed Python sources.
No case was executed before this seal.

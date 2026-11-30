# Image for YM-A02: Comparator with real Landrun isolation and a second kernel.
# Adds to the audit image (Lean 4.32.0, the submission's toolchain):
#   - landrun, built from source (Go, static)
#   - nanoda_bin, built from source (Rust)
#   - GNU time, to record peak memory
#   - the Lean toolchains of the two judges (Comparator at its 4.34.0 and 4.35.0 tags)
# Build context: a directory that holds checkouts `landrun/` and `nanoda_lib/` at the revisions
# recorded in the evidence directory. Build:
#   docker build -t ym-a02:1 -f PLAN/docker/a02/Dockerfile <tools directory>
FROM golang:1.26-bookworm AS landrun
COPY landrun /src
WORKDIR /src
RUN CGO_ENABLED=0 go build -trimpath -o /out/landrun ./cmd/landrun

FROM rust:1-bookworm AS nanoda
COPY nanoda_lib /src
WORKDIR /src
RUN cargo build --release --locked && mkdir /out && cp target/release/nanoda_bin /out/nanoda_bin

FROM ym-lean:4.32.0
USER root
COPY --from=landrun /out/landrun /usr/local/bin/landrun
COPY --from=nanoda /out/nanoda_bin /usr/local/bin/nanoda_bin
RUN apt-get update && apt-get install -y --no-install-recommends time && rm -rf /var/lib/apt/lists/*
USER lean
RUN elan toolchain install leanprover/lean4:v4.34.0 leanprover/lean4:v4.35.0
WORKDIR /work

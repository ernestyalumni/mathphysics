#!/bin/sh
# Isolated check of the YM-A07r adversarial controls inside the Lean 4.35.0 image (no network,
# read-only root, source mounted read-only at /src, this folder at /check).
set -eu
lean --version
mkdir -p /tmp/out
cp /src/AdversarialA07r.lean /tmp/out/AdversarialA07r.lean
sha256sum /tmp/out/AdversarialA07r.lean
cd /tmp/out
lean -j1 -o /tmp/out/AdversarialA07r.olean /tmp/out/AdversarialA07r.lean
echo "COMPILED AdversarialA07r.lean"

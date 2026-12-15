#!/bin/sh
set -eu
lean --version
mkdir -p /tmp/sector-certificates
cp /src/SectorCertificates.lean /tmp/sector-certificates/
cd /tmp/sector-certificates
sha256sum SectorCertificates.lean
lean -j1 -o SectorCertificates.olean SectorCertificates.lean

#!/bin/sh
# Run inside the offline Lean container with the mounts given in the research note.
set -eu

cd /pin
sha256sum -c <<'UPSTREAM'
811fc9a910925d1258bf9741a832f29730bc4f601b2ea45b9570ae3cf26286e6  YM/Integration/WilsonMeasuredPublicEntranceActionInvariant.lean
84deb6bb0d0051ae0eea38539ec9e6f24e10974eefbbc7ad8b6720e71f2ed52f  YM/Integration/WilsonMeasuredPublicEntranceActionPremium.lean
UPSTREAM

# Lean resolves a package from its first search root. Expose the existing
# November objects there, keeping both the source and the replay read-only.
mkdir -p /r69cache/YM/Integration
for item in /nov/YM/*; do
  name=${item##*/}
  if [ "$name" != Integration ]; then
    ln -s "$item" "/r69cache/YM/$name"
  fi
done
for item in /nov/YM/Integration/*; do
  name=${item##*/}
  case "$name" in
    WilsonMeasuredPublicEntranceActionInvariant.*|WilsonMeasuredPublicEntranceActionPremium.*) continue ;;
  esac
  ln -s "$item" "/r69cache/YM/Integration/$name"
done

export LEAN_PATH="/r69cache:/nov:$LEAN_PATH"
for name in WilsonMeasuredPublicEntranceActionInvariant WilsonMeasuredPublicEntranceActionPremium; do
  nice -n 15 lean -j1 --root=/pin -o "/r69cache/YM/Integration/$name.olean" "/pin/YM/Integration/$name.lean"
done
nice -n 15 lean -j1 --root=/evidence -o /r69cache/NativeTerminalTransport.olean /evidence/NativeTerminalTransport.lean
nice -n 15 lean -j1 --root=/evidence /evidence/NativeActionScalar.lean

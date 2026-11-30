#!/usr/bin/env bash
# Is the isolation real? Runs INSIDE the container ym-a02:1, started by run_a02_docker.sh with
# YM_A02_SCRIPT=isolation_check.sh, so the Docker flags are those of the Comparator runs.
#   isolation_check.sh RUN_ID
# Every probe runs twice: plainly, and under landrun with the flags Comparator passes to it
# (buildLandrunArgs in Comparator's Main.lean) plus one writable directory, as in safeLakeBuild.
# A line ends in OK when the outcome is the expected one.
set -uo pipefail
out=/runs/$1; mkdir -p "$out/allowed" "$out/forbidden"
landrun=/usr/local/bin/landrun
sandbox=("$landrun" --best-effort --ro / --rw /dev -ldd -add-exec --rwx "$out/allowed" --)
# the probe: write PATH | tcp | unix PATH  -> prints "allowed" or "denied (<errno name>)"
cat > "$out/probe.py" <<'PY'
import errno, socket, sys
try:
    if sys.argv[1] == "write":
        open(sys.argv[2], "w").write("x")
    elif sys.argv[1] == "tcp":
        try:
            socket.create_connection(("127.0.0.1", 9), timeout=3)
        except ConnectionRefusedError:
            pass
    elif sys.argv[1] == "unix":
        s = socket.socket(socket.AF_UNIX); s.connect(sys.argv[2])
    print("allowed")
except OSError as e:
    print(f"denied ({errno.errorcode.get(e.errno, e.errno)})")
PY
status=0
row() {  # row LABEL EXPECT_PLAIN EXPECT_SANDBOX probe-args...
  local label=$1 want_plain=$2 want_box=$3; shift 3
  local plain box verdict=OK
  plain=$(python3 -I "$out/probe.py" "$@" 2>&1 | tail -1)
  box=$("${sandbox[@]}" /usr/bin/python3 -I "$out/probe.py" "$@" 2>/dev/null | tail -1)
  case $plain in $want_plain*) ;; *) verdict=UNEXPECTED; status=1 ;; esac
  case $box in $want_box*) ;; *) verdict=UNEXPECTED; status=1 ;; esac
  printf '%-52s plain: %-22s landrun: %-22s %s\n' "$label" "$plain" "$box" "$verdict"
}
{
echo "date        $(date -u +%FT%TZ)"
echo "kernel      $(uname -r)"
echo "landrun     $("$landrun" --version 2>&1 | head -1)   sha256 $(sha256sum "$landrun" | cut -c1-64)"
echo "uid         $(id -u)"
echo "CapEff      $(awk '/CapEff/{print $2}' /proc/self/status)   (0 = no capabilities)"
echo "NoNewPrivs  $(awk '/NoNewPrivs/{print $2}' /proc/self/status)"
echo "interfaces  $(ls /sys/class/net | tr '\n' ' ')  (network none: loopback only)"
echo
row "write into the directory given as writable"   allowed allowed write "$out/allowed/a"
row "write into a sibling directory"               allowed denied  write "$out/forbidden/b"
row "write into the project's .lake (Docker: rw)"  allowed denied  write /work/.lake/landrun-probe
rm -f /work/.lake/landrun-probe
row "write into /tmp"                              allowed denied  write /tmp/landrun-probe
rm -f /tmp/landrun-probe
row "TCP connect to 127.0.0.1"                     allowed denied  tcp
# Landlock ABI v4 does not restrict UNIX sockets. Show the gap instead of hiding it.
python3 -I -c 'import socket,sys,time; s=socket.socket(socket.AF_UNIX); s.bind(sys.argv[1]); s.listen(1); time.sleep(20)' "$out/allowed/probe.sock" &
listener=$!; sleep 1
row "connect to a UNIX socket (not covered, ABI v4)" allowed allowed unix "$out/allowed/probe.sock"
kill $listener 2>/dev/null; rm -f "$out/allowed/probe.sock"
echo
echo "UNIX sockets visible in the container, outside the run directory:"
find / -xdev -type s -not -path "$out/*" 2>/dev/null | sed 's/^/  /' | head -20
echo "  (end of list)"
echo "status $status"
} 2>&1 | tee "$out/isolation.txt"
exit $status

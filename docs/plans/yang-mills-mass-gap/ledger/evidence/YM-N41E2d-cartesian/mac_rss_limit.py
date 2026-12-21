#!/usr/bin/env python3
"""Mac-only 600-second, monitored 2 GiB RSS bound for one child process."""
import os
import resource
import signal
import subprocess
import sys
import time

LIMIT_BYTES = 2*1024**3
LIMIT_SECONDS = 600
SAMPLE_SECONDS = 0.2


def main():
    if sys.platform != "darwin":
        sys.exit("This RSS receipt and unit conversion are for Darwin only.")
    command = [sys.executable, "-B", *sys.argv[1:]]
    began = time.monotonic()
    job = subprocess.Popen(command, start_new_session=True,
                           preexec_fn=lambda: os.nice(19))
    sampled_peak = 0
    stop = None
    while job.poll() is None:
        if time.monotonic() - began >= LIMIT_SECONDS:
            stop = "wall-time"
            break
        try:
            text = subprocess.check_output(
                ["/bin/ps", "-o", "rss=", "-p", str(job.pid)], text=True)
            rss = int(text.strip())*1024
        except (subprocess.CalledProcessError, ValueError):
            if job.poll() is not None:
                break
            stop = "monitor-unavailable"
            break
        sampled_peak = max(sampled_peak, rss)
        if rss > LIMIT_BYTES:
            stop = "RSS"
            break
        time.sleep(SAMPLE_SECONDS)
    if stop and job.poll() is None:
        os.killpg(job.pid, signal.SIGKILL)
    rc = job.wait()
    # Darwin ru_maxrss uses bytes. This also catches a peak between samples.
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    elapsed = time.monotonic()-began
    print(f"Darwin resource receipt: elapsed={elapsed:.3f}s "
          f"sampled_peak={sampled_peak} bytes ru_maxrss={peak} bytes "
          f"child_status={rc} stop={stop}", flush=True)
    if stop == "wall-time":
        return 124
    if stop or peak > LIMIT_BYTES or elapsed > LIMIT_SECONDS + SAMPLE_SECONDS:
        return 125
    return rc


if __name__ == "__main__":
    sys.exit(main())

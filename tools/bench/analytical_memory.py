"""Measure an installed wheel in isolated processes, without loading NumPy.

The parent measures the worker so the monitoring library and its dependencies
are not charged to the wheel. Run with the same interpreter/host for both
wheels. RSS includes clean pages; USS counts private pages, not heap alone.
"""

import argparse
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

from common import environment


def worker(mode, start, charts, threads):
    """Keep threads alive at the final checkpoint to account for native TLS."""
    from concurrent.futures import ThreadPoolExecutor
    import gc
    import resource
    from threading import Barrier

    def checkpoint(stage, **fields):
        gc.collect()
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(json.dumps(dict(stage=stage, peak_bytes=peak if sys.platform == 'darwin'
                              else peak * 1024, **fields)), flush=True)
        input()  # The parent samples RSS and private pages before releasing us.

    checkpoint('interpreter')
    import libephemeris as eph
    checkpoint('import', version=eph.__version__)
    eph.set_network_policy('sealed')
    eph.set_auto_spk_download(False)
    eph.set_iers_delta_t_enabled(False)
    eph.set_calc_mode(mode)
    eph.set_precision_tier('extended')
    token = eph.start_tracing()
    try:
        eph.calc(start, eph.MARS, eph.FLG_SPEED)
        source = eph.get_trace_results()[eph.MARS]
    finally:
        token.reset()
    checkpoint('first', source=source)
    gate = Barrier(threads)

    def batch(index):
        gate.wait()
        samples = []
        for n in range(charts):
            # Never time a loop over one cached epoch. Sweep the original
            # central window and its neighbors without retaining any charts.
            tt = start + (n * threads + index) * 0.1234567
            before = time.perf_counter_ns()
            for body in range(eph.SUN, eph.PLUTO + 1):
                eph.calc(tt, body, eph.FLG_SPEED)
            samples.append((time.perf_counter_ns() - before) / 1e6)
        return statistics.median(samples)

    with ThreadPoolExecutor(max_workers=threads) as pool:
        for stage in ('warm', 'repeated'):
            timings = list(pool.map(batch, range(threads)))
            checkpoint(stage, median_chart_ms=statistics.median(timings))


def measure(args, root):
    """Collect absolute and post-import deltas, preserving each cold run."""
    import psutil
    command = [sys.executable, str(Path(__file__).resolve()), '--worker', *sys.argv[1:]]
    with subprocess.Popen(command, cwd=root, env=environment(root), text=True,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as child:
        process = psutil.Process(child.pid)
        rows = []
        for line in child.stdout:
            row = json.loads(line)
            row['rss_bytes'] = process.memory_info().rss
            try:
                row['uss_bytes'] = process.memory_full_info().uss
            except (psutil.AccessDenied, AttributeError, NotImplementedError):
                row['uss_bytes'] = None
            rows.append(row)
            print('continue', file=child.stdin, flush=True)
        if child.wait() or len(rows) != 5:
            raise RuntimeError('incomplete memory measurement')
    return dict(mode=args.mode, jd_tt=args.start, charts_per_batch=args.charts,
                threads=args.threads, measurements=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=['auto', 'analytical', 'leb'], default='analytical')
    parser.add_argument('--start', type=float, default=2341972.5)
    parser.add_argument('--charts', type=int, default=128)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.charts < 1 or args.threads < 1:
        parser.error('charts and threads must be positive')
    if args.worker:
        return worker(args.mode, args.start, args.charts, args.threads)
    with tempfile.TemporaryDirectory() as root:
        print(json.dumps(measure(args, Path(root)), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()

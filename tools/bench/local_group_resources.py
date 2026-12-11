"""Measure explicit local LEB admission and warmed serving in a fresh process.

Run one process per reader/group; these are local observations, not platform
performance gates. The operating-system page cache is not flushed.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import resource
import sys
import time

from common import clear_engine_environment


def snapshot() -> dict[str, int]:
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return {
        "max_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
        "input_blocks": usage.ru_inblock,
        "major_faults": usage.ru_majflt,
        "minor_faults": usage.ru_minflt,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("--reader", choices=("owned", "indexed"), required=True)
    parser.add_argument("--tier", choices=("base", "medium", "extended"), required=True)
    parser.add_argument("--samples", type=int, default=1000)
    args = parser.parse_args()
    if args.samples < 1:
        parser.error("samples must be positive")
    primary = args.primary.resolve(strict=True)
    clear_engine_environment()
    os.environ.update(
        LIBEPHEMERIS_DATA_DIR=str(primary.parent),
        LIBEPHEMERIS_CONFIG=str(primary.parent / "absent.toml"),
        LIBEPHEMERIS_ENV_FILE=str(primary.parent / "absent.env"),
        LIBEPHEMERIS_LEB_READER=args.reader,
    )
    import libephemeris as eph

    eph.set_network_policy("sealed")
    eph.set_auto_spk_download(False)
    eph.set_calc_mode("leb")
    eph.set_precision_tier(args.tier)
    eph.set_iers_delta_t_enabled(False)
    flags = eph.FLG_SPEED | eph.FLG_TRUEPOS | eph.FLG_NONUT
    start = snapshot()
    t0 = time.perf_counter()
    eph.set_leb_file(str(primary))
    token = eph.start_tracing()
    try:
        eph.calc(2451545.0, eph.TRUE_NODE, flags)
        assert eph.get_trace_results().get(eph.TRUE_NODE) == "LEB"
    finally:
        token.reset()
    admission = time.perf_counter() - t0
    selected = snapshot()
    inventory = eph.get_leb_inventory()
    assert inventory["files"] and all(item["reviewed"] for item in inventory["files"])
    bodies = (eph.TRUE_NODE, eph.CERES, eph.PALLAS, eph.JUNO, eph.VESTA)
    timings = []
    for body in bodies:
        token = eph.start_tracing()
        try:
            t0 = time.perf_counter()
            for i in range(args.samples):
                eph.calc(2451545.0 + i / 8, body, flags)
            elapsed = time.perf_counter() - t0
            assert eph.get_trace_results().get(body) == "LEB"
        finally:
            token.reset()
        timings.append({"body": body, "elapsed_seconds": elapsed, "microseconds_per_call": elapsed * 1e6 / args.samples})
    report = {
        "primary": primary.name,
        "reader": args.reader,
        "tier": args.tier,
        "platform": sys.platform,
        "data_bytes": sum(p.stat().st_size for p in primary.parent.glob("*.leb2")),
        "admission_seconds": admission,
        "before": start,
        "after_admission": selected,
        "after_serving": snapshot(),
        "samples_per_body": args.samples,
        "timings": timings,
    }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

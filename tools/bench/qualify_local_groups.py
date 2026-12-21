# SPDX-License-Identifier: AGPL-3.0
"""Compare a local C1 or belt group with data-v4 and prove cold rollback.

Each leg uses a new interpreter. The original, candidate and restored paths
must never share an open image. The C1 oracle differentiates the independently
constructed geometric node; it does not differentiate the candidate positions.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from jplephem.spk import SPK

from common import MANIFEST, ROOT, command, configure, digest, identity, select_data
from node_tier_reference_trial import PINS, reference
from scientific_check import summary

GROUPS = json.loads((ROOT / 'core/data/leb2/local-groups-v1.json').read_text())


def observed(eph, body, tt, flags):
    """Record the actual successful leg, not just the requested mode."""
    token = eph.start_tracing()
    try:
        state, returned = eph.calc(tt, body, flags)
        origin = eph.get_trace_results().get(body)
        if origin != 'LEB' or not all(map(math.isfinite, state)) or returned & flags != flags:
            raise ValueError((body, tt, state, origin, returned))
        return state, returned, origin
    finally:
        token.reset()


def node_metrics(eph, kernel, tier, overlay, check_frames):
    """Pair the same holdout and two previously difficult epochs across readers."""
    _, pin, (start, end) = PINS[tier]
    if digest(kernel) != pin:
        raise ValueError('unrecognized source kernel')
    tt = np.r_[np.random.default_rng(101104).uniform(start + 8, end - 8, 10000),
               2467981.507718939, 2462224.2879203795]
    with SPK.open(kernel) as spk:
        longitude, rate = reference(spk, tt)
    flags = eph.FLG_SPEED | eph.FLG_NONUT
    samples = []
    elapsed = 0
    for t in tt:
        owner = eph.get_body_coverage(eph.TRUE_NODE, float(t))
        if not (owner.reviewed and owner.contains(t) and owner.group == ('node' if overlay else 'core')):
            raise ValueError(f'wrong node owner at {t}: {owner}')
        before = time.perf_counter_ns()
        samples.append(observed(eph, eph.TRUE_NODE, float(t), flags)[0])
        elapsed += time.perf_counter_ns() - before
    values = np.asarray(samples)
    error = (values[:, 0] - longitude + 180) % 360 - 180
    rates = summary((values[:, 3] - rate) * 3600, tt)
    if overlay and (rates['p95'] > 2e-5 or rates['max'] > 6e-5):
        raise ValueError(f'C1 derivative outside the original budget: {rates}')
    result = dict(kernel=pin, count=len(tt), longitude_arcsec=summary(error * 3600, tt),
                  rate_arcsec_day=rates, states=hashlib.sha256(values.tobytes()).hexdigest(),
                  traced_ns_per_call=elapsed / len(tt))
    if overlay and check_frames:
        from check_local_node_changed_epochs import frame_metrics
        from node_curve_generate import check_curve

        frames = frame_metrics(eph, kernel, tt)
        # Preserve both distributions on a failed gate, not just the first breach.
        print(json.dumps(frames, allow_nan=False), file=sys.stderr, flush=True)
        for metrics in frames.values():
            check_curve(metrics)
        result['frames'] = frames
    return result


def belt_metrics(eph):
    """Prove ownership, per-channel edge classification and unchanged Chiron."""
    results = {}
    for body in (eph.CHIRON, eph.CERES, eph.PALLAS, eph.JUNO, eph.VESTA):
        info = eph.get_body_coverage(body, 2451545.)
        lo, hi = info.jd_start, info.jd_end
        if not info.reviewed or info.group != 'asteroids':
            raise ValueError(f'unreviewed asteroid channel: {info}')
        for endpoint, direction in ((lo, -math.inf), (hi, math.inf)):
            outside = math.nextafter(endpoint, direction)
            if not info.contains(endpoint) or info.contains(outside):
                raise ValueError('incorrect per-channel interval')
        flags = eph.FLG_SPEED | eph.FLG_HELCTR
        results[body] = dict(domain=[lo, hi], interior=observed(eph, body, 2451545., flags))
    return results


def capture(args, tier, spec):
    """Use a clean native runtime and an explicitly selected inventory."""
    select_data(args.data, args.reader)
    import libephemeris as eph

    build = identity(args.wheel, command('git', 'rev-parse', 'HEAD'))
    configure(eph, args.mode, tier)
    eph.set_strict_precision(True)
    overlay = args.role == 'candidate'
    primary = (args.groups / args.group / f'{args.group}_core.leb2' if overlay else
               args.data / 'leb' / f'{tier}_core.leb2')
    old = json.loads(MANIFEST.read_text())['files'][f'{tier}_core.leb2']
    if digest(primary) != old['sha256']:
        raise ValueError('core was replaced')
    eph.set_leb_file(str(primary))
    start = time.perf_counter()
    inventory = eph.get_leb_inventory()
    if not inventory['ready'] or not all(row['reviewed'] for row in inventory['files']):
        raise ValueError('incomplete or unreviewed admission')
    result = dict(build=build, admission_s=time.perf_counter() - start, version=eph.__version__,
                  primary=primary.name, tier=tier, mode=args.mode, reader=args.reader)
    flags = eph.FLG_SPEED | eph.FLG_NONUT
    controls = (eph.SUN, eph.MOON, eph.MEAN_NODE, eph.MEAN_APOG)
    result['controls'] = [eph.calc(2451545., body, flags) for body in controls]
    if spec['node']:
        result['node'] = node_metrics(eph, args.data / PINS[tier][0], tier, overlay, args.check_frames)
    if spec['belt']:
        result['belt'] = belt_metrics(eph)
    print(json.dumps(result, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True, help='wheel installed for this run')
    parser.add_argument('--groups', type=Path, help='omit for a data-v4-only measurement')
    parser.add_argument('--group', choices=GROUPS['groups'], required=True)
    parser.add_argument('--reader', choices=('owned', 'indexed'), required=True)
    parser.add_argument('--mode', choices=('leb', 'auto'), default='leb')
    parser.add_argument('--check-frames', action='store_true',
                        help='also enforce the position, radius and rate gates in both C1 frames')
    parser.add_argument('--role', choices=('original', 'candidate', 'restored'), help=argparse.SUPPRESS)
    args = parser.parse_args()
    spec = GROUPS['groups'][args.group]
    if args.check_frames and (not args.groups or not spec['node']):
        parser.error('--check-frames requires --groups and a node overlay')
    if args.role or args.groups is None:
        return capture(args, spec['tier'], spec)
    records = {}
    for role in ('original', 'candidate', 'restored'):
        worker = [sys.executable, __file__, *sys.argv[1:], '--role', role]
        records[role] = json.loads(subprocess.check_output(worker, text=True))
    old, new, restored = records.values()
    def deterministic(row):
        result = {**row, 'admission_s': None}
        if 'node' in row:
            result['node'] = {**row['node'], 'traced_ns_per_call': None}
        return result

    if deterministic(old) != deterministic(restored):
        raise ValueError('cold rollback changed a result')
    if old['build'] != new['build']:
        raise ValueError('candidate used a different build')
    if old['controls'] != new['controls']:
        raise ValueError('unrelated state or flags changed')
    if spec['belt']:
        if old['belt']['15'] != new['belt']['15']:
            raise ValueError('Chiron changed')
        for body in GROUPS['belt']['bodies']:
            if new['belt'][str(body)]['domain'] != GROUPS['belt']['domain_tt']:
                raise ValueError('expanded interval not served')
    print(json.dumps(records, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()

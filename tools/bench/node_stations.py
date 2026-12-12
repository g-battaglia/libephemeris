# SPDX-License-Identifier: AGPL-3.0
"""Independent 30-year census of bracketed geometric node reversals at TT."""
import argparse
import json
from pathlib import Path
import shutil
import tempfile

import numpy as np

from common import MANIFEST, configure, digest, identity, local_primary, select_data
from scientific_check import node_reference, summary, traced_node_calls

START, END = 2447892.5, 2458849.5  # 1990-01-01 to 2020-01-01, TT
STEP = 1/32  # TT days; audit nested 6-, 3-, 1.5- and 0.75-hour grids


def brackets(t, values):
    if (t.shape != values.shape or len(t) < 2 or not np.isfinite(values).all() or
            not np.all(np.diff(t) > 0) or (values == 0).any()):
        # A discrete zero might be a quantization plateau or a fallback. It
        # does not by itself establish an isolated physical station.
        raise ValueError('invalid station grid or ambiguous zero on a sample')
    signs = np.signbit(values)
    i = np.flatnonzero(signs[:-1] != signs[1:])
    return t[i], t[i+1], signs[i]


def nested_brackets(t, values):
    a, b, directions = brackets(t, values)
    lo, hi, coarse_directions = brackets(t[::2], values[::2])
    if (len(a) != len(lo) or not np.array_equal(directions, coarse_directions)
            or not ((lo <= a) & (b <= hi)).all()):
        raise ValueError('station census changes when the grid is refined')
    return a, b, directions


def bisect(fun, a, b, negative):
    original_hi = b.copy()
    a, b = a.copy(), b.copy()
    zero = np.zeros(a.shape, dtype=bool)
    for _ in range(24):
        # Retain both bracket endpoints. Do not equate JD roundoff with the
        # larger physical/model uncertainty of an estimated station time.
        mid = a+(b-a)/2
        v = fun(mid)
        if v.shape != mid.shape or not np.isfinite(v).all():
            raise ValueError('invalid interior rate')
        zero |= v == 0
        left = (v != 0) & (np.signbit(v) == negative)
        a, b = np.where(left, mid, a), np.where(left, b, mid)
    # If the speed rounds to zero on an interval, the first pass finds its
    # left edge. Locate its right edge independently, instead of reporting
    # a spurious sub-millisecond station precision inside a zero plateau.
    if zero.any():
        lo, hi = a[zero].copy(), original_hi[zero]
        for _ in range(24):
            mid = lo+(hi-lo)/2
            v = fun(mid)
            if v.shape != mid.shape or not np.isfinite(v).all():
                raise ValueError('invalid zero-plateau rate')
            left = (v == 0) | (np.signbit(v) == negative[zero])
            lo, hi = np.where(left, mid, lo), np.where(left, hi, mid)
        b[zero] = hi
    return (a+b)/2, (b-a)*86400


def census(tt, rate):
    values = rate(tt)
    # Report what the coarser grids miss. Only the two finest grids are used
    # to establish convergence; a different fine count is a failed census.
    refinements = {str(float(tt[stride]-tt[0])): len(brackets(tt[::stride], values[::stride])[0])
                   for stride in (8, 4, 2, 1) if stride < len(tt)}
    a, b, negative = nested_brackets(tt, values)
    if not len(a):
        raise ValueError('no station brackets')
    roots, width = bisect(rate, a, b, negative)
    return roots, negative, width, refinements


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', type=Path, required=True)
    p.add_argument('--mode', choices=('leb', 'skyfield'), required=True)
    p.add_argument('--c1-primary', type=Path, help='explicit node-overlay group core')
    p.add_argument('--ledger', type=Path, help='optional new JSONL file with every paired reversal')
    args = p.parse_args()
    from node_tier_reference_trial import PINS, reference as long_reference
    tier = 'base'
    if args.c1_primary:
        tier = args.c1_primary.name.split('_')[0]
        if args.mode != 'leb' or tier not in PINS or not args.c1_primary.name.endswith('_core.leb2'):
            p.error('use an explicit C1 group primary with --mode leb')
    name, orbit_hash, _ = PINS[tier]
    core_name = f'leb/{tier}_core.leb2'
    core_hash = json.loads(MANIFEST.read_text())['files'][Path(core_name).name]['sha256']
    with tempfile.TemporaryDirectory(prefix='node-stations-') as tmp:
        data = Path(tmp)
        kernel_path = args.data / name
        if digest(kernel_path) != orbit_hash:
            raise ValueError(f'unexpected orbit input: {name}')
        if args.c1_primary:
            primary = local_primary(args.c1_primary, 'indexed')
        else:
            primary = data / core_name
            primary.parent.mkdir()
            shutil.copyfile(args.data/core_name, primary)
            select_data(data)
        if digest(primary) != core_hash:
            raise ValueError('unexpected core image')
        import erfa
        import jplephem
        import libephemeris as lib
        from jplephem.spk import SPK
        configure(lib, args.mode, tier)
        if args.mode == 'leb':
            lib.set_leb_file(str(primary))
            owner = lib.get_body_coverage(lib.TRUE_NODE, 2451545.)
            expected = primary.with_name(primary.name.replace('_core.', '_node.')) if args.c1_primary else primary
            if not owner.reviewed or not owner.data_file or Path(owner.data_file).resolve() != expected.resolve():
                raise ValueError('wrong stored node image')
        else:
            lib.set_ephemeris_file(str(kernel_path.absolute()))
        flags = lib.FLG_TRUEPOS | lib.FLG_NONUT | lib.FLG_SPEED
        def served(times):
            result = []
            for v, f in traced_node_calls(lib, times, flags, args.mode):
                if f != flags | lib.FLG_NOABERR | lib.FLG_NOGDEFL:
                    raise ValueError('unexpected geometric frame flags')
                result.append(v[3])
            return np.array(result)
        tt = np.arange(START, END+STEP/2, STEP)
        model = long_reference if args.c1_primary else node_reference
        with SPK.open(kernel_path) as kernel:
            def reference(times):
                return np.concatenate([model(kernel, times[i:i+2048])[1]
                                       for i in range(0, len(times), 2048)])
            ref, direction, width_ref, ref_counts = census(tt, reference)
            actual, direction_actual, width_actual, served_counts = census(tt, served)
        if len(actual) != len(ref) or not np.array_equal(direction_actual, direction):
            raise ValueError(f'different station census: reference {len(ref)}, candidate {len(actual)}')
        # Pair only with an isolated time neighbor, never by ordinal alone.
        residual = actual-ref
        if len(ref) < 2 or (abs(residual) >= np.minimum(np.r_[np.inf, np.diff(ref)],
                                                         np.r_[np.diff(ref), np.inf])/2).any():
            raise ValueError('station association is not unique')
        limit = 697. if args.mode == 'leb' and not args.c1_primary else .03
        if len(ref) != 1609 or not np.all(abs(residual) * 86400 <= limit):
            raise ValueError(f'station times outside {limit} s model-relative budget')
        ledger_hash = None
        if args.ledger:
            with args.ledger.open('x', encoding='utf-8', newline='\n') as stream:
                for t, u, s, w, z in zip(ref, actual, direction, width_ref, width_actual, strict=True):
                    row = dict(reference_tt=t, measured_tt=u, negative_to_positive=bool(s),
                               residual_seconds=(u-t)*86400., reference_width_seconds=w,
                               measured_width_seconds=z)
                    print(json.dumps(row, allow_nan=False, sort_keys=True), file=stream)
            ledger_hash = digest(args.ledger)
        print(json.dumps(dict(mode=args.mode, start_tt=START, end_tt=END, step_days=STEP,
                              ledger_sha256=ledger_hash,
                              bracketed_stations=len(ref), negative_to_positive=int(direction.sum()),
                              reference_counts_by_step=ref_counts, served_counts_by_step=served_counts,
                              maximum_bracket_width_seconds=float(max(width_ref.max(), width_actual.max())),
                              station_residual_seconds=summary(residual*86400, ref),
                              orbit_sha256=orbit_hash, core_sha256=core_hash,
                              node_sha256=digest(expected) if args.c1_primary else None,
                              extension_sha256=identity()['extension_sha256'],
                              versions=[lib.__version__, erfa.__version__, jplephem.__version__, np.__version__]),
                         allow_nan=False))


if __name__ == '__main__':
    main()

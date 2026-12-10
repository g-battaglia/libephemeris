# SPDX-License-Identifier: AGPL-3.0
"""Independent 30-year census of bracketed geometric node reversals at TT."""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile

import numpy as np

from common import MANIFEST, configure, digest, identity
from scientific_check import DE440S, node_reference, summary, traced_node_calls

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
    p.add_argument('--ledger', type=Path, help='optional new JSONL file with every paired reversal')
    args = p.parse_args()
    core_name = 'leb/base_core.leb2'
    core_hash = json.loads(MANIFEST.read_text())['files']['base_core.leb2']['sha256']
    with tempfile.TemporaryDirectory(prefix='node-stations-') as name:
        data = Path(name)
        (data/'leb').mkdir()
        for file, pin in (('de440s.bsp', DE440S), (core_name, core_hash)):
            shutil.copyfile(args.data/file, data/file)
            if digest(data/file) != pin:
                raise ValueError(f'unexpected staged input: {file}')
        for key in list(os.environ):
            if key.startswith('LIBEPHEMERIS_'):
                del os.environ[key]
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data/'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(data/'absent.env'))
        import erfa
        import jplephem
        import libephemeris as lib
        from jplephem.spk import SPK
        configure(lib, args.mode, 'base')
        if args.mode == 'leb':
            lib.set_leb_file(str(data/core_name))
            reader = lib.get_leb_reader()
            if (reader is None or Path(reader.path).resolve() != (data/core_name).resolve()
                    or not reader.has_body(lib.TRUE_NODE)):
                raise ValueError('wrong stored node image')
            reader.close()
        else:
            lib.set_ephemeris_file(str(data/'de440s.bsp'))
        flags = lib.FLG_TRUEPOS | lib.FLG_NONUT | lib.FLG_SPEED
        def served(times):
            result = []
            for v, f in traced_node_calls(lib, times, flags, args.mode):
                if f != flags | lib.FLG_NOABERR | lib.FLG_NOGDEFL:
                    raise ValueError('unexpected geometric frame flags')
                result.append(v[3])
            return np.array(result)
        tt = np.arange(START, END+STEP/2, STEP)
        with SPK.open(data/'de440s.bsp') as kernel:
            def reference(times):
                return np.concatenate([node_reference(kernel, times[i:i+2048])[1]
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
                              orbit_sha256=DE440S, core_sha256=core_hash,
                              extension_sha256=identity()['extension_sha256'],
                              versions=[lib.__version__, erfa.__version__, jplephem.__version__, np.__version__]),
                         allow_nan=False))


if __name__ == '__main__':
    main()

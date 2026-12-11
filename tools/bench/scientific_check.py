# SPDX-License-Identifier: AGPL-3.0
"""Offline geometric ascending-node and apparent sidereal-time qualification.

Run against an explicitly installed wheel, not an extension from the checkout.
The SPK supplies the orbital solution; agreement is not an observational bound.
"""
import argparse
import json
from pathlib import Path


DE440S = 'c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2'
MANIFEST = Path(__file__).resolve().parents[2] / 'core/data/leb2/data-v4-manifest.json'


from common import digest


def orbit(segment, jd, fraction):
    """Position, velocity and acceleration at split TDB in km and days."""
    from numpy.polynomial import chebyshev

    start, span, coefficients = segment.load_array()
    record = ((jd - start + fraction) // span).astype(int)
    if (record < 0).any() or (record >= coefficients.shape[1]).any():
        raise ValueError('epoch outside polynomial records')
    phase = 2 * ((jd - start - record * span) + fraction) / span - 1
    selected = coefficients[:, record, :].transpose(2, 0, 1)
    return [chebyshev.chebval(phase, chebyshev.chebder(selected, m=n, scl=2/span),
                              tensor=False).T for n in range(3)]


def node_reference(kernel, epochs):
    """Differentiate the geocentric angular momentum in the moving ecliptic."""
    import erfa
    import numpy as np

    jd = np.floor(epochs)
    f = epochs - jd
    # UT and longitude do not enter the observer terms at the geocentre.
    def clock(offset):
        return erfa.dtdb(jd, f + offset, 0., 0., 0., 0.)
    fraction = f + clock(0) / 86400
    tdb_rate = 1 + (clock(.01) - clock(-.01)) / (.02 * 86400)
    r, v, a = (m-e for m, e in zip(orbit(kernel[3, 301], jd, fraction),
                                   orbit(kernel[3, 399], jd, fraction), strict=True))
    h = np.cross(r, v)
    frame = erfa.ecm06(jd, f)
    frame_rate = (erfa.ecm06(jd, f+.01) - erfa.ecm06(jd, f-.01)) / .02
    def rotate(matrix, vector):
        return np.einsum('nij,nj->ni', matrix, vector)
    j = rotate(frame, h)
    dj = rotate(frame_rate, h) + rotate(frame, np.cross(r, a)) * tdb_rate[:, None]
    lon = np.degrees(np.arctan2(j[:, 0], -j[:, 1]))
    rate = (j[:, 0]*dj[:, 1] - j[:, 1]*dj[:, 0]) / (j[:, 0]**2 + j[:, 1]**2)
    return lon, np.degrees(rate)


def summary(delta, epochs):
    import numpy as np
    if not len(delta) or not np.isfinite(delta).all():
        raise ValueError('empty or nonfinite residual')
    absolute = np.abs(delta)
    worst = np.argmax(absolute)
    return dict(zip(('p50', 'p95', 'p99', 'max'), np.percentile(absolute, [50, 95, 99, 100]),
                    strict=True), worst_jd=float(epochs[worst]), signed_mean=float(np.mean(delta)))


def check_node_states(speed_results, plain_results, flags, plain_flags):
    """The derivative request must not change the orbit, its representation or flags."""
    import numpy as np
    speed = np.asarray([s for s, _ in speed_results], dtype=np.float64)
    plain = np.asarray([s for s, _ in plain_results], dtype=np.float64)
    if (speed.shape != (len(speed_results), 6) or plain.shape != speed.shape
            or not np.isfinite(speed).all() or not np.isfinite(plain).all()):
        raise ValueError('invalid six-component node state')
    if any(v != flags for _, v in speed_results) or any(v != plain_flags for _, v in plain_results):
        raise ValueError('unexpected returned node flags')
    if speed[:, :3].tobytes() != plain[:, :3].tobytes() or (plain[:, 3:] != 0.).any():
        raise ValueError('speed request changed central position or no-speed contract')
    return speed


def main():
    import os
    import shutil
    import tempfile
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', type=Path, required=True)
    p.add_argument('--mode', choices=('leb', 'skyfield'), required=True)
    p.add_argument('--seed', type=int, default=314159)
    p.add_argument('--count', type=int, default=10000)
    p.add_argument('--require-improved-node', action='store_true')
    p.add_argument('--require-complement', action='store_true')
    args = p.parse_args()
    if args.count < 1:
        p.error('count must be positive')
    if args.require_improved_node and args.mode == 'leb':
        p.error('--require-improved-node requires --mode skyfield; this tool selects immutable data-v4 in leb mode')
    if (args.require_improved_node or args.require_complement) and args.count < 10000:
        p.error('qualification gates require at least 10000 epochs; omit gates for exploration')
    root = args.data.resolve()
    kernel = root / 'de440s.bsp'
    expected = json.loads(MANIFEST.read_text())['files']['base_core.leb2']['sha256']
    # The orbit used by the reference must also be the only orbit available
    # to the candidate. A hash of an unused cache file is not route evidence.
    with tempfile.TemporaryDirectory(prefix='scientific-inputs-') as name:
        data = Path(name)
        (data / 'leb').mkdir()
        # Validate the staged bytes, not a mutable source symlink. Copying these
        # two base assets also works without symlink privileges on Windows.
        shutil.copyfile(kernel, data / 'de440s.bsp')
        shutil.copyfile(root / 'leb/base_core.leb2', data / 'leb/base_core.leb2')
        if digest(data / 'de440s.bsp') != DE440S or digest(data / 'leb/base_core.leb2') != expected:
            raise ValueError('unexpected orbit or core image')
        from common import clear_engine_environment
        clear_engine_environment()
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data),
                          LIBEPHEMERIS_CONFIG=str(data / 'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(data / 'absent.env'))
        evaluate(args, data, expected)


def sidereal_probes(lib):
    """Disentangle the supplied angular arguments and configured TT clock."""
    import erfa
    import math
    ut = 2451545.125
    results = []
    try:
        for seconds, eps, psi in [(64., 23.4, .001), (86400., 23.4, .001),
                                  (64., 23.4, -.002), (64., 30., .001)]:
            lib.set_delta_t_userdef(seconds / 86400.)
            tt = ut + seconds / 86400.
            day = math.floor(tt)
            ref = math.degrees(erfa.gmst06(2451545., ut-2451545., day, tt-day)
                               + erfa.eect00(day, tt-day)) + psi * math.cos(math.radians(eps))
            actual = lib.sidtime0(ut, eps, psi) * 15.
            error = math.remainder(actual - ref, 360.) * 3600.
            if not math.isfinite(error):
                raise ValueError('nonfinite sidereal probe')
            results.append(dict(delta_t_seconds=seconds, obliquity_deg=eps,
                                nutation_deg=psi, error_arcsec=error))
    finally:
        lib.set_delta_t_userdef(64./86400.)
    return results


def traced_node_calls(lib, epochs, flags, mode):
    """The active inventory is not evidence of the body actually served."""
    wanted = 'LEB' if mode == 'leb' else 'Skyfield'
    results = []
    for tt in epochs:
        token = lib.start_tracing()
        try:
            value = lib.calc(tt, lib.TRUE_NODE, flags)
            if lib.get_trace_results().get(lib.TRUE_NODE) != wanted:
                raise ValueError(f'unexpected node provider at TT {tt}: expected {wanted}')
            results.append(value)
        finally:
            token.reset()
    return results


def evaluate(args, data, expected):
    import erfa
    import jplephem
    import numpy as np
    from jplephem.spk import SPK
    import libephemeris as lib
    kernel = data / 'de440s.bsp'
    lib.set_network_policy('sealed')
    lib.set_auto_spk_download(False)
    lib.set_precision_tier('base')
    lib.set_calc_mode(args.mode)
    if args.mode == 'leb':
        core = data / 'leb/base_core.leb2'
        lib.set_leb_file(str(core))
        reader = lib.get_leb_reader()
        if reader is None or Path(reader.path).resolve() != core.resolve() or not reader.has_body(lib.TRUE_NODE):
            raise ValueError('candidate did not acquire the pinned node image')
        reader.close()
    else:
        lib.set_ephemeris_file(str(kernel))
    lib.set_iers_delta_t_enabled(False)
    lib.set_delta_t_userdef(64./86400.)
    flags = lib.FLG_TRUEPOS | lib.FLG_NONUT | lib.FLG_SPEED
    rng = np.random.default_rng(args.seed)
    epochs = rng.uniform(2396758.5, 2506331.5, args.count)
    with SPK.open(kernel) as source:
        lon, rate = node_reference(source, epochs)
    results = traced_node_calls(lib, epochs, flags, args.mode)
    plain_flags = flags & ~lib.FLG_SPEED
    plain = traced_node_calls(lib, epochs, plain_flags, args.mode)
    geometric = lib.FLG_NOABERR | lib.FLG_NOGDEFL
    states = check_node_states(results, plain, flags | geometric, plain_flags | geometric)
    position = summary(((states[:, 0]-lon+180) % 360-180)*3600, epochs)
    velocity = summary((states[:, 3]-rate)*3600, epochs)
    # Distinct UT1 corpus: invoke the supplied-obliquity path, not the
    # automatic apparent path with its own obliquity convention.
    ut = rng.uniform(2415020.5, 2469807.5, args.count)
    tt = ut + 64./86400.
    z = np.floor(tt)
    psi, _ = erfa.nut06a(z, tt-z)
    eps = erfa.obl06(z, tt-z)
    actual = np.array([lib.sidtime0(t, e, n) for t, e, n in
                       zip(ut, np.degrees(eps), np.degrees(psi), strict=True)]) * 15
    ref = np.degrees(erfa.gst06a(np.floor(ut), ut-np.floor(ut), z, tt-z))
    gast = summary(((actual-ref+180) % 360-180)*3600, ut)
    probes = sidereal_probes(lib)
    print(json.dumps(dict(seed=args.seed, count=args.count, mode=args.mode, flags=flags,
                         returned_flags=sorted({v for _, v in results}), orbit_sha256=DE440S,
                         core_sha256=expected, versions=[lib.__version__, erfa.__version__,
                         jplephem.__version__, np.__version__], position_arcsec=position,
                         rate_arcsec_per_tt_day=velocity, gast_arcsec=gast, sidereal_probes=probes), allow_nan=False, indent=2))
    if args.require_complement and (gast['max'] > .00030 or
                                    any(abs(row['error_arcsec']) > .00030 for row in probes)):
        raise SystemExit('explicit-obliquity GAST outside the modern qualification envelope')
    if args.require_improved_node:
        p95, maximum = (.000020, .000060) if args.mode == 'leb' else (.000004, .000005)
        if velocity['p95'] > p95 or velocity['max'] > maximum:
            raise SystemExit('node rate outside the declared qualification envelope')


if __name__ == '__main__':
    main()

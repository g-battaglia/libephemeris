# SPDX-License-Identifier: AGPL-3.0
"""Offline geometric ascending-node and apparent sidereal-time qualification.

Run against an explicitly installed wheel, not an extension from the checkout.
The SPK supplies the orbital solution; agreement is not an observational bound.
"""
import argparse
import hashlib
import json
from pathlib import Path


DE440S = 'c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2'
MANIFEST = Path(__file__).resolve().parents[2] / 'core/data/leb2/data-v4-manifest.json'


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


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


def main():
    import os
    import numpy as np
    import erfa
    import jplephem
    from jplephem.spk import SPK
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
    root = args.data.resolve()
    kernel = root / 'de440s.bsp'
    expected = json.loads(MANIFEST.read_text())['files']['base_core.leb2']['sha256']
    if digest(kernel) != DE440S or digest(root/'leb/base_core.leb2') != expected:
        raise ValueError('unexpected orbit or core image')
    os.environ['LIBEPHEMERIS_DATA_DIR'] = str(root)
    import libephemeris as lib
    lib.set_network_policy('sealed')
    lib.set_auto_spk_download(False)
    lib.set_precision_tier('base')
    lib.set_calc_mode(args.mode)
    lib.set_iers_delta_t_enabled(False)
    lib.set_delta_t_userdef(64./86400.)
    flags = lib.FLG_TRUEPOS | lib.FLG_NONUT | lib.FLG_SPEED
    rng = np.random.default_rng(args.seed)
    epochs = rng.uniform(2396758.5, 2506331.5, args.count)
    with SPK.open(kernel) as source:
        lon, rate = node_reference(source, epochs)
    results = [lib.calc(t, lib.TRUE_NODE, flags) for t in epochs]
    states = np.array([s for s, _ in results])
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
    print(json.dumps(dict(seed=args.seed, count=args.count, mode=args.mode, flags=flags,
                         returned_flags=sorted({v for _, v in results}), orbit_sha256=DE440S,
                         core_sha256=expected, versions=[lib.__version__, erfa.__version__,
                         jplephem.__version__, np.__version__], position_arcsec=position,
                         rate_arcsec_per_tt_day=velocity, gast_arcsec=gast), allow_nan=False, indent=2))
    if args.require_complement and gast['max'] > .00030:
        raise SystemExit('explicit-obliquity GAST outside the modern qualification envelope')
    if args.require_improved_node:
        p95, maximum = (.000020, .000060) if args.mode == 'leb' else (.000004, .000005)
        if velocity['p95'] > p95 or velocity['max'] > maximum:
            raise SystemExit('node rate outside the declared qualification envelope')


if __name__ == '__main__':
    main()

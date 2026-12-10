"""Independent geometric-node reference at every changed canonical request epoch."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np
from jplephem.spk import SPK

from check_rotation_capture import decode
from common import configure, identity
from node_curve_generate import geometry
from node_tier_reference_trial import PINS
from scientific_check import digest, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt', type=Path, required=True)
    parser.add_argument('--primary', type=Path, required=True)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--tier', choices=PINS, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    args = parser.parse_args()
    primary = args.primary.resolve(strict=True)
    name, pin, _ = PINS[args.tier]
    kernel = args.data / name
    assert digest(kernel) == pin
    for key in list(os.environ):
        if key.startswith('LIBEPHEMERIS_'):
            del os.environ[key]
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(primary.parent), LIBEPHEMERIS_CONFIG=str(primary.parent/'absent.toml'),
                      LIBEPHEMERIS_ENV_FILE=str(primary.parent/'absent.env'), LIBEPHEMERIS_LEB_READER='indexed')
    import libephemeris as eph

    configure(eph, 'leb', args.tier)
    eph.set_leb_file(str(primary))
    packet = json.loads(args.receipt.read_text())
    assert not packet['failures']
    dates = []
    flags = eph.FLG_NONUT | eph.FLG_SPEED
    for old, new in packet['rows']:
        epoch, body, modifier = decode(old[4])
        if body != eph.TRUE_NODE:
            continue
        tt = epoch + eph.deltat(epoch) if old[3].endswith('_ut') else epoch
        dates.append(tt)
    dates = np.array(sorted(set(dates)))
    assert len(dates)
    with SPK.open(kernel) as reader:
        position, rate = geometry(reader, dates)
    actual = []
    for tt in dates:
        token = eph.start_tracing()
        try:
            x, returned = eph.calc(float(tt), eph.TRUE_NODE, flags)
            assert returned & flags == flags and eph.get_trace_results().get(eph.TRUE_NODE) == 'LEB'
            owner = eph.get_body_coverage(eph.TRUE_NODE, float(tt))
            assert owner.reviewed and owner.contains(tt) and owner.group == 'node'
            actual.append(x)
        finally:
            token.reset()
    actual = np.asarray(actual)
    errors = (actual[:, 3] - rate[:, 0]) * 3600
    report = dict(wheel=identity(args.wheel)['wheel'], count=len(dates), tier=args.tier,
                  rate_arcsec_day=summary(errors, dates), longitude_arcsec=summary(((actual[:,0]-position[:,0]+180)%360-180)*3600, dates),
                  radius_au=summary(actual[:,2]-position[:,2], dates), radial_rate_au_day=summary(actual[:,5]-rate[:,2], dates))
    print(json.dumps(report, allow_nan=False))
    assert report['rate_arcsec_day']['p95'] <= 2e-5 and report['rate_arcsec_day']['max'] <= 6e-5


if __name__ == '__main__':
    main()

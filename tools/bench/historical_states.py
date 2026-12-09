# SPDX-License-Identifier: AGPL-3.0
"""Offline geometric ICRS measurement for the extended-tier DE441 inventory.

These are model-relative residuals, not accuracy bounds on historical orbits.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile

from common import MANIFEST, configure, digest, identity
from planetary_states import AU_KM, CHAINS, clocks, observed_calls, residuals, spk_state

KERNEL = '9a824e6a8ce3d39f8a513b17278ff7b7ad226f964c76d2019b0a51d8808d6ff5'
CORE = 'extended_core.leb2'
ERAS = ((1721425.5, 1900000.), (1900000., 2100000.), (2100000., 2400000.),
        (2506333., 2817152.5))


def states(kernel, pair, day, fraction):
    """Evaluate the applicable ICRF descriptor, including descriptor seams."""
    import numpy as np
    result = np.full((len(day), 6), np.nan)
    for segment in kernel.segments:
        if (segment.center, segment.target) != pair:
            continue
        mask = (day-segment.start_jd+fraction >= 0) & (day-segment.end_jd+fraction <= 0)
        if mask.any():
            if segment.frame != 1:
                raise ValueError('reference frame is not ICRF')
            result[mask] = spk_state(segment, day[mask], fraction[mask])
    if not np.isfinite(result).all():
        raise ValueError(f'incomplete SPK coverage for {pair}')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    args = parser.parse_args()
    import numpy as np
    import erfa
    import jplephem
    from jplephem.spk import SPK
    pin = json.loads(MANIFEST.read_text())['files'][CORE]['sha256']
    with tempfile.TemporaryDirectory(prefix='historical-states-') as tmp:
        data = Path(tmp)
        (data/'leb').mkdir()
        core = data/'leb'/CORE
        source = data/'de441.bsp'
        shutil.copyfile(args.data/'leb'/CORE, core)
        shutil.copyfile(args.data/'de441.bsp', source)
        if digest(core) != pin or digest(source) != KERNEL:
            raise ValueError('unexpected extended input identity')
        for key in list(os.environ):
            if key.startswith('LIBEPHEMERIS_'):
                del os.environ[key]
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data/'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(data/'absent.env'))
        import libephemeris as lib
        configure(lib, 'leb', 'extended')
        lib.set_leb_file(str(core))
        reader = lib.get_leb_reader()
        if reader is None or Path(reader.path).resolve() != core.resolve():
            raise ValueError('extended core not selected')
        reader.close()
        flags = (lib.FLG_TRUEPOS | lib.FLG_J2000 | lib.FLG_NONUT | lib.FLG_EQUATORIAL |
                 lib.FLG_XYZ | lib.FLG_ICRS | lib.FLG_SPEED)
        rng = np.random.default_rng(901864)
        rows = []
        with SPK.open(source) as kernel:
            for start, stop in ERAS:
                epochs = rng.uniform(start, stop, 1000)
                day, fraction, rate = clocks(epochs)
                earth = states(kernel, (0, 3), day, fraction) + states(kernel, (3, 399), day, fraction)
                for body, chain in enumerate(CHAINS):
                    reference = sum(states(kernel, pair, day, fraction) for pair in chain) - earth
                    reference[:, 3:] *= rate[:, None]
                    result = observed_calls(lib, epochs, body, flags, 'leb') * AU_KM
                    rows.append(dict(domain=[start, stop], body=body, target=chain[-1][1], count=len(epochs),
                                     **residuals(result, reference, epochs)))
        print(json.dumps(dict(kind='measurement', seed=901864, orbit_sha256=KERNEL, core_sha256=pin,
                              extension_sha256=identity()['extension_sha256'], flags=flags,
                              versions=[lib.__version__, erfa.__version__, jplephem.__version__, np.__version__],
                              rows=rows), allow_nan=False))


if __name__ == '__main__':
    main()

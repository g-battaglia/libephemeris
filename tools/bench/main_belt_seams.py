# SPDX-License-Identifier: AGPL-3.0
"""Exercise every stored grid join and both neighboring binary64 TT dates."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from common import leb_index

START, END = 1721424.5, 2817154.5


def seam_epochs(row):
    n, h = row['segments'], row['step']
    if n < 1 or h <= 0 or (row['start'], row['stop']) != (START, END):
        raise ValueError('unexpected stored domain or grid')
    joins = START + np.arange(1, n)*h
    dates = np.stack((np.nextafter(joins, -np.inf), joins, np.nextafter(joins, np.inf)), axis=1).ravel()
    dates = np.r_[START, np.nextafter(START, np.inf), dates, np.nextafter(END, -np.inf), END]
    if not np.all(np.diff(dates) > 0) or not np.isclose(START+n*h, END, rtol=0, atol=np.spacing(END)):
        raise ValueError('grid does not partition the declared interval')
    return dates


def evaluate(reader, row, de, ast):
    import erfa
    import libephemeris as lib
    from check_main_belt import state

    body = row['body']
    for outside in (np.nextafter(START, -np.inf), np.nextafter(END, np.inf)):
        try:
            reader.eval_body(body, outside)
        except lib.EphemerisRangeError:
            pass
        else:
            raise ValueError(f'body {body} served an uncovered epoch {outside}')
    dates = seam_epochs(row)
    errors = []
    for i in range(0, len(dates), 2048):
        t = dates[i:i+2048]
        jd = np.floor(t)
        f = t-jd
        def offset(h):
            return erfa.dtdb(jd, f+h, 0., 0., 0., 0.)
        fraction = f+offset(0.)/86400.
        expected = (state(de, 0, 10, jd, fraction) + state(ast, 10, 2000001+body-17, jd, fraction))/149597870.7
        expected[1] *= 1 + (offset(.01)-offset(-.01))/(.02*86400.)
        served = np.asarray([reader.eval_body(body, tt) for tt in t]).transpose(1, 2, 0)
        residual = np.linalg.norm(served-expected, axis=1)/np.linalg.norm(expected, axis=1)
        if not np.isfinite(residual).all():
            raise ValueError('nonfinite residual')
        errors.append(residual)
    errors = np.concatenate(errors, axis=1)
    results = {}
    for values, name, limit in zip(errors, ('relative_position', 'relative_rate'), (1e-8, 1e-6), strict=True):
        worst = int(np.argmax(values))
        if values[worst] > limit:
            raise ValueError(f'body {body} {name} {values[worst]} at TT {dates[worst]} exceeds {limit}')
        results[name] = dict(zip(('p50', 'p95', 'p99', 'max'), np.percentile(values, [50, 95, 99, 100]),
                                 strict=True), worst_jd_tt=dates[worst])
    return dict(internal_joins=row['segments']-1, epochs=len(dates), **results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('image', 'asteroids', 'kernel'):
        p.add_argument('--'+key, type=Path, required=True)
    p.add_argument('--image-sha256', required=True)
    args = p.parse_args()
    from check_main_belt import snapshot_inputs
    with tempfile.TemporaryDirectory(prefix='belt-seams-') as name:
        evaluate_image(snapshot_inputs(args, Path(name)))


def evaluate_image(args):
    from check_main_belt import DE441, N16, configure_raw_reader, digest
    configure_raw_reader(args.image.parent)
    import libephemeris as lib
    from jplephem.spk import SPK
    image_sha = digest(args.image)
    if digest(args.asteroids) != N16 or digest(args.kernel) != DE441 or image_sha != args.image_sha256:
        raise ValueError('unexpected input digest')
    lib.set_network_policy('sealed')
    lib.set_auto_spk_download(False)
    lib.set_calc_mode('leb')
    lib.set_leb_file(str(args.image.resolve(strict=True)))
    reader = lib.get_leb_reader()
    if reader is None or Path(reader.path).resolve() != args.image.resolve():
        raise ValueError('candidate image was not selected')
    rows = {r['body']: r for r in leb_index(args.image)['bodies']}
    try:
        with SPK.open(args.kernel) as de, SPK.open(args.asteroids) as ast:
            result = {b: evaluate(reader, rows[b], de, ast) for b in range(17, 21)}
    finally:
        reader.close()
    if digest(args.image) != image_sha:
        raise ValueError('staged image changed during evaluation')
    print(json.dumps(dict(image_sha256=image_sha, image_source_name=args.image_source_name,
                          scope='raw image, not group admission',
                          sb441_sha256=N16, de441_sha256=DE441, bodies=result), allow_nan=False))


if __name__ == '__main__':
    main()

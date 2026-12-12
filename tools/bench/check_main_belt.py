# SPDX-License-Identifier: AGPL-3.0
"""Verify a four-channel research image against independent SB441 evaluation."""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile

DE441 = '9a824e6a8ce3d39f8a513b17278ff7b7ad226f964c76d2019b0a51d8808d6ff5'
N16 = '919d612ce3c72a78fc7158f9120156542d0f21e6b8b052e4c1339c759747fd90'
START, END = 1721424.5, 2817154.5  # TT; guard both civil endpoints.


from common import ROOT, clear_engine_environment, digest

LOCAL_GROUPS = ROOT / 'core/data/leb2/local-groups-v1.json'


def state(kernel, center, target, jd, fraction):
    """Use the highest-priority applicable descriptor, including at a seam."""
    import numpy as np
    result = np.full((2, 3, len(jd)), np.nan)
    for seg in kernel.segments:
        if (seg.center, seg.target) != (center, target):
            continue
        mask = ((jd - seg.start_jd + fraction >= 0) &
                (jd - seg.end_jd + fraction <= 0))
        if mask.any():
            if seg.frame != 1 or seg.data_type != 2:
                raise ValueError('unexpected frame or representation')
            result[:, :, mask] = seg.compute_and_differentiate(jd[mask], fraction[mask])
    if not np.isfinite(result).all():
        raise ValueError('incomplete target coverage')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kernel', type=Path, required=True)
    parser.add_argument('--asteroids', type=Path, required=True)
    parser.add_argument('--image', type=Path, required=True)
    parser.add_argument('--released-chiron', type=Path,
                        help='check an assembled five-body image against the data-v4 companion')
    args = parser.parse_args()
    # All reported hashes and numerical measurements refer to private copies,
    # rather than mutable paths that may name different files after evaluation.
    with tempfile.TemporaryDirectory(prefix='belt-check-') as name:
        evaluate(snapshot_inputs(args, Path(name)))


def snapshot_inputs(args, directory):
    staged = argparse.Namespace(**vars(args))
    for field in ('kernel', 'asteroids', 'image', 'released_chiron'):
        source = getattr(args, field, None)
        if source is not None:
            target = directory / field / source.name
            target.parent.mkdir()
            shutil.copyfile(source, target)
            if field == 'image':
                staged.image_source_name = source.name
                manifest = json.loads(LOCAL_GROUPS.read_text())
                group = next((name for name, spec in manifest['groups'].items()
                              if spec['belt'] and source.name.casefold() == f'{name}_asteroids.leb2'), None)
                if group is not None:
                    pin = manifest['belt']
                    if target.stat().st_size != pin['bytes'] or digest(target) != pin['sha256']:
                        raise ValueError(f'{group}: companion identity mismatch')
                    # Selecting a group member as a Runtime primary is refused.
                    # Check only its authenticated raw bytes in a private copy;
                    # never rename the installed member or claim group admission.
                    target = target.rename(target.with_name('raw-companion.leb2'))
            setattr(staged, field, target)
    return staged


def configure_raw_reader(directory):
    reader = os.environ.get('LIBEPHEMERIS_LEB_READER')
    clear_engine_environment()
    if reader is not None:
        os.environ['LIBEPHEMERIS_LEB_READER'] = reader
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(directory),
                      LIBEPHEMERIS_CONFIG=str(directory / 'absent.toml'),
                      LIBEPHEMERIS_ENV_FILE=str(directory / 'absent.env'))


def evaluate(args):
    configure_raw_reader(args.image.parent)
    import erfa
    import jplephem
    import numpy as np
    from jplephem.spk import SPK
    import libephemeris as lib
    if digest(args.kernel) != DE441 or digest(args.asteroids) != N16:
        raise ValueError('source image identity mismatch')
    lib.set_network_policy('sealed')
    lib.set_auto_spk_download(False)
    lib.set_calc_mode('leb')
    lib.set_leb_file(str(args.image.resolve(strict=True)))
    reader = lib.get_leb_reader()
    if reader is None or Path(reader.path).resolve() != args.image.resolve():
        raise ValueError('explicit candidate reader not acquired')
    image_sha = digest(args.image)
    seed = 89171
    # Include the target interval boundaries and the interior SB441 and DE441
    # segment joins. Add one day either side to exercise both descriptors.
    epochs = np.r_[np.random.default_rng(seed).uniform(START, END, 10000),
                   START, END, 1721425.5, 2817152.5,
                   [t+d for t in (1999474.5, 2440432.5) for d in (-1, 0, 1)]]
    jd = np.floor(epochs)
    f = epochs-jd
    def offset(day):
        return erfa.dtdb(jd, f+day, 0., 0., 0., 0.)
    td = f+offset(0)/86400
    rate = 1+(offset(.01)-offset(-.01))/(.02*86400)
    results = {}
    with SPK.open(args.asteroids) as ast, SPK.open(args.kernel) as de:
        sun = state(de, 0, 10, jd, td)
        for body in range(17, 21):
            expected = (sun+state(ast, 10, 2000001+body-17, jd, td))/149597870.7
            expected[1] *= rate
            actual = np.asarray([reader.eval_body(body, t) for t in epochs]).transpose(1, 2, 0)
            if not np.isfinite(actual).all():
                raise ValueError('nonfinite served state')
            errors = np.linalg.norm(actual-expected, axis=1)/np.linalg.norm(expected, axis=1)
            maxima = errors.max(axis=1)
            results[body] = maxima.tolist()
            if not (maxima <= (1e-8, 1e-6)).all():
                raise ValueError(f'body {body}: relative position/rate error {maxima}')
    inventory = [17, 18, 19, 20]
    if args.released_chiron:
        inventory.insert(0, 15)
        if digest(args.released_chiron) != '2c9c9f999e22857bc24c0bbfd55e95192739f4984da56a8d19156d8c03e6907c':
            raise ValueError('unexpected released companion')
        lib.set_leb_file(str(args.released_chiron.resolve(strict=True)))
        original = lib.get_leb_reader()
        for tt in np.r_[2305447.5, 2634166.5, np.random.default_rng(seed).uniform(2305447.5, 2634166.5, 10000)]:
            old = np.array(original.eval_body(15, tt))
            new = np.array(reader.eval_body(15, tt))
            if old.tobytes() != new.tobytes():
                raise ValueError(f'Chiron position or rate changed at TT {tt}')
        original.close()
    if sorted(reader.body_ids()) != inventory:
        raise ValueError('unexpected channel inventory')
    reader.close()
    if digest(args.image) != image_sha:
        raise ValueError('staged image changed during evaluation')
    print(json.dumps(dict(samples_per_body=len(epochs), seed=seed, max_relative_errors=results,
                          image_sha256=image_sha, image_source_name=args.image_source_name,
                          scope='raw image, not group admission',
                          versions=[lib.__version__, erfa.__version__,
                          jplephem.__version__, np.__version__]), indent=2))


if __name__ == '__main__':
    main()

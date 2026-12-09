# SPDX-License-Identifier: AGPL-3.0
"""Additive two-wheel apparent-rotation qualification; does not replace bitdiff."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import tempfile
import warnings

from common import configure, digest, identity
from horizon_rotation import expected

BASE_SHA = 'b891de02f82b68346046da67389fd3713aa81ab299287c632cb20cc396397964'

# Published archive digests: https://pypi.org/pypi/libephemeris/4.0.0/json
PUBLISHED = {
    '2fa6c48ca52446d8dd9c3009d91f58faac1851efd50bd19b1ae6fd0122c02bf1',
    '2ffded131a8bc76657d812a73ab62664a9dd9fd19db4d67772f06db99ca37226',
    '66ede025eb132d4616b586902d47c5500186c8a9ee17ffb97c669ce442012855',
    '092bc5f09beca236b91e0de10cbb3590269a1474369ae3e5d606c28179fa792f',
}


def cases():
    jd, site = 2451668.5, (12.5, 41.9, 50.)
    for api in ('houses', 'houses_ex', 'houses_ex2', 'houses_with_fallback'):
        for system in ('P', 'W', 'G'):
            args = [jd, site[1], site[0], system]
            yield api, args+['O'] if api.endswith('fallback') else args
    yield 'sidtime', [jd]
    yield 'sidtime0', [jd, 23.4, .001]
    for api in ('rise_trans', 'rise_trans_true_hor'):
        for event in (1, 2, 4, 8):
            yield api, [jd, 0, event, list(site)]
    for epoch in (2457987.25, 2460409.25):
        yield 'sol_eclipse_where', [epoch]
        for api in ('sol_eclipse_how', 'sol_eclipse_when_loc', 'lun_eclipse_how', 'lun_eclipse_when_loc'):
            yield api, [epoch, list(site)]


def equal_word(a, b):
    return type(a) is type(b) and (struct.pack('>d', a) == struct.pack('>d', b) if type(a) is float else a == b)


def check(api, original, prediction, actual, path=()):
    """All unchanged leaves are exact; a physically predicted delta is bounded."""
    # JSON stores the two control-side tuples as lists; API result tuples must
    # retain arity and nesting. Metadata and types are not numerical deltas.
    if isinstance(original, list):
        if not isinstance(prediction, list) or not isinstance(actual, tuple) or not len(original) == len(prediction) == len(actual):
            raise ValueError(f'{api}{path}: structure differs')
        return sum(check(api, a, p, b, (*path, i)) for i, (a, p, b) in
                   enumerate(zip(original, prediction, actual, strict=True)))
    if any(type(x) is float and not math.isfinite(x) for x in (original, prediction, actual)):
        raise ValueError(f'{api}{path}: nonfinite value')
    if equal_word(original, prediction):
        if not equal_word(original, actual):
            raise ValueError(f'{api}{path}: invariant field differs')
        return 0
    if not all(type(v) is float and math.isfinite(v) for v in (original, prediction, actual)):
        raise ValueError(f'{api}{path}: nonfinite or nonnumerical change')
    # Four angular projections/additions and inverse trig are performed in
    # different orders. Use an angular roundoff budget referenced to one full
    # turn. Speed slots of houses_ex2 differentiate angles and amplify ulps.
    if api.startswith('rise_trans') or (api == 'lun_eclipse_when_loc' and path in ((1, 8), (1, 9))):
        tol = 0.  # event JDs can be resolved to the same representable word
    elif api.startswith('sidtime'):
        tol = 4*math.ulp(24.)  # hours
    elif api == 'houses_ex2' and path[0] >= 2:
        tol = 2.e-9  # deg/day; finite-difference house speeds, not angles
    else:
        tol = 16*math.ulp(360.)
    if abs(actual-prediction) > tol:
        raise ValueError(f'{api}{path}: {actual!r} vs {prediction!r}, tolerance {tol}')
    return 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', type=Path, required=True)
    p.add_argument('--wheel', type=Path, required=True, help='wheel installed in this interpreter')
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--write-control', type=Path)
    g.add_argument('--check-control', type=Path)
    args = p.parse_args()
    with tempfile.TemporaryDirectory(prefix='rotation-control-') as name:
        root = Path(name)
        (root/'leb').mkdir()
        core = root/'leb/base_core.leb2'
        shutil.copyfile(args.data/'leb/base_core.leb2', core)
        if digest(core) != BASE_SHA:
            raise ValueError('unexpected base core')
        for key in list(os.environ):
            if key.startswith('LIBEPHEMERIS_'):
                del os.environ[key]
        os.environ.update(LIBEPHEMERIS_DATA_DIR=str(root), LIBEPHEMERIS_CONFIG=str(root/'absent.toml'),
                          LIBEPHEMERIS_ENV_FILE=str(root/'absent.env'))
        import libephemeris as lib
        configure(lib, 'leb', 'base')
        lib.set_leb_file(str(core))
        reader = lib.get_leb_reader()
        if reader is None or Path(reader.path).resolve() != core.resolve():
            raise ValueError('runtime did not select the staged base core')
        reader.close()
        # These specific geometric probes are required to succeed without warnings.
        warnings.simplefilter('error')
        build = identity(args.wheel)
        env = {k: build[k] for k in ('platform', 'machine', 'libc', 'cpu', 'python', 'release')}
        env['libc'] = list(env['libc'])  # JSON has arrays, not tuples.
        requests = list(cases())
        if args.write_control:
            import erfa
            if (build['wheel']['sha256'] not in PUBLISHED or build['version'] != '4.0.0'
                    or erfa.__version__ != '2.0.1.5'):
                raise ValueError('control requires the published 4.0.0 wheel and PyERFA 2.0.1.5')
            rows = []
            for api, params in requests:
                old = getattr(lib, api)(*params)
                rows.append([api, params, old, expected(lib, api, params, old)])
            receipt = dict(schema=1, core=BASE_SHA, env=env, wheel=build['wheel']['sha256'],
                           extension=build['extension_sha256'], rows=rows)
            with args.write_control.open('x') as out:
                json.dump(receipt, out, allow_nan=False)
        else:
            raw = args.check_control.read_bytes()
            receipt = json.loads(raw)
            if (receipt['schema'] != 1 or receipt['env'] != env or receipt['core'] != BASE_SHA
                    or receipt['wheel'] not in PUBLISHED or build['extension_sha256'] == receipt['extension']):
                raise ValueError('incompatible control or control and candidate are identical')
            changes = 0
            for (api, params), row in zip(requests, receipt['rows'], strict=True):
                if row[:2] != [api, params]:
                    raise ValueError('wrong control case')
                changes += check(api, row[2], row[3], getattr(lib, api)(*params))
            print(json.dumps(dict(cases=len(requests), predicted_changed_fields=changes,
                                  control_sha256=hashlib.sha256(raw).hexdigest(),
                                  candidate_wheel=build['wheel']['sha256'],
                                  candidate_extension=build['extension_sha256'])))


if __name__ == '__main__':
    main()

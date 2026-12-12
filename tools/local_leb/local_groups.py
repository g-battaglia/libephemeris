# SPDX-License-Identifier: AGPL-3.0
"""Package and stage explicitly pinned, local-only LEB groups.

No network acquisition, installed-data modification, or overwrite is allowed.
The existing downloadable data-v4 manifest remains independent of these pins.
"""
import argparse
import ctypes
import errno
import hashlib
import os
import sys
import json
from pathlib import Path
import shutil
import tempfile

import numpy as np

from tools.leb_generation import format as wire
from tools.leb_generation.writer import BodyData, write_leb2

COORD_NODE_MEAN = 5
ROOT = Path(__file__).resolve().parents[2]
LOCAL = ROOT / 'core/data/leb2/local-groups-v1.json'
V4 = ROOT / 'core/data/leb2/data-v4-manifest.json'


def digest(path):
    with Path(path).open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def node_image(directory, tier, output):
    spec = json.loads(LOCAL.read_text())['nodes'][tier]
    report = json.loads((directory / 'report.json').read_text())
    coefficients = directory / 'mean-node.npy'
    if (report['tier'] != tier or report['domain'] != spec['domain_tt']
            or report['interval'] != spec['interval_days']
            or digest(coefficients) != report['sha256']):
        raise ValueError('curve report and coefficient identity disagree')
    values = np.load(coefficients, mmap_mode='r', allow_pickle=False)
    if values.shape != (report['segments'], 3, spec['degree']+1):
        raise ValueError('unexpected coefficient layout')
    entry = wire.BodyEntry(11, COORD_NODE_MEAN, len(values), *spec['domain_tt'],
                           spec['interval_days'], spec['degree'], 3, 0)
    header = wire.FileHeader(wire.LEB2_MAGIC, wire.LEB2_VERSION, 2, 1,
                             *spec['domain_tt'], 2451545., 1)

    def validate(path):
        if path.stat().st_size != spec['bytes'] or digest(path) != spec['sha256']:
            raise ValueError('serialized node does not match the declared local identity')

    write_leb2(output, [BodyData(entry, coefficients=values)], header,
               lossless=True, validator=validate)


def publish_directory(source: Path, target: Path):
    """Atomically publish a complete group without replacing any destination.

    POSIX rename alone can replace an existing empty directory. Use the
    platform's exclusive rename operation, or fail closed if unavailable.
    """
    if sys.platform == 'win32':
        os.rename(source, target)  # Windows rename refuses an existing target.
        return
    libc = ctypes.CDLL(None, use_errno=True)
    src, dst = os.fsencode(source), os.fsencode(target)
    if sys.platform == 'darwin':
        rename = getattr(libc, 'renamex_np', None)
        if rename is not None:
            rename.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint]
            result = rename(src, dst, 0x00000004)  # RENAME_EXCL
        else:
            raise OSError(errno.ENOSYS, 'exclusive directory rename unavailable')
    elif sys.platform.startswith('linux'):
        rename = getattr(libc, 'renameat2', None)
        if rename is not None:
            rename.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
            result = rename(-100, src, -100, dst, 1)  # AT_FDCWD, RENAME_NOREPLACE
        else:
            raise OSError(errno.ENOSYS, 'exclusive directory rename unavailable')
    else:
        raise OSError(errno.ENOSYS, 'exclusive directory rename unavailable')
    if result != 0:
        code = ctypes.get_errno()
        raise OSError(code, os.strerror(code), str(target))


def stage(group, data, output, node=None, belt=None):
    local = json.loads(LOCAL.read_text())
    spec = local['groups'][group]
    tier = spec['tier']
    if bool(node) != spec['node'] or bool(belt) != spec['belt']:
        raise ValueError('supply exactly the additional images required by the group')
    if output.exists():
        raise FileExistsError(output)
    v4 = json.loads(V4.read_text())['files']
    members = []
    for suffix in ('core', 'apogee', 'asteroids', 'exotics'):
        old = f'{tier}_{suffix}.leb2'
        source, pin, size = data/'leb'/old, v4[old]['sha256'], v4[old]['size']
        if suffix == 'asteroids' and belt:
            source, pin, size = belt, local['belt']['sha256'], local['belt']['bytes']
        members.append((source, f'{group}_{suffix}.leb2', pin, size))
    if node:
        members.append((node, f'{group}_node.leb2', local['nodes'][tier]['sha256'], local['nodes'][tier]['bytes']))
    output.parent.mkdir(parents=True, exist_ok=True)
    # Copy before checking, then admit the complete private directory in one
    # rename. A partial or changed source never publishes an accepted group.
    with tempfile.TemporaryDirectory(prefix='.local-leb-', dir=output.parent) as tmp:
        directory = Path(tmp)/'group'
        directory.mkdir()
        for source, name, pin, size in members:
            if source.stat().st_size != size:
                raise ValueError(f'local group member size mismatch: {name}')
            target = directory/name
            shutil.copyfile(source, target)
            if target.stat().st_size != size or digest(target) != pin:
                raise ValueError(f'local group member identity mismatch: {name}')
        publish_directory(directory, output)
    return output/f'{group}_core.leb2'


def main():
    local = json.loads(LOCAL.read_text())
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest='command', required=True)
    pack = commands.add_parser('node-image')
    pack.add_argument('--directory', type=Path, required=True)
    pack.add_argument('--tier', choices=local['nodes'], required=True)
    pack.add_argument('--output', type=Path, required=True)
    assemble = commands.add_parser('stage')
    assemble.add_argument('--group', choices=local['groups'], required=True)
    assemble.add_argument('--data', type=Path, required=True)
    assemble.add_argument('--node', type=Path)
    assemble.add_argument('--belt', type=Path)
    assemble.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if args.command == 'node-image':
        node_image(args.directory, args.tier, args.output)
    else:
        print(stage(args.group, args.data, args.output, args.node, args.belt))


if __name__ == '__main__':
    main()

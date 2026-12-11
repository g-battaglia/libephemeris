# SPDX-License-Identifier: AGPL-3.0
"""Hermetic explicit-local-group provenance checks."""
import hashlib
import json
from pathlib import Path

import pytest

from tools.leb_generation import local_groups


def test_publish_directory_refuses_existing_empty_destination(tmp_path):
    source = tmp_path/'source'
    source.mkdir()
    (source/'member').write_bytes(b'abc')
    target = tmp_path/'target'
    target.mkdir()
    with pytest.raises(FileExistsError):
        local_groups.publish_directory(source, target)
    assert list(target.iterdir()) == []
    assert (source/'member').read_bytes() == b'abc'
    target.rmdir()
    local_groups.publish_directory(source, target)
    assert (target/'member').read_bytes() == b'abc'


def test_local_group_pins_do_not_replace_download_manifest():
    local = json.loads(local_groups.LOCAL.read_text())
    v4 = json.loads(local_groups.V4.read_text())['files']
    assert local['retained_distribution'] == 'data-v4'
    rust = (local_groups.ROOT/'core/src/runtime/download.rs').read_text()
    for name, spec in local['groups'].items():
        assert name in rust
        for suffix in ('core', 'apogee', 'asteroids', 'exotics'):
            assert f'{name}_{suffix}.leb2' not in v4
        if spec['node']:
            assert local['nodes'][spec['tier']]['sha256'] in rust
        if spec['belt']:
            assert local['belt']['sha256'] in rust


def test_packaged_core_fixture_matches_both_authoritative_manifests():
    local = json.loads(local_groups.LOCAL.read_text())
    v4 = json.loads(local_groups.V4.read_text())['files']
    fixture = json.loads((local_groups.ROOT / 'core/tests/fixtures/local-group-pins.json').read_text())
    names = {f'{tier}_{kind}.leb2' for tier in ('base', 'medium', 'extended')
             for kind in ('core', 'apogee', 'asteroids', 'exotics')}
    retained = {name: {key: v4[name][key] for key in ('sha256', 'size')} for name in names}
    assert fixture == {'local': local, 'retained': retained}


def test_stage_verifies_private_bytes_and_rejects_missing_or_mixed(tmp_path, monkeypatch):
    data = tmp_path/'data'; (data/'leb').mkdir(parents=True)
    members = {}
    for group in ('core','apogee','asteroids','exotics'):
        filename = f'base_{group}.leb2'
        path = data/'leb'/filename
        path.write_text(group, encoding='utf-8')
        members[filename] = {'sha256': hashlib.sha256(group.encode()).hexdigest(), 'size': len(group.encode())}
    node = tmp_path/'node.leb2'; node.write_bytes(b'node')
    local = {'groups': {'base_local': {'tier':'base','node':True,'belt':False}},
             'nodes': {'base': {'sha256':hashlib.sha256(b'node').hexdigest(), 'bytes': 4}}}
    local_pin = tmp_path/'local.json'; local_pin.write_text(json.dumps(local))
    manifest = tmp_path/'v4.json'; manifest.write_text(json.dumps({'files':members}))
    monkeypatch.setattr(local_groups,'LOCAL',local_pin)
    monkeypatch.setattr(local_groups,'V4',manifest)
    output = tmp_path/'out'
    with pytest.raises(ValueError,match='exactly'):
        local_groups.stage('base_local',data,output)
    assert not output.exists()
    node.write_bytes(b'wrong')
    with pytest.raises(ValueError,match='size mismatch'):
        local_groups.stage('base_local',data,output,node)
    assert not output.exists()
    node.write_bytes(b'nope')
    with pytest.raises(ValueError,match='identity mismatch'):
        local_groups.stage('base_local',data,output,node)
    assert not output.exists()
    node.write_bytes(b'node')
    primary = local_groups.stage('base_local',data,output,node)
    assert primary.read_bytes()==b'core'
    assert (output/'base_local_node.leb2').read_bytes()==b'node'
    with pytest.raises(FileExistsError):
        local_groups.stage('base_local',data,output,node)
    assert primary.read_bytes()==b'core'

# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import warnings

import pytest

from nanoworks.engine.qe import _read_qe_state_version, _record_qe_state_version


@pytest.mark.parametrize('version', ['7.4.1', '7.5', '7.6'])
@pytest.mark.parametrize('namespace', ['', ' xmlns="urn:qe"'])
def test_state_producer_version(tmp_path, version, namespace):
    save = tmp_path / 'custom.save'
    save.mkdir()
    (save / 'data-file-schema.xml').write_text(
        f'<espresso{namespace}><general_info>'
        '<xml_format VERSION="20.04.20"/>'
        f'<creator NAME="PWSCF" VERSION="{version}"/>'
        '</general_info></espresso>', encoding='utf-8',
    )
    assert _read_qe_state_version(tmp_path, 'custom') == tuple(map(int, version.split('.')))


@pytest.mark.parametrize('xml', [None, '<broken', '<espresso/>',
    '<espresso><general_info><creator NAME="CP" VERSION="7.6"/></general_info></espresso>',
    '<espresso><general_info><creator NAME="PWSCF" VERSION="develop"/></general_info></espresso>',
    '<espresso><output><creator NAME="PWSCF" VERSION="7.6"/></output></espresso>'])
def test_unknown_state_producer_version(tmp_path, xml):
    save = tmp_path / 'nanoworks.save'
    save.mkdir()
    if xml is not None:
        (save / 'data-file-schema.xml').write_text(xml, encoding='utf-8')
    assert _read_qe_state_version(tmp_path) is None


@pytest.mark.parametrize('state,consumer,warn', [
    ((7, 4, 1), (7, 4, 1), False),
    ((7, 5), (7, 5, 0), False),
    ((7, 6), (7, 5), True),
    ((7, 4, 1), (7, 6), True),
    ((7, 5), (7, 5, 1), True),
    (None, (7, 6), False),
    ((7, 6), None, False),
])
def test_mixed_version_warning(state, consumer, warn):
    metadata = {'program': 'DOS', 'qe_version': consumer, 'job_done': True}
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter('always')
        _record_qe_state_version(metadata, state, 'dos.out')
    assert metadata['state_qe_version'] == state
    assert metadata['qe_version'] == consumer
    assert metadata['job_done'] is True
    assert len(notices) == int(warn)
    if warn:
        assert 'mixed-version compatibility is not established' in str(notices[0].message)
        assert 'dos.out' in str(notices[0].message)

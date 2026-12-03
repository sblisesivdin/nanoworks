# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import warnings
import pytest
from nanoworks.engine.qe import _read_qe_postprocessor_output, parse_qe_auxiliary_output


@pytest.mark.parametrize('program', ['DOS', 'PROJWFC', 'POST-PROC', 'EPSILON'])
@pytest.mark.parametrize('version', ['7.4.1', '7.5', '7.6', '7.7'])
def test_completed_program(tmp_path, program, version):
    log = tmp_path / 'out'
    log.write_text(f'Program {program.lower()} v.{version} starts\n JOB DONE.\n')
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter('always')
        metadata = _read_qe_postprocessor_output(log, program)
    assert metadata == {'program': program, 'qe_version': tuple(map(int, version.split('.'))), 'job_done': True}
    assert len(notices) == (0 if version == '7.4.1' else 1)
    if notices:
        assert 'has not been validated' in str(notices[0].message)


def test_legacy_missing_banner(tmp_path):
    log = tmp_path / 'out'
    log.write_text('JOB DONE.\n')
    assert _read_qe_postprocessor_output(log, 'DOS') == {'program': None, 'qe_version': None, 'job_done': True}
    with pytest.raises(ValueError, match='could not be detected'):
        parse_qe_auxiliary_output(log, expected_program='DOS')


def test_wrong_program(tmp_path):
    log = tmp_path / 'out'
    log.write_text('Program DOS v.7.5 starts\n JOB DONE.\n')
    with pytest.raises(RuntimeError, match='expected PROJWFC, found DOS'):
        _read_qe_postprocessor_output(log, 'PROJWFC')


def test_incomplete_log(tmp_path):
    log = tmp_path / 'out'
    log.write_text('Program DOS v.7.6 starts\n')
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter('always')
        metadata = _read_qe_postprocessor_output(log, 'DOS')
    assert not metadata['job_done']
    assert not notices

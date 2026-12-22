# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

with patch.object(sys, 'argv', [sys.argv[0]]):
    from nanoworks import dftsolve
from nanoworks.dft_citations import write_citation_part


def test_callback_only_completed_stages():
    solver = SimpleNamespace(groundcalc=Mock(), doscalc=Mock(side_effect=RuntimeError('failed')),
                             bandcalc=Mock())
    completed = []
    with pytest.raises(RuntimeError, match='failed'):
        dftsolve.run_calculation_stages(solver, None, ('ground', 'dos', 'band'), completed.append)
    assert completed == ['ground']
    solver.bandcalc.assert_not_called()


@pytest.mark.parametrize('optical_code', [0, 7])
def test_split_aggregates_current_invocation(tmp_path, optical_code):
    seen = []
    old = tmp_path / 'Citations.bib'
    old.write_text('previous run', encoding='utf-8')

    def child(command, env, check):
        group = env[dftsolve.GPAW_STAGE_GROUP_ENV]
        parts = Path(env[dftsolve.GPAW_CITATION_PARTS_ENV])
        seen.append(parts)
        if group == 'electronic':
            write_citation_part(parts, group, ['gpaw', 'phonopy'], ['ground', 'phonon'])
            return SimpleNamespace(returncode=0)
        if optical_code == 0:
            write_citation_part(parts, group, ['gpaw', 'ase'], ['optical'])
        return SimpleNamespace(returncode=optical_code)

    with patch.object(dftsolve, 'build_gpaw_process_command', return_value=['fake']), \
         patch.object(dftsolve.subprocess, 'run', side_effect=child), \
         patch.object(dftsolve, 'publish_dft_citations') as publish:
        assert dftsolve.run_gpaw_stage_processes(4, ['-i', 'input.py'], tmp_path) == optical_code
    expected = ('ase', 'gpaw', 'phonopy') if optical_code == 0 else ('gpaw', 'phonopy')
    stages = ('ground', 'phonon', 'optical') if optical_code == 0 else ('ground', 'phonon')
    publish.assert_called_once_with(tmp_path, expected, stages, 'GPAW')
    assert len(seen) == 2 and seen[0] == seen[1] and not seen[0].exists()
    assert old.read_text(encoding='utf-8') == 'previous run'


def test_no_citation_for_empty_components(tmp_path):
    with patch.object(dftsolve, 'append_citations') as write:
        dftsolve.publish_dft_citations(tmp_path, (), (), 'QE')
    write.assert_not_called()


def test_successful_dft_citation_write_is_silent(tmp_path, capsys):
    dftsolve.publish_dft_citations(tmp_path, ('qe',), ('ground',), 'QE')
    assert (tmp_path / 'Citations.md').is_file()
    output = capsys.readouterr()
    assert output.out == ''
    assert output.err == ''


def test_citation_io_failure_does_not_fail_calculation(tmp_path, capsys):
    with patch.object(dftsolve, 'append_citations', side_effect=OSError('disk full')):
        dftsolve.publish_dft_citations(tmp_path, ('qe',), ('ground',), 'QE')
    assert 'disk full' in capsys.readouterr().err


def test_split_citation_setup_failure_does_not_prevent_calculation(tmp_path, capsys):
    with patch.object(dftsolve, 'build_gpaw_process_command', return_value=['fake']), \
         patch.object(dftsolve, 'TemporaryDirectory', side_effect=OSError('no scratch space')), \
         patch.object(dftsolve.subprocess, 'run', return_value=SimpleNamespace(returncode=0)) as run, \
         patch.object(dftsolve, 'publish_dft_citations') as publish:
        assert dftsolve.run_gpaw_stage_processes(4, ['-i', 'input.py'], tmp_path) == 0
    assert run.call_count == 2
    for call in run.call_args_list:
        assert dftsolve.GPAW_CITATION_PARTS_ENV not in call.kwargs['env']
    publish.assert_not_called()
    assert 'no scratch space' in capsys.readouterr().err

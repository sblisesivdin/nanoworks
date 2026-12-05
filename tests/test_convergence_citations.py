# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from nanoworks import dftconverge


@pytest.mark.parametrize('engine,config,expected', [
    ('QE', {}, {'nanoworks', 'ase', 'qe', 'pseudodojo', 'xc-pbe'}),
    ('QE', {'XC_calc': 'LDA', 'Pseudo_family': ' JTH '},
     {'nanoworks', 'ase', 'qe', 'jth', 'xc-pw92'}),
    ('QE', {'XC_calc': {'name': 'HSE'}},
     {'nanoworks', 'ase', 'qe', 'pseudodojo', 'xc-hse06'}),
    ('QE', {'Pseudo_dir': '/external'}, {'nanoworks', 'ase', 'qe', 'xc-pbe'}),
    ('QE', {'Pseudopotentials': {'Si': 'Si.upf'}}, {'nanoworks', 'ase', 'qe', 'xc-pbe'}),
    ('GPAW', {}, {'nanoworks', 'ase', 'gpaw'}),
    ('GPAW', {'XC_calc': 'PBEsol'}, {'nanoworks', 'ase', 'gpaw', 'xc-pbesol'}),
    ('QE', {'vdW_calc': 'D3'}, {'nanoworks', 'ase', 'qe', 'pseudodojo', 'xc-pbe'}),
    ('QE', {'Hubbard_U': {'Ni-3d': 4.0}},
     {'nanoworks', 'ase', 'qe', 'pseudodojo', 'xc-pbe', 'method-dft-u'}),
    ('GPAW', {'Hubbard_U': {'Ni-3d': 4.0}},
     {'nanoworks', 'ase', 'gpaw', 'method-dft-u'}),
])
def test_convergence_components(engine, config, expected):
    assert set(dftconverge.convergence_citation_components(config, engine)) == expected


@pytest.fixture
def plan(tmp_path):
    return SimpleNamespace(engine='QE', input_file=tmp_path / 'input.py',
                           geometry_file=tmp_path / 'Si.cif')


@pytest.mark.parametrize('failure', [False, True])
def test_publish_once_after_completed_points(monkeypatch, plan, failure, capsys):
    directory = plan.input_file.parent / 'Si-convergence'
    directory.mkdir()
    prior = directory / 'Citations.md'
    prior.write_text('old bibliography', encoding='utf-8')
    progress = Mock()
    monkeypatch.setattr(dftconverge, 'print_convergence_progress', progress)

    def execute(config, plan, progress_callback):
        for task in ('cutoff', 'kpoints'):
            progress_callback({'event': 'start', 'task': task})
            for _ in range(3):
                progress_callback({'event': 'point', 'task': task})
        if failure:
            raise RuntimeError('next point failed')
        return 'result'

    monkeypatch.setattr(dftconverge, 'execute_convergence_plan', execute)
    if failure:
        with pytest.raises(RuntimeError, match='next point failed'):
            dftconverge.execute_with_citations({}, plan, 0)
    else:
        assert dftconverge.execute_with_citations({}, plan, 0) == 'result'
    bib = prior.read_text(encoding='utf-8')
    assert bib.count('https://doi.org/') == 6
    assert bib.startswith('old bibliography')
    assert 'dftconverge (QE): cutoff (3 points), kpoints (3 points)' in bib
    assert progress.call_count == 8
    assert capsys.readouterr().out.count('Please cite') == 1


def test_failure_before_first_point_preserves_bibliography(monkeypatch, plan):
    directory = plan.input_file.parent / 'Si-convergence'
    directory.mkdir()
    prior = directory / 'Citations.md'
    prior.write_text('previous', encoding='utf-8')
    monkeypatch.setattr(dftconverge, 'print_convergence_progress', Mock())

    def execute(config, plan, progress_callback):
        progress_callback({'event': 'start', 'task': 'cutoff'})
        raise RuntimeError('first point failed')

    monkeypatch.setattr(dftconverge, 'execute_convergence_plan', execute)
    with pytest.raises(RuntimeError, match='first point failed'):
        dftconverge.execute_with_citations({}, plan, 0)
    assert prior.read_text(encoding='utf-8') == 'previous'


def test_nonroot_does_not_publish(monkeypatch, plan):
    execute = Mock(return_value='result')
    write = Mock()
    monkeypatch.setattr(dftconverge, 'execute_convergence_plan', execute)
    monkeypatch.setattr(dftconverge, 'append_citations', write)
    assert dftconverge.execute_with_citations({}, plan, 1) == 'result'
    execute.assert_called_once_with({}, plan, progress_callback=None)
    write.assert_not_called()


def test_citation_write_failure_preserves_result(monkeypatch, plan, capsys):
    def execute(config, plan, progress_callback):
        progress_callback({'event': 'point', 'task': 'cutoff'})
        return 'result'

    monkeypatch.setattr(dftconverge, 'execute_convergence_plan', execute)
    monkeypatch.setattr(dftconverge, 'print_convergence_progress', Mock())
    monkeypatch.setattr(dftconverge, 'append_citations', Mock(side_effect=OSError('disk full')))
    assert dftconverge.execute_with_citations({}, plan, 0) == 'result'
    assert 'disk full' in capsys.readouterr().err

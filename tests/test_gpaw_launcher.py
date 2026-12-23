# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import importlib.util
import os
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace
from unittest.mock import patch

import pytest

with patch.object(sys, 'argv', [sys.argv[0]]):
    from nanoworks import dftsolve, dftconverge


@pytest.fixture(params=['solve', 'converge'])
def launch(request, monkeypatch):
    monkeypatch.delenv('GPAW_MPI_BACKEND', raising=False)
    args = SimpleNamespace(input='input.py', geometry='Si.cif')
    if request.param == 'solve':
        module = dftsolve
        call = lambda: module.build_gpaw_process_command(
            8, ['-i', args.input, '-g', args.geometry, '-E', 'GPAW'])
        tail = ['-i', args.input, '-g', args.geometry, '-E', 'GPAW']
    else:
        module = dftconverge
        call = lambda: module.build_gpaw_mpi_command(8, args)
        tail = ['-p', '8', '-i', args.input, '-g', args.geometry]
    return module, call, tail


@pytest.mark.parametrize('launcher,flag', [('mpiexec', '-np'),
                                          ('mpirun', '-np'), ('srun', '-n')])
def test_parallel_uses_current_python(launch, launcher, flag, monkeypatch):
    module, call, tail = launch
    executable = '/opt/mpi/bin/' + launcher
    # A foreign gpaw executable must not be selected or required.
    def which(name):
        assert name != 'gpaw'
        return executable if name == launcher else None

    monkeypatch.setattr(shutil, 'which', which)
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: object())
    with patch.dict(os.environ):
        assert call() == [executable, flag, '8', sys.executable,
                          '-m', 'gpaw', 'python', '--',
                          str(Path(module.__file__).resolve()), *tail]


def test_missing_gpaw_package(launch, monkeypatch):
    _, call, _ = launch
    monkeypatch.setattr(shutil, 'which', lambda name: '/usr/bin/mpiexec')
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: None)
    with pytest.raises(RuntimeError, match='current Python environment'):
        call()


def test_missing_launcher(launch, monkeypatch):
    _, call, _ = launch
    monkeypatch.setattr(shutil, 'which', lambda name: None)
    with pytest.raises(RuntimeError, match='mpiexec, mpirun, or srun'):
        call()


def test_serial_command_unchanged(monkeypatch):
    monkeypatch.setattr(shutil, 'which', lambda name: pytest.fail('PATH lookup'))
    assert dftsolve.build_gpaw_process_command(None, ['-v']) == [
        sys.executable, str(Path(dftsolve.__file__).resolve()), '-v']


@pytest.mark.parametrize('backend', [None, 'cgpaw', 'mpi4py'])
@pytest.mark.parametrize('path', ['solve', 'converge', 'split'])
def test_backend_inherited(backend, path, monkeypatch):
    monkeypatch.delenv('GPAW_MPI_BACKEND', raising=False)
    if backend is not None:
        monkeypatch.setenv('GPAW_MPI_BACKEND', backend)
    monkeypatch.setattr(shutil, 'which', lambda name: '/usr/bin/mpiexec')
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: object())
    args = SimpleNamespace(input='input.py', geometry='Si.cif')
    with patch.dict(os.environ), patch.object(os, 'execvpe') as execute:
        if path == 'solve':
            dftsolve.restart_gpaw_with_mpi(4, ['-i', 'input.py'])
            execute.assert_called_once()
            environments = [execute.call_args.args[2]]
        elif path == 'converge':
            dftconverge.restart_gpaw_with_mpi(4, args)
            execute.assert_called_once()
            environments = [execute.call_args.args[2]]
        else:
            with patch.object(dftsolve.subprocess, 'run',
                              return_value=SimpleNamespace(returncode=0)) as run:
                assert dftsolve.run_gpaw_stage_processes(4, ['-i', 'input.py']) == 0
            assert run.call_count == 2
            environments = [call.kwargs['env'] for call in run.call_args_list]
            execute.assert_not_called()
        for env in environments:
            if path == 'converge':
                assert env[dftconverge.GPAW_MPI_ENV] == '1'
            else:
                assert env[dftsolve.GPAW_EXPECTED_MPI_SIZE_ENV] == '4'
                assert env[dftsolve.STARTUP_BANNER_ENV] == '1'
            assert env.get('GPAW_MPI_BACKEND') == backend
            assert ('GPAW_MPI_BACKEND' in env) == (backend is not None)


def test_serial_backend_rejects_parallel_request(launch, monkeypatch):
    _, call, _ = launch
    monkeypatch.setenv('GPAW_MPI_BACKEND', 'serial')
    monkeypatch.setattr(shutil, 'which', lambda name: '/usr/bin/mpiexec')
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: object())
    with patch.dict(os.environ), pytest.raises(RuntimeError, match='GPAW_MPI_BACKEND=serial'):
        call()


@pytest.mark.parametrize('path', ['solve', 'converge'])
def test_serial_backend_allows_one_process(path, monkeypatch):
    monkeypatch.setenv('GPAW_MPI_BACKEND', 'serial')
    monkeypatch.setattr(shutil, 'which', lambda name: '/usr/bin/mpiexec')
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name: object())
    with patch.dict(os.environ):
        if path == 'solve':
            command = dftsolve.build_gpaw_process_command(1, ['-v'])
        else:
            command = dftconverge.build_gpaw_mpi_command(
                1, SimpleNamespace(input='input.py', geometry='Si.cif'))
        assert command[:3] == ['/usr/bin/mpiexec', '-np', '1']



def test_serial_split_records_one_process(monkeypatch):
    monkeypatch.delenv('GPAW_MPI_BACKEND', raising=False)
    with patch.object(dftsolve.subprocess, 'run',
                      return_value=SimpleNamespace(returncode=0)) as run:
        assert dftsolve.run_gpaw_stage_processes(None, ['-i', 'input.py']) == 0
    assert run.call_count == 2
    for call in run.call_args_list:
        assert call.kwargs['env'][dftsolve.GPAW_EXPECTED_MPI_SIZE_ENV] == '1'


@pytest.mark.parametrize('auto', [False, True])
@pytest.mark.parametrize('child', [False, True])
@pytest.mark.parametrize('mode', [None, '--check', '--dry-run'])
def test_dftsolve_reports_structure_once(auto, child, mode, monkeypatch, capsys):
    monkeypatch.delenv(dftsolve.STARTUP_BANNER_ENV, raising=False)
    monkeypatch.delenv(dftsolve.GPAW_EXPECTED_MPI_SIZE_ENV, raising=False)
    if child:
        monkeypatch.setenv(dftsolve.STARTUP_BANNER_ENV, '1')
        monkeypatch.setenv(dftsolve.GPAW_EXPECTED_MPI_SIZE_ENV, '4')
    argv = ['dftsolve', '-g', 'Si.cif']
    argv += ['-a'] if auto else ['-i', 'input.py']
    if mode is not None:
        argv.append(mode)
    monkeypatch.setattr(sys, 'argv', argv)
    monkeypatch.setattr(sys, 'path', sys.path.copy())

    loader = 'struct_from_auto' if auto else 'struct_from_file'
    output_arg = 'write_output' if auto else 'create_output'
    with patch.object(dftsolve, 'validate_gpaw_mpi_world'), \
         patch.object(dftsolve, loader, side_effect=ValueError('test input')) as load:
        assert dftsolve.main() == 2

    load.assert_called_once()
    assert load.call_args.kwargs['report_structure'] == (not child and mode is None)
    assert load.call_args.kwargs[output_arg] == (mode is None)
    banner = dftsolve.nanoworks.format_startup_banner('dftsolve')
    assert (banner in capsys.readouterr().out) == (not child and mode is None)


def test_dftsolve_child_checks_world_before_loading_input(monkeypatch, capsys):
    monkeypatch.setenv(dftsolve.GPAW_EXPECTED_MPI_SIZE_ENV, '8')
    with patch.object(dftsolve, 'validate_gpaw_mpi_world',
                      side_effect=RuntimeError('MPI process count mismatch')) as validate, \
         patch.object(dftsolve, 'struct_from_file') as load:
        assert dftsolve.main() == 2
    validate.assert_called_once_with('8')
    load.assert_not_called()
    assert 'MPI process count mismatch' in capsys.readouterr().err


def test_dftconverge_child_checks_world_before_loading_input(monkeypatch, capsys):
    monkeypatch.setenv(dftconverge.GPAW_MPI_ENV, '1')
    with patch.object(dftconverge, 'validate_gpaw_mpi_world',
                      side_effect=RuntimeError('MPI process count mismatch')) as validate, \
         patch.object(dftconverge, 'load_convergence_input') as load:
        with pytest.raises(SystemExit) as exc:
            dftconverge.main(['-p', '8', '-i', 'input.py', '-g', 'Si.cif'])
    assert exc.value.code == 2
    validate.assert_called_once_with(8)
    load.assert_not_called()
    assert 'MPI process count mismatch' in capsys.readouterr().err

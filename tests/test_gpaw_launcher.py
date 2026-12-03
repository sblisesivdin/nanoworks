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
def launch(request):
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

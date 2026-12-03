# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import sys
from types import ModuleType, SimpleNamespace

import pytest

from nanoworks.engine import validate_gpaw_mpi_world


def fake_worlds(monkeypatch, gpaw_size, ase_size, gpaw_rank=0, ase_rank=0):
    for package, child, size, rank in (
        ('gpaw', 'mpi', gpaw_size, gpaw_rank),
        ('ase', 'parallel', ase_size, ase_rank),
    ):
        parent = ModuleType(package)
        parent.__path__ = []
        module = ModuleType(f'{package}.{child}')
        module.world = SimpleNamespace(size=size, rank=rank)
        setattr(parent, child, module)
        monkeypatch.setitem(sys.modules, package, parent)
        monkeypatch.setitem(sys.modules, module.__name__, module)


@pytest.mark.parametrize('expected,rank', [(1, 0), (4, 0), (4, 3), ('8', 7)])
def test_matching_worlds(monkeypatch, expected, rank):
    fake_worlds(monkeypatch, int(expected), int(expected), rank, rank)
    validate_gpaw_mpi_world(expected)


@pytest.mark.parametrize('expected,actual', [(8, 1), (8, 4), (4, 8)])
def test_wrong_gpaw_size(monkeypatch, expected, actual):
    fake_worlds(monkeypatch, actual, actual)
    with pytest.raises(RuntimeError, match=f'requested {expected}, initialized {actual}'):
        validate_gpaw_mpi_world(expected)


@pytest.mark.parametrize('ase_size,ase_rank', [(1, 0), (4, 1)])
def test_ase_world_disagreement(monkeypatch, ase_size, ase_rank):
    fake_worlds(monkeypatch, 4, ase_size, ase_rank=ase_rank)
    with pytest.raises(RuntimeError, match='ASE and GPAW MPI communicators disagree'):
        validate_gpaw_mpi_world(4)


@pytest.mark.parametrize('expected', [None, '', 'invalid', '0', '-2'])
def test_invalid_expected_count(expected):
    with pytest.raises(ValueError, match='GPAW MPI process count'):
        validate_gpaw_mpi_world(expected)

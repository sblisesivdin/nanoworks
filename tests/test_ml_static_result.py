# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

from types import SimpleNamespace

import pytest

pytest.importorskip('ase')
from nanoworks.mlsolve import write_static_result


def test_static_result_has_units_and_values(tmp_path):
    config = SimpleNamespace(out_file=tmp_path / 'optimized.cif',
                             model='MACE', device='cpu')
    path = write_static_result(config, 'Si', 2, -10.25, 0.125, 0)
    assert path == tmp_path / 'Si-ML-STATIC-Result.dat'
    header, row = path.read_text(encoding='utf-8').splitlines()
    assert header.split()[-2:] == ['TotalEnergy(eV)', 'MaxForce(eV/A)']
    assert row.split()[0] == 'success'
    assert row.split()[2:] == ['mace', 'cpu', '2', '-10.25', '0.125']


def test_failed_static_result_replaces_old_numbers(tmp_path):
    config = SimpleNamespace(out_file=tmp_path / 'optimized.cif',
                             model='chgnet', device='cpu')
    path = write_static_result(config, 'Si', 2, -10.25, 0.125, 0)
    write_static_result(config, 'Si', 2, -10.25, None, 1)
    header, row = path.read_text(encoding='utf-8').splitlines()
    assert row.split()[0] == 'failed'
    assert row.split()[-2:] == ['nan', 'nan']

# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import sys
from types import ModuleType, SimpleNamespace
from unittest.mock import Mock

import pytest

from nanoworks.engine import gpaw_soc_eigenstates, create_gpaw_dos_calculator


@pytest.fixture(params=[False, True], ids=['old-api', 'zora-api'])
def upstream(monkeypatch, request):
    calls = []
    wfs = object()
    calc = SimpleNamespace(setups=object(), atoms=SimpleNamespace(cell=object()),
                           comm=object())
    gpaw = ModuleType('gpaw')
    gpaw.__path__ = []
    spin = ModuleType('gpaw.spinorbit')
    dos = ModuleType('gpaw.dos')
    if request.param:
        def soc_eigenstates(calc, *, zora, **kwargs):
            calls.append((calc, zora, kwargs))
            return wfs
    else:
        def soc_eigenstates(calc, **kwargs):
            assert 'zora' not in kwargs
            calls.append((calc, None, kwargs))
            return wfs

    class DOSCalculator:
        from_calculator = Mock(return_value='factory')

        def __init__(self, wfs, setups, cell, shift_fermi_level=True, comm=None):
            self.args = (wfs, setups, cell, shift_fermi_level, comm)

    spin.soc_eigenstates = soc_eigenstates
    dos.DOSCalculator = DOSCalculator
    for module in (gpaw, spin, dos):
        monkeypatch.setitem(sys.modules, module.__name__, module)
    return SimpleNamespace(calc=calc, calls=calls, wfs=wfs,
                           dos=DOSCalculator, newer=request.param)


def test_band_preserves_soc_method(upstream):
    assert gpaw_soc_eigenstates(upstream.calc) is upstream.wfs
    assert upstream.calls == [(upstream.calc, False if upstream.newer else None, {})]


def test_dos_preserves_soc_method(upstream):
    result = create_gpaw_dos_calculator(upstream.calc, soc=True)
    if upstream.newer:
        assert result.args == (upstream.wfs, upstream.calc.setups,
                               upstream.calc.atoms.cell, False, upstream.calc.comm)
        assert upstream.calls == [(upstream.calc, False, {'theta': 0.0, 'phi': 0.0})]
        upstream.dos.from_calculator.assert_not_called()
    else:
        assert result == 'factory'
        upstream.dos.from_calculator.assert_called_once_with(
            upstream.calc, soc=True, theta=0.0, phi=0.0, shift_fermi_level=False)


def test_non_soc_dos_unchanged(upstream):
    assert create_gpaw_dos_calculator(upstream.calc, soc=False) == 'factory'
    upstream.dos.from_calculator.assert_called_once_with(
        upstream.calc, soc=False, theta=0.0, phi=0.0, shift_fermi_level=False)
    assert upstream.calls == []

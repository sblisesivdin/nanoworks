# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import sys
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

with patch.object(sys, 'argv', [sys.argv[0]]):
    from nanoworks.dftsolve import dftsolve as DFTSolver


@pytest.mark.parametrize('xc,hybrid', [('PBE', False), ('LDA', False),
                                      ('HSE06', True), ('PBE0', True)])
def test_gpaw_density_restart_preserves_calculator_policy(xc, hybrid):
    solver = object.__new__(DFTSolver)
    solver.struct = 'silicon'
    solver.XC_calc = xc
    solver.engine = SimpleNamespace(
        is_hybrid=Mock(return_value=hybrid),
        load_gpaw_calc=Mock(side_effect=RuntimeError('stop after state load')),
    )
    with patch('nanoworks.dftsolve.parprint'), pytest.raises(
        RuntimeError, match='stop after state load',
    ):
        solver._densitycalc_gpaw()
    solver.engine.is_hybrid.assert_called_once_with(xc)
    solver.engine.load_gpaw_calc.assert_called_once_with(
        'silicon-GROUND-GPAW-Result-State.gpw', hybrid=hybrid,
        txt='silicon-EDENSITY-GPAW-Log-Calculation.txt',
    )

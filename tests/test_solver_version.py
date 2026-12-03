# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import importlib.util
from pathlib import Path
import subprocess
import sys

import pytest

from nanoworks import __version__


@pytest.mark.parametrize('solver, dependencies', [
    ('dftsolve', ('ase', 'spglib', 'matplotlib')),
    ('mdsolve', ('ase', 'asap3', 'requests')),
])
@pytest.mark.parametrize('flag', ['-v', '--version'])
def test_solver_version_exits_successfully(solver, dependencies, flag):
    for dependency in dependencies:
        if importlib.util.find_spec(dependency) is None:
            pytest.skip(f'{dependency} is required to import {solver}')
    result = subprocess.run(
        [sys.executable, '-m', f'nanoworks.{solver}', flag],
        cwd=Path(__file__).resolve().parents[1],
        capture_output=True, text=True, timeout=30,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert f'nanoworks: {solver}: version: {__version__}' in result.stdout

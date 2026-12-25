# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import json
import os
from pathlib import Path
import subprocess
import sys
import textwrap

import pytest


@pytest.mark.parametrize('inherited_threads', [None, '8'])
@pytest.mark.parametrize('arguments,requested', [([], None), (['-p', '1'], 1),
                                                (['-p', '4'], 4)])
def test_thread_limits_apply_before_numpy_import(inherited_threads, arguments, requested):
    environment = os.environ.copy()
    thread_variables = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
                        'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
                        'NUMEXPR_NUM_THREADS')
    for variable in thread_variables:
        environment.pop(variable, None)
        if inherited_threads is not None:
            environment[variable] = inherited_threads
    environment['OMP_DYNAMIC'] = 'TRUE'
    script = textwrap.dedent('''
        import builtins
        import json
        import os
        import sys

        sys.argv = ['dftsolve', *sys.argv[1:]]
        original_import = builtins.__import__
        before_numpy = {}

        def observe_import(name, *args, **kwargs):
            if name == 'numpy' and not before_numpy:
                before_numpy.update({key: os.environ.get(key) for key in (
                    'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                    'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'OMP_DYNAMIC')})
            return original_import(name, *args, **kwargs)

        builtins.__import__ = observe_import
        import nanoworks.dftsolve as driver
        print(json.dumps({'environment': before_numpy,
                          'requested': driver.REQUESTED_PARALLEL,
                          'world_size': driver.world.size,
                          'arguments': driver.FILTERED_ARGS}))
    ''')
    completed = subprocess.run(
        [sys.executable, '-c', script, *arguments],
        cwd=Path(__file__).resolve().parents[1], env=environment,
        capture_output=True, text=True, check=False, timeout=30,
    )
    assert completed.returncode == 0, completed.stderr
    result = json.loads(completed.stdout)
    for variable in thread_variables:
        assert result['environment'].get(variable) == '1', variable
    assert result['environment']['OMP_DYNAMIC'] == 'FALSE'
    assert result['requested'] == requested
    assert result['world_size'] == 1
    assert result['arguments'] == []

# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

"""Build the installed manual from the authoritative Sphinx documentation."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from setuptools import setup
from setuptools.command.build_py import build_py


def build_documentation(root, destination):
    """Render a clean, offline HTML tree, then copy it into the wheel build."""
    root = Path(root).resolve()
    destination = Path(destination).resolve()
    env = os.environ.copy()
    env['NANOWORKS_OFFLINE_DOCS'] = '1'
    env.pop('READTHEDOCS_CANONICAL_URL', None)
    with TemporaryDirectory(prefix='nanoworks-docs-') as temporary:
        temporary = Path(temporary)
        site = temporary / 'html'
        subprocess.run(
            [sys.executable, '-m', 'sphinx', '-b', 'html',
             '-d', str(temporary / 'doctrees'),
             str(root / 'docs' / 'source'), str(site)],
            cwd=root, env=env, check=True,
        )
        for required in ('index.html', 'tutorials.html', 'capabilities.html',
                         'searchindex.js', '_static', '_sources', 'llms.txt',
                         'nanoworks/SKILL.md'):
            if not (site / required).exists():
                raise RuntimeError(f'Missing documentation build output: {required}')
        if destination.exists():
            shutil.rmtree(destination)
        shutil.copytree(site, destination)


class BuildPyWithDocumentation(build_py):
    def run(self):
        super().run()
        # Editable installs read from the checkout; their manual can be
        # built explicitly without writing generated files into source control.
        if getattr(self, 'editable_mode', False):
            return
        build_documentation(
            Path(__file__).resolve().parent,
            Path(self.build_lib) / 'nanoworks' / 'docs',
        )


if __name__ == '__main__':
    setup(cmdclass={'build_py': BuildPyWithDocumentation})

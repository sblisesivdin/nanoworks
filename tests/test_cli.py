# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from nanoworks import cli


class TestNanoworksCLI(unittest.TestCase):

    def test_pseudopotential_report_explains_installed_sets(self):
        results = {
            'scalar': {
                'family': 'pseudodojo',
                'version': '0.5',
                'xc': 'pbe',
                'accuracy': 'standard',
                'format': 'upf',
                'table': 'nc-sr-05_pbe_standard',
                'relativistic': 'scalar',
                'count': 72,
                'directory': Path('/pseudos/scalar'),
                'manifest': Path('/pseudos/scalar/manifest.json'),
                'skipped': False,
            },
            'full': {
                'family': 'pseudodojo',
                'version': '0.4',
                'xc': 'pbe',
                'accuracy': 'standard',
                'format': 'upf',
                'table': 'nc-fr-04_pbe_standard',
                'relativistic': 'full',
                'count': 70,
                'directory': Path('/pseudos/full'),
                'manifest': Path('/pseudos/full/manifest.json'),
                'skipped': True,
            },
        }

        rendered = cli.format_qe_pseudo_installation(results)

        self.assertIn('PseudoDojo PBE norm-conserving UPF', rendered)
        self.assertIn('Scalar relativistic:', rendered)
        self.assertIn('Files: 72', rendered)
        self.assertIn('Status: already present', rendered)
        self.assertIn('available for SOC workflows', rendered)
        self.assertIn('dftconverge --check', rendered)

    def test_package_folder_uses_packaged_examples_directory(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            package_dir = root / 'site-packages' / 'nanoworks'
            package_dir.mkdir(parents=True)
            examples_dir = package_dir / 'examples'
            examples_dir.mkdir()

            with patch.object(
                cli.nanoworks,
                '__file__',
                str(package_dir / '__init__.py'),
            ):
                located = cli.find_package_folder('examples')

            self.assertEqual(located, examples_dir.resolve())

    def test_documentation_prefers_installed_manual(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            package_dir = root / 'nanoworks'
            package_dir.mkdir()
            checkout_manual = root / 'docs' / '_build' / 'html' / 'index.html'
            checkout_manual.parent.mkdir(parents=True)
            checkout_manual.write_text('development manual')

            with patch.object(cli.nanoworks, '__file__',
                              str(package_dir / '__init__.py')):
                self.assertEqual(cli.find_documentation(), checkout_manual.resolve())
                installed_manual = package_dir / 'docs' / 'index.html'
                installed_manual.parent.mkdir()
                installed_manual.write_text('installed manual')
                self.assertEqual(cli.find_documentation(), installed_manual.resolve())
                installed_manual.unlink()
                checkout_manual.unlink()
                self.assertIsNone(cli.find_documentation())

    @patch('nanoworks.cli.find_package_folder', return_value=None)
    @patch('nanoworks.cli.metadata.version')
    def test_version_reports_missing_optional_dependencies(
        self,
        package_version,
        _find_package_folder,
    ):
        versions = {
            'ase': '3.26.0',
        }

        def lookup(name):
            if name not in versions:
                raise cli.metadata.PackageNotFoundError(name)
            return versions[name]

        package_version.side_effect = lookup

        output = io.StringIO()
        with patch('sys.argv', ['nanoworks', '--version']):
            with patch('sys.stdout', output):
                cli.main()

        rendered = output.getvalue()
        self.assertIn('ASE: 3.26.0', rendered)
        self.assertIn('GPAW: not installed (optional)', rendered)
        self.assertIn('Phonopy: not installed (optional)', rendered)
        self.assertIn('ASAP3: not installed (optional)', rendered)

    @patch('nanoworks.cli.metadata.version')
    def test_installed_version_does_not_import_dependency(
        self,
        package_version,
    ):
        package_version.return_value = '26.7.0'

        self.assertEqual(
            cli._installed_version('gpaw', optional=True),
            '26.7.0',
        )
        package_version.assert_called_once_with('gpaw')


if __name__ == '__main__':
    unittest.main()

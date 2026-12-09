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

    def test_deploy_examples_uses_discovered_folder_and_preserves_results(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            source = root / 'shared-examples'
            source.mkdir()
            (source / 'input.py').write_text('original')
            target = root / 'home' / '.nanoworks' / 'examples'
            with patch('nanoworks.cli.os.path.expanduser', return_value=str(root / 'home')):
                with patch.object(cli, 'find_package_folder', return_value=source) as locate:
                    self.assertTrue(cli.deploy_examples())
                    locate.assert_called_once_with('examples')
                    self.assertEqual((target / 'input.py').read_text(), 'original')
                    (target / 'input.py').write_text('modified')
                    self.assertTrue(cli.deploy_examples())
                    self.assertEqual((target / 'input.py').read_text(), 'modified')
                    locate.assert_called_once_with('examples')

    def test_deploy_examples_missing_source_fails(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            with patch('nanoworks.cli.os.path.expanduser', return_value=temp_dir):
                with patch.object(cli, 'find_package_folder', return_value=None):
                    with patch('sys.stderr', io.StringIO()) as errors:
                        self.assertFalse(cli.deploy_examples())
                    self.assertIn('Could not locate', errors.getvalue())
                    self.assertFalse((Path(temp_dir) / '.nanoworks' / 'examples').exists())

    def test_skill_is_discoverable_without_rendered_manual(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            package_dir = root / 'nanoworks'
            package_dir.mkdir()
            skill = root / 'skills' / 'nanoworks' / 'SKILL.md'
            skill.parent.mkdir(parents=True)
            skill.write_text('source skill')
            with patch.object(cli.nanoworks, '__file__', str(package_dir / '__init__.py')):
                self.assertIsNone(cli.find_agent_skill())
                (root / 'pyproject.toml').touch()
                self.assertEqual(cli.find_agent_skill(), skill)
                with patch('sys.stdout', io.StringIO()) as output:
                    cli.print_version_information()
                self.assertIn(f'Agent skill: {skill}', output.getvalue())
                manual = package_dir / 'docs' / 'index.html'
                bundled = manual.parent / 'nanoworks' / 'SKILL.md'
                bundled.parent.mkdir(parents=True)
                manual.touch()
                bundled.write_text('bundled skill')
                self.assertEqual(cli.find_agent_skill(manual), bundled)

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
        self.assertIn('Developed for materials research since 2021.', rendered)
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

# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from nanoworks import cli


class TestCLIExitStatus(unittest.TestCase):
    def run_cli(self, *args):
        with patch('sys.argv', ['nanoworks', *args]), \
                patch('sys.stdout', new_callable=io.StringIO), \
                patch('sys.stderr', new_callable=io.StringIO) as stderr:
            with self.assertRaises(SystemExit) as exc:
                cli.main()
            return exc.exception.code, stderr.getvalue()

    def test_unknown_argument_does_not_install(self):
        with patch.object(cli, 'deploy_examples') as deploy:
            code, error = self.run_cli('--install-examples', '--typo')
        self.assertEqual(code, 2)
        self.assertIn('--typo', error)
        deploy.assert_not_called()

    def test_example_copy_failure_is_reported(self):
        with tempfile.TemporaryDirectory() as home, \
                patch.object(cli.os.path, 'expanduser', return_value=home), \
                patch.object(cli, 'find_package_folder', return_value=Path(home)) as locate, \
                patch.object(cli.shutil, 'copytree', side_effect=OSError('disk full')):
            code, error = self.run_cli('--install-examples')
        self.assertEqual(code, 1)
        self.assertIn('disk full', error)
        locate.assert_called_once_with('examples')

    def test_example_copy_success(self):
        with tempfile.TemporaryDirectory() as home, \
                tempfile.TemporaryDirectory() as package:
            source = Path(package) / 'examples'
            source.mkdir()
            (source / 'input.py').write_text('Ground_calc = True\n')
            with patch.object(cli.os.path, 'expanduser', return_value=home), \
                    patch.object(cli, 'find_package_folder', return_value=source) as locate:
                code, _ = self.run_cli('--install-examples')
            self.assertEqual(code, 0)
            locate.assert_called_once_with('examples')
            self.assertEqual((Path(home) / '.nanoworks/examples/input.py').read_text(),
                             'Ground_calc = True\n')

    def test_missing_example_source_is_reported(self):
        with tempfile.TemporaryDirectory() as home, \
                patch.object(cli.os.path, 'expanduser', return_value=home), \
                patch.object(cli, 'find_package_folder', return_value=None) as locate, \
                patch.object(cli.shutil, 'copytree') as copy:
            code, error = self.run_cli('--install-examples')
            self.assertEqual(code, 1)
            self.assertIn('Could not locate the installed examples folder', error)
            locate.assert_called_once_with('examples')
            copy.assert_not_called()
            self.assertFalse((Path(home) / '.nanoworks/examples').exists())

    def test_existing_examples_are_not_overwritten(self):
        with tempfile.TemporaryDirectory() as home:
            target = Path(home) / '.nanoworks/examples'
            target.mkdir(parents=True)
            (target / 'input.py').write_text('keep me')
            with patch.object(cli.os.path, 'expanduser', return_value=home), \
                    patch.object(cli, 'find_package_folder') as locate, \
                    patch.object(cli.shutil, 'copytree') as copy:
                code, _ = self.run_cli('--install-examples')
            self.assertEqual(code, 0)
            self.assertEqual((target / 'input.py').read_text(), 'keep me')
            copy.assert_not_called()
            locate.assert_not_called()

    def test_no_arguments_displays_help_successfully(self):
        code, _ = self.run_cli()
        self.assertEqual(code, 0)

    def test_pseudopotential_failure_remains_nonzero(self):
        with patch.object(cli, 'install_qe_pseudopotentials',
                          side_effect=RuntimeError('download failed')):
            code, error = self.run_cli('--install-qe-pseudos')
        self.assertEqual(code, 1)
        self.assertIn('download failed', error)

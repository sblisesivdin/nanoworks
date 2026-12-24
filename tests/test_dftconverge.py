# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import ANY, Mock, patch

from ase import Atoms

from nanoworks import dftconverge
from nanoworks.convergence import (
    ConvergenceRunResult,
    ConvergenceSelection,
    KPointSweepPoint,
    KPointSweepResult,
    LatticeSweepPoint,
    StaticEnergyResult,
)


class TestDFTConvergeCLI(unittest.TestCase):

    def test_static_settings_translate_portable_occupations(self):
        atoms = Atoms('Si', positions=[[0.0, 0.0, 0.0]])

        gpaw = dftconverge._build_static_energy_settings(
            {
                'Occupation_scheme': 'fixed',
                'Smearing_width': None,
            },
            atoms,
            'GPAW',
        )
        qe = dftconverge._build_static_energy_settings(
            {
                'Occupation_scheme': 'marzari-vanderbilt',
                'Smearing_width': 0.2,
            },
            atoms,
            'QE',
        )

        self.assertEqual(
            gpaw['occupation'],
            {'name': 'fixed-uniform'},
        )
        self.assertEqual(
            qe['occupation'],
            {'name': 'marzari-vanderbilt', 'width': 0.2},
        )

    def test_qe_backend_uses_managed_pseudos_for_hybrid_without_keywords(self):
        atoms = Atoms('Si', positions=[[0.0, 0.0, 0.0]])
        backend_loader = Mock()
        pseudo_dir = Mock(return_value=Path('/managed/pseudos'))
        pseudo_resolver = Mock(return_value={'Si': 'Si.upf'})
        plan = Mock(engine='QE')

        dftconverge._build_backend(
            {'XC_calc': 'HSE06'},
            plan,
            atoms,
            backend_loader=backend_loader,
            pseudo_dir_getter=pseudo_dir,
            pseudo_resolver=pseudo_resolver,
        )
        expected = dict(
            family='pseudodojo', xc='pbe',
            relativistic='scalar', accuracy='standard',
        )
        pseudo_dir.assert_called_once_with(**expected)
        pseudo_resolver.assert_called_once_with(atoms, **expected)
        backend_loader.assert_called_once_with(
            'QE',
            pseudopotentials={'Si': 'Si.upf'},
            pseudo_dir=Path('/managed/pseudos'),
            executable='pw.x',
        )
        settings = dftconverge._build_static_energy_settings(
            {'XC_calc': 'HSE06'}, atoms, 'QE',
        )
        self.assertEqual(settings['pseudo_xc'], 'pbe')
        self.assertEqual(settings['xc_calc'], 'HSE06')

    def test_qe_backend_preserves_explicit_custom_pseudo_files(self):
        atoms = Atoms('Si', positions=[[0.0, 0.0, 0.0]])
        backend_loader = Mock()
        pseudo_dir = Mock()
        pseudo_resolver = Mock()
        plan = Mock(engine='QE')
        dftconverge._build_backend(
            {
                'XC_calc': 'PBE',
                'Pseudo_family': 'pseudodojo',
                'Pseudo_relativistic': 'full',
                'Pseudo_dir': '/custom',
                'Pseudopotentials': {'Si': 'my_Si.upf'},
            },
            plan,
            atoms,
            backend_loader=backend_loader,
            pseudo_dir_getter=pseudo_dir,
            pseudo_resolver=pseudo_resolver,
        )
        pseudo_dir.assert_not_called()
        pseudo_resolver.assert_not_called()
        backend_loader.assert_called_once_with(
            'QE',
            pseudopotentials={'Si': 'my_Si.upf'},
            pseudo_dir='/custom',
            executable='pw.x',
        )

    def test_custom_lda_reference_is_shared_by_convergence_settings_and_backend(self):
        config = {'XC_calc': 'LDA', 'Pseudo_dir': '/custom',
                  'Pseudopotentials': {'Si': 'Si-LDA.upf'}}
        atoms = Atoms('Si', cell=[5, 5, 5], pbc=True)
        settings = dftconverge._build_static_energy_settings(config, atoms, 'QE')
        self.assertEqual(settings['pseudo_xc'], 'lda')
        loader = Mock()
        dftconverge._build_backend(config, Mock(engine='QE'), atoms, backend_loader=loader)
        self.assertEqual(loader.call_args.kwargs['pseudopotentials'], {'Si': 'Si-LDA.upf'})
        self.assertEqual(loader.call_args.kwargs['pseudo_dir'], '/custom')

    def test_removed_pseudo_controls_fail_before_backend_loading(self):
        atoms = Atoms('Si', cell=[5, 5, 5], pbc=True)
        for key, value in (('Pseudo_xc', 'pbe'), ('Pseudo_accuracy', 'standard')):
            config = {key: value}
            with self.subTest(keyword=key):
                with self.assertRaisesRegex(ValueError, 'selected automatically.*Remove: ' + key):
                    dftconverge.validate_convergence_config(config, Mock(engine='QE'))
                with self.assertRaisesRegex(ValueError, 'selected automatically'):
                    dftconverge._build_static_energy_settings(config, atoms, 'QE')
                loader = Mock()
                with self.assertRaisesRegex(ValueError, 'selected automatically'):
                    dftconverge._build_backend(config, Mock(engine='QE'), atoms,
                                              backend_loader=loader)
                loader.assert_not_called()

    def test_check_prints_ordered_plan(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['lattice', 'cutoff', 'kpoints']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "Convergence_kpoints = [2.0, 3.0, 4.0]\n"
                "Convergence_lattice_scales = [0.98, 1.0, 1.02]\n",
                encoding='utf-8',
            )
            geometry_file.write_text('test geometry', encoding='utf-8')

            output = io.StringIO()
            with redirect_stdout(output):
                result = dftconverge.main([
                    '--check',
                    '-p',
                    '4',
                    '-i',
                    str(input_file),
                    '-g',
                    str(geometry_file),
                ])

        rendered = output.getvalue()
        self.assertEqual(result, 0)
        self.assertIn('Engine: QE', rendered)
        self.assertLess(
            rendered.index('1. cutoff'),
            rendered.index('2. kpoints'),
        )
        self.assertLess(
            rendered.index('2. kpoints'),
            rendered.index('3. lattice'),
        )
        self.assertIn('Parallel processes: 4', rendered)
        self.assertIn('no calculations executed', rendered)

    def test_check_reports_malformed_python_input(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'malformed.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text('Convergence_cutoffs = [\n', encoding='utf-8')
            geometry_file.write_text('not parsed by check', encoding='utf-8')
            errors = io.StringIO()
            with redirect_stderr(errors), patch.object(
                dftconverge, 'execute_with_citations'
            ) as execute:
                with self.assertRaises(SystemExit) as raised:
                    dftconverge.main(['--check', '-i', str(input_file),
                                      '-g', str(geometry_file)])
                self.assertEqual(raised.exception.code, 2)
                execute.assert_not_called()
            self.assertIn('malformed.py', errors.getvalue())
            self.assertNotIn('Traceback', errors.getvalue())
            self.assertEqual(set(root.iterdir()), {input_file, geometry_file})

    def test_check_rejects_missing_task_values_without_engines(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'GPAW'\n"
                "Convergence_tasks = ['cutoff']\n",
                encoding='utf-8',
            )
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit) as raised:
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertEqual(raised.exception.code, 2)
        self.assertIn('Convergence_cutoffs is required', errors.getvalue())

    def test_check_rejects_mixed_kpoint_candidate_types(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['kpoints']\n"
                "Wavefunction_cutoff = 500\n"
                "Convergence_kpoints = [2.0, (4, 4, 4), 5.0]\n",
                encoding='utf-8',
            )
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit):
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertIn('cannot mix densities and meshes', errors.getvalue())

    def test_check_rejects_ground_density_with_explicit_mesh(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'GPAW'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "Ground_kpts_density = 3.0\n"
                "Ground_kpts_x = 4\n",
                encoding='utf-8',
            )
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit):
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertIn('mutually exclusive', errors.getvalue())

    def test_check_validates_qe_relativistic_mode_without_engines(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "Pseudo_relativistic = 'full'\n",
                encoding='utf-8',
            )
            self.assertEqual(
                dftconverge.main([
                    '--check',
                    '-i',
                    str(input_file),
                    '-g',
                    str(geometry_file),
                ]),
                0,
            )

            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "Pseudo_relativistic = 'invalid'\n",
                encoding='utf-8',
            )
            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit):
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertIn("must be 'scalar' or 'full'", errors.getvalue())

    def test_check_rejects_engine_prefixed_pseudo_keyword(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "QE_pseudo_relativistic = 'full'\n",
                encoding='utf-8',
            )
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit):
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertIn(
            'Engine-prefixed pseudopotential keywords',
            errors.getvalue(),
        )

    def test_check_rejects_soc_instead_of_silently_ignoring_it(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "Pseudo_relativistic = 'full'\n"
                "SOC_calc = True\n",
                encoding='utf-8',
            )
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit):
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertIn('does not enable SOC', errors.getvalue())

    def test_check_rejects_non_boolean_plot_setting(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'GPAW'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n"
                "Convergence_plot = 'yes'\n",
                encoding='utf-8',
            )
            geometry_file.write_text('not parsed by check', encoding='utf-8')

            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit):
                    dftconverge.main([
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ])

        self.assertIn('Convergence_plot must be a boolean', errors.getvalue())

    def test_packaged_convergence_examples_pass_check(self):
        example_root = (
            Path(__file__).resolve().parents[1]
            / 'nanoworks'
            / 'examples'
            / 'Convergence'
        )

        for input_name, engine in (
            ('Si-GPAW-convergence.py', 'GPAW'),
            ('Si-QE-convergence.py', 'QE'),
        ):
            with self.subTest(engine=engine):
                output = io.StringIO()
                with redirect_stdout(output):
                    result = dftconverge.main([
                        '--check',
                        '-p',
                        '4',
                        '-i',
                        str(example_root / input_name),
                        '-g',
                        str(example_root / 'Si.cif'),
                    ])

                self.assertEqual(result, 0)
                self.assertIn('Engine: ' + engine, output.getvalue())
                self.assertIn('Result: VALID', output.getvalue())

    def test_gpaw_parallel_command_uses_gpaw_python(self):
        args = Mock(
            input='convergence.py',
            geometry='structure.cif',
        )

        def find_executable(name):
            return {
                'mpiexec': '/usr/bin/mpiexec',
            }.get(name)

        with patch.object(
            dftconverge.shutil,
            'which',
            side_effect=find_executable,
        ), patch.object(
            dftconverge.importlib.util, 'find_spec', return_value=object(),
        ):
            command = dftconverge.build_gpaw_mpi_command(8, args)

        self.assertEqual(command[:9], [
            '/usr/bin/mpiexec',
            '-np',
            '8',
            dftconverge.sys.executable,
            '-m',
            'gpaw',
            'python',
            '--',
            str(Path(dftconverge.__file__).resolve()),
        ])
        self.assertEqual(
            command[-6:],
            ['-p', '8', '-i', 'convergence.py', '-g', 'structure.cif'],
        )

    def test_main_restarts_parallel_gpaw_before_execution(self):
        class Restarted(Exception):
            pass

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'GPAW'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [300, 400, 500]\n",
                encoding='utf-8',
            )
            geometry_file.write_text(
                'not read before restart',
                encoding='utf-8',
            )

            with patch.dict(
                dftconverge.os.environ,
                {dftconverge.GPAW_MPI_ENV: '0'},
            ), patch.object(
                dftconverge,
                'restart_gpaw_with_mpi',
                side_effect=Restarted,
            ) as restart, self.assertRaises(Restarted):
                dftconverge.main([
                    '-p',
                    '4',
                    '-i',
                    str(input_file),
                    '-g',
                    str(geometry_file),
                ])

        restart.assert_called_once()

    def test_cutoff_execution_maps_qe_configuration(self):
        class FakeBackend:
            name = 'QE'

            def __init__(self):
                self.calls = []

            def calculate_static_energy(self, atoms, **kwargs):
                call_index = len(self.calls)
                self.calls.append(kwargs)
                if call_index < 4:
                    energies = {
                        400.0: -20.0,
                        450.0: -20.02,
                        500.0: -20.021,
                        550.0: -20.0215,
                    }
                    energy = energies[kwargs['cutoff_ev']]
                elif call_index < 8:
                    density = kwargs['kpoint_settings']['density']
                    energies = {
                        2.0: -20.0,
                        3.0: -20.02,
                        4.0: -20.021,
                        5.0: -20.0215,
                    }
                    energy = energies[density]
                else:
                    scale = round(atoms.cell.lengths()[0] / 5.0, 2)
                    energies = {
                        0.98: -20.0,
                        1.00: -20.1,
                        1.02: -20.05,
                    }
                    energy = energies[scale]
                return StaticEnergyResult(
                    engine='QE',
                    total_energy_ev=energy,
                )

        backend = FakeBackend()
        backend_loader = Mock(return_value=backend)
        pseudo_dir_getter = Mock(return_value=Path('/pseudos'))
        pseudo_resolver = Mock(return_value={'Si': 'Si.upf'})
        progress_events = []

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text('', encoding='utf-8')
            geometry_file.write_text('', encoding='utf-8')
            plan = dftconverge.build_convergence_plan(
                config={
                    'Engine': 'QE',
                    'Convergence_tasks': [
                        'cutoff',
                        'kpoints',
                        'lattice',
                    ],
                },
                input_file=input_file,
                geometry_file=geometry_file,
                parallel_cores=6,
            )

            result = dftconverge.execute_convergence_plan(
                config={
                    'Engine': 'QE',
                    'Convergence_tasks': [
                        'cutoff',
                        'kpoints',
                        'lattice',
                    ],
                    'Convergence_cutoffs': [400, 450, 500, 550],
                    'Convergence_kpoints': [2.0, 3.0, 4.0, 5.0],
                    'Convergence_lattice_scales': [0.98, 1.0, 1.02],
                    'Ground_kpts_x': 6,
                    'Ground_kpts_y': 6,
                    'Ground_kpts_z': 2,
                    'XC_calc': 'PBE',
                    'Pseudo_relativistic': 'FULL',
                },
                plan=plan,
                structure_reader=Mock(return_value=Atoms(
                    'Si2',
                    positions=[(0, 0, 0), (1, 1, 0)],
                    cell=(5, 5, 12),
                    pbc=(True, True, False),
                )),
                backend_loader=backend_loader,
                pseudo_dir_getter=pseudo_dir_getter,
                pseudo_resolver=pseudo_resolver,
                progress_callback=progress_events.append,
            )
            artifacts = dftconverge.write_convergence_results(
                config={},
                plan=plan,
                result=result,
            )
            summary = json.loads(
                artifacts['summary'].read_text(encoding='utf-8')
            )
            with artifacts['table'].open(
                encoding='utf-8',
                newline='',
            ) as fd:
                rows = list(csv.DictReader(fd, delimiter=' '))
            optimized_structure_exists = (
                artifacts['optimized_structure'].is_file()
            )
            plot_files_are_png = all(
                artifacts[name].read_bytes().startswith(b'\x89PNG')
                for name in (
                    'cutoff_plot',
                    'kpoint_plot',
                    'lattice_plot',
                )
            )

        backend_loader.assert_called_once_with(
            'QE',
            pseudopotentials={'Si': 'Si.upf'},
            pseudo_dir=Path('/pseudos'),
            executable='pw.x',
        )
        pseudo_dir_getter.assert_called_once_with(
            family='pseudodojo',
            xc='pbe',
            relativistic='full',
            accuracy='standard',
        )
        pseudo_resolver.assert_called_once_with(
            ANY,
            family='pseudodojo',
            xc='pbe',
            relativistic='full',
            accuracy='standard',
        )
        self.assertEqual(len(backend.calls), 11)
        self.assertEqual(
            backend.calls[0]['kpoint_settings']['size'],
            (6, 6, 2),
        )
        self.assertEqual(backend.calls[0]['parallel_cores'], 6)
        self.assertEqual(result.cutoff.selection.value, 500.0)
        self.assertEqual(result.kpoints.selection.value, 4.0)
        self.assertEqual(result.lattice.selection.scale, 1.0)
        self.assertTrue(all(
            call['cutoff_ev'] == 500.0
            for call in backend.calls[4:]
        ))
        self.assertTrue(all(
            call['kpoint_settings']['density'] == 4.0
            for call in backend.calls[8:]
        ))
        self.assertTrue(all(
            'size' not in call['kpoint_settings']
            for call in backend.calls[4:]
        ))
        self.assertEqual(summary['schema_version'], 1)
        self.assertEqual(summary['selected']['cutoff_ev'], 500.0)
        self.assertEqual(
            summary['selected']['kpoints'],
            {'density': 4.0},
        )
        self.assertEqual(summary['selected']['lattice_scale'], 1.0)
        self.assertEqual(summary['lattice_fit']['model'], 'quadratic')
        self.assertGreater(
            summary['lattice_fit']['equilibrium_volume_angstrom3'],
            0.0,
        )
        self.assertNotIn(
            'coefficients',
            summary['lattice_fit'],
        )
        self.assertEqual(
            summary['sweeps']['kpoints'][0]['kpoint_settings'],
            {'density': 2.0, 'gamma': True},
        )
        self.assertEqual(len(rows), 11)
        self.assertEqual(rows[-1]['task(1)'], 'lattice')
        self.assertGreater(
            float(rows[-1]['CellVolume(A^3)']),
            0.0,
        )
        self.assertEqual(rows[0]['CellVolume(A^3)'], 'nan')
        self.assertTrue(optimized_structure_exists)
        self.assertTrue(plot_files_are_png)
        self.assertEqual(
            [event['event'] for event in progress_events],
            (
                ['start']
                + ['point'] * 4
                + ['complete']
                + ['start']
                + ['point'] * 4
                + ['complete']
                + ['start']
                + ['point'] * 3
                + ['complete']
            ),
        )
        self.assertEqual(progress_events[5]['selected'], 500.0)
        self.assertEqual(progress_events[11]['selected'], 4.0)
        self.assertEqual(progress_events[-1]['selected'], 1.0)

    def test_plot_results_regenerates_all_plots_without_calculations(self):
        summary = {
            'schema_version': 1,
            'engine': 'QE',
            'tasks': ['cutoff', 'kpoints', 'lattice'],
            'input_file': '/old/convergence.py',
            'geometry_file': '/old/Si.cif',
            'selected': {
                'cutoff_ev': 400.0,
                'kpoints': {'density': 3.0},
                'lattice_scale': 1.0,
            },
            'sweeps': {
                'cutoff': [
                    {
                        'cutoff_ev': value,
                        'total_energy_ev': energy * 2.0,
                        'energy_ev_per_atom': energy,
                    }
                    for value, energy in (
                        (300.0, -10.0),
                        (400.0, -10.1),
                        (500.0, -10.101),
                    )
                ],
                'kpoints': [
                    {
                        'value': value,
                        'kpoint_settings': {
                            'density': value,
                            'gamma': True,
                        },
                        'total_energy_ev': energy * 2.0,
                        'energy_ev_per_atom': energy,
                    }
                    for value, energy in (
                        (2.0, -10.0),
                        (3.0, -10.1),
                        (4.0, -10.101),
                    )
                ],
                'lattice': [
                    {
                        'scale': side,
                        'cell': [
                            [side, 0.0, 0.0],
                            [0.0, side, 0.0],
                            [0.0, 0.0, side],
                        ],
                        'volume_angstrom3': side ** 3,
                        'total_energy_ev': energy * 2.0,
                        'energy_ev_per_atom': energy,
                    }
                    for side, energy in (
                        (0.98, -10.0),
                        (1.0, -10.1),
                        (1.02, -10.0),
                    )
                ],
            },
        }

        with tempfile.TemporaryDirectory() as temp_dir:
            summary_file = Path(temp_dir) / 'convergence-results.json'
            summary_file.write_text(
                json.dumps(summary),
                encoding='utf-8',
            )
            output = io.StringIO()
            with patch.object(
                dftconverge,
                'execute_convergence_plan',
            ) as execute, redirect_stdout(output):
                result = dftconverge.main([
                    '--plot-results',
                    str(summary_file),
                ])

            plot_files = tuple(
                Path(temp_dir) / name
                for name in (
                    'convergence-cutoff.png',
                    'convergence-kpoints.png',
                    'convergence-lattice.png',
                )
            )
            self.assertTrue(all(
                path.read_bytes().startswith(b'\x89PNG')
                for path in plot_files
            ))

        self.assertEqual(result, 0)
        execute.assert_not_called()
        self.assertIn('Nanoworks dftconverge plots', output.getvalue())
        self.assertIn('Engine: QE', output.getvalue())

    def test_plot_results_rejects_unknown_schema(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            summary_file = Path(temp_dir) / 'convergence-results.json'
            summary_file.write_text(
                json.dumps({'schema_version': 99}),
                encoding='utf-8',
            )
            errors = io.StringIO()
            with redirect_stderr(errors):
                with self.assertRaises(SystemExit) as raised:
                    dftconverge.main([
                        '--plot-results',
                        str(summary_file),
                    ])

        self.assertEqual(raised.exception.code, 2)
        self.assertIn(
            'Unsupported convergence result schema version: 99',
            errors.getvalue(),
        )

    def test_mesh_convergence_plot_uses_categorical_axis(self):
        points = tuple(
            KPointSweepPoint(
                value=mesh,
                kpoint_settings={'size': mesh, 'gamma': True},
                total_energy_ev=energy,
                energy_ev_per_atom=energy / 2.0,
            )
            for mesh, energy in (
                ((2, 2, 2), -20.0),
                ((4, 4, 4), -20.02),
                ((6, 6, 6), -20.021),
            )
        )
        result = ConvergenceRunResult(
            kpoints=KPointSweepResult(
                points=points,
                selection=ConvergenceSelection(
                    value=(4, 4, 4),
                    index=1,
                    delta_ev_per_atom=0.01,
                    stable_deltas_ev_per_atom=(0.01, 0.0005),
                ),
            )
        )
        plan = Mock(engine='QE')

        with tempfile.TemporaryDirectory() as temp_dir:
            artifacts = dftconverge.write_convergence_plots(
                plan,
                result,
                Path(temp_dir),
            )
            rendered = artifacts['kpoint_plot'].read_bytes()

        self.assertTrue(rendered.startswith(b'\x89PNG'))

    def test_convergence_plots_can_be_disabled(self):
        plot_writer = Mock()

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text('', encoding='utf-8')
            geometry_file.write_text('', encoding='utf-8')
            plan = dftconverge.build_convergence_plan(
                config={
                    'Engine': 'GPAW',
                    'Convergence_tasks': ['cutoff'],
                },
                input_file=input_file,
                geometry_file=geometry_file,
            )
            artifacts = dftconverge.write_convergence_results(
                config={
                    'Convergence_plot': False,
                    'Convergence_workdir': str(root / 'results'),
                },
                plan=plan,
                result=ConvergenceRunResult(),
                plot_writer=plot_writer,
            )

        plot_writer.assert_not_called()
        self.assertEqual(set(artifacts), {'summary', 'table'})

    def test_energy_volume_fit_rejects_a_concave_curve(self):
        points = tuple(
            LatticeSweepPoint(
                scale=side,
                cell=(
                    (side, 0.0, 0.0),
                    (0.0, side, 0.0),
                    (0.0, 0.0, side),
                ),
                total_energy_ev=energy,
                energy_ev_per_atom=energy,
            )
            for side, energy in (
                (1.0, -49.0),
                (2.0, 0.0),
                (3.0, -361.0),
            )
        )

        self.assertIsNone(
            dftconverge.fit_lattice_energy_volume(points)
        )

    def test_progress_printer_reports_each_completed_point(self):
        output = io.StringIO()
        with redirect_stdout(output):
            dftconverge.print_convergence_progress({
                'event': 'start',
                'task': 'cutoff',
                'total': 4,
            })
            dftconverge.print_convergence_progress({
                'event': 'point',
                'task': 'cutoff',
                'index': 1,
                'total': 4,
                'value': 300.0,
                'total_energy_ev': -230.24,
                'energy_ev_per_atom': -115.12,
            })
            dftconverge.print_convergence_progress({
                'event': 'complete',
                'task': 'cutoff',
                'selected': 400.0,
            })

        rendered = output.getvalue()
        self.assertIn('Cutoff sweep started (4 points)', rendered)
        self.assertIn('[cutoff 1/4] 300 eV', rendered)
        self.assertIn('E/atom = -115.12 eV', rendered)
        self.assertIn('selected 400 eV', rendered)

    def test_cutoff_execution_maps_gpaw_spin_configuration(self):
        atoms = Mock()
        atoms.__len__ = Mock(return_value=2)
        atoms.get_chemical_symbols.return_value = ['Fe', 'Fe']
        backend = Mock()
        backend.name = 'GPAW'
        backend.calculate_static_energy.side_effect = [
            StaticEnergyResult('GPAW', -20.0),
            StaticEnergyResult('GPAW', -20.001),
            StaticEnergyResult('GPAW', -20.0015),
        ]
        backend_loader = Mock(return_value=backend)

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text('', encoding='utf-8')
            geometry_file.write_text('', encoding='utf-8')
            plan = dftconverge.build_convergence_plan(
                config={
                    'Engine': 'GPAW',
                    'Convergence_tasks': ['cutoff'],
                },
                input_file=input_file,
                geometry_file=geometry_file,
            )

            dftconverge.execute_convergence_plan(
                config={
                    'Convergence_cutoffs': [300, 350, 400],
                    'Spin_calc': True,
                    'Magmom_per_atom': {'Fe': 2.5},
                },
                plan=plan,
                structure_reader=Mock(return_value=atoms),
                backend_loader=backend_loader,
            )

        backend_loader.assert_called_once_with('GPAW')
        settings = (
            backend.calculate_static_energy.call_args_list[0]
            .kwargs['settings']
        )
        self.assertEqual(settings['magnetic_moments'], [2.5, 2.5])
        self.assertEqual(settings['xc_calc'], 'LDA')

    def test_lattice_only_requires_a_fixed_cutoff(self):
        backend = Mock()
        backend_loader = Mock(return_value=backend)

        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text('', encoding='utf-8')
            geometry_file.write_text('', encoding='utf-8')
            plan = dftconverge.build_convergence_plan(
                config={
                    'Engine': 'GPAW',
                    'Convergence_tasks': ['lattice'],
                },
                input_file=input_file,
                geometry_file=geometry_file,
            )

            with self.assertRaisesRegex(
                ValueError,
                'requires Wavefunction_cutoff',
            ):
                dftconverge.execute_convergence_plan(
                    config={
                        'Convergence_lattice_scales': [0.98, 1.0, 1.02],
                    },
                    plan=plan,
                    structure_reader=Mock(return_value=Atoms(
                        'Si',
                        cell=(5, 5, 5),
                        pbc=True,
                    )),
                    backend_loader=backend_loader,
                )

        backend.calculate_static_energy.assert_not_called()

    def test_main_executes_cutoff_workflow(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            input_file = root / 'convergence.py'
            geometry_file = root / 'structure.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Convergence_tasks = ['cutoff']\n"
                "Convergence_cutoffs = [400, 450, 500]\n",
                encoding='utf-8',
            )
            geometry_file.write_text('', encoding='utf-8')
            fake_result = Mock()
            fake_result.points = (
                Mock(
                    cutoff_ev=400.0,
                    total_energy_ev=-10.0,
                    energy_ev_per_atom=-5.0,
                ),
            )
            fake_result.selection = Mock(value=400.0, index=0)
            fake_run_result = ConvergenceRunResult(cutoff=fake_result)

            output = io.StringIO()
            with patch.object(
                dftconverge,
                'execute_convergence_plan',
                return_value=fake_run_result,
            ) as execute, redirect_stdout(output):
                result = dftconverge.main([
                    '-i',
                    str(input_file),
                    '-g',
                    str(geometry_file),
                ])

        self.assertEqual(result, 0)
        execute.assert_called_once()
        self.assertIn('Selected cutoff: 400 eV', output.getvalue())
        self.assertIn('Results: ', output.getvalue())
        self.assertNotIn('Cutoff points:', output.getvalue())


if __name__ == '__main__':
    unittest.main()

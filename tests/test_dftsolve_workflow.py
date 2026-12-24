# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import tempfile
import unittest
import sys
import json
import subprocess
import ast
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

from ase import Atoms
from ase.io import write
from ase.units import GPa

with patch.object(
    sys,
    'argv',
    [sys.argv[0]],
):
    from nanoworks.dftsolve import (
        DFTConfig,
        _spacegroup_label,
        _load_qe_ground_reference,
        _resolve_qe_spectral_reference,
        reconstruct_full_tensor,
        _validate_gpaw_elastic_fit,
        _wrap_gpaw_dispersion,
        _freeze_elastic_calculator,
        _elastic_cache_signature,
        _elastic_cache_matches,
        _write_elastic_cache,
        _validate_elastic_strain_coverage,
        _run_gpaw_geometry_optimizer,
        _gpaw_saved_reference_atoms,
        convert_atoms_to_ase,
        convert_atoms_to_phonopy,
        GPAW_STAGE_GROUP_ENV,
        ase_scalar_pressure_from_gpa,
        build_gpaw_process_command,
        check_dft_configuration,
        dftsolve as DFTSolver,
        format_dft_preflight_json,
        format_dft_preflight_report,
        guard_qe_force_commands,
        load_slurm_profile,
        main,
        parse_dft_overrides,
        prepare_qe_dry_run,
        release_stage_resources,
        required_dft_executables,
        run_calculation_stages,
        run_gpaw_stage_processes,
        should_split_gpaw_optical,
        struct_from_file,
        struct_from_auto,
        validate_qe_soc_pseudopotentials,
        write_qe_slurm_script,
    )


class TestDFTSolveWorkflow(unittest.TestCase):
    def test_gpaw_preflight_reports_missing_package_without_importing_engine(self):
        config = DFTConfig(Engine='GPAW', Ground_calc=True,
            bulk_configuration=Atoms('Si', cell=[5, 5, 5], pbc=True))
        with patch('nanoworks.dftsolve.load_engine_module',
                   side_effect=AssertionError('Preflight must not import GPAW')) as load, patch(
                   'nanoworks.dftsolve.importlib.util.find_spec', return_value=None):
            report = check_dft_configuration(config, 'unused', check_saved_state=False)
            self.assertFalse(report['ok'])
            self.assertTrue(any(error['name'] == 'python:gpaw' for error in report['errors']))
            unchecked = check_dft_configuration(config, 'unused',
                check_executables=False, check_saved_state=False)
            self.assertTrue(unchecked['ok'])
        load.assert_not_called()

    def test_phonon_paths_default_to_automatic_for_both_engines(self):
        for engine in ('QE', 'GPAW'):
            with self.subTest(engine=engine):
                self.assertIsNone(DFTConfig(Engine=engine, Phonon_calc=True).Phonon_path)
                self.assertEqual(DFTConfig(Engine=engine, Phonon_calc=True,
                    Phonon_path='LGL').Phonon_path, 'LGL')

    def _qe_elastic_only_solver(self):
        solver = object.__new__(DFTSolver)
        solver.Mode = 'PW'
        solver.Engine = 'QE'
        solver.struct = 'silicon'
        solver.XC_calc = 'PBE'
        solver.Ground_calc = False
        solver.Elastic_calc = True
        solver.Geo_optim = False
        for flag in ('DOS_calc', 'Band_calc', 'Density_calc', 'Phonon_calc', 'Optical_calc'):
            setattr(solver, flag, False)
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(), has_qe_state=Mock(return_value=False),
            validate_qe_state_spin_orbit=Mock(),
        )
        solver._load_existing_final_structure = Mock(return_value=False)
        return solver

    def test_qe_elastic_only_skips_saved_electronic_state(self):
        solver = self._qe_elastic_only_solver()
        solver._groundcalc_qe()
        solver.engine.has_qe_state.assert_not_called()
        solver.engine.validate_qe_state_spin_orbit.assert_not_called()
        solver._load_existing_final_structure.assert_called_once_with()

    def test_qe_elastic_with_postprocessing_still_requires_saved_state(self):
        for flag in ('DOS_calc', 'Band_calc', 'Density_calc', 'Phonon_calc', 'Optical_calc'):
            with self.subTest(flag=flag):
                solver = self._qe_elastic_only_solver()
                setattr(solver, flag, True)
                with self.assertRaises(SystemExit):
                    solver._groundcalc_qe()
                solver.engine.has_qe_state.assert_called_once()

    def test_qe_elastic_only_preserves_final_geometry_requirement(self):
        solver = self._qe_elastic_only_solver()
        solver.Geo_optim = True
        with self.assertRaises(SystemExit):
            solver._groundcalc_qe()
        solver._load_existing_final_structure.return_value = True
        solver._groundcalc_qe()
        solver.engine.has_qe_state.assert_not_called()

    def test_band_path_defaults_to_automatic_for_both_engines(self):
        for engine in ('QE', 'GPAW'):
            with self.subTest(engine=engine):
                self.assertIsNone(DFTConfig(Engine=engine).Band_path)
                self.assertEqual(
                    DFTConfig(Engine=engine, Band_path='LGL').Band_path,
                    'LGL',
                )

    def test_projections_are_the_only_projected_plot_selection(self):
        for engine in ('QE', 'GPAW'):
            with self.subTest(engine=engine):
                config = DFTConfig(Engine=engine, Projections=[{'atoms': [0], 'orbital': 'p'}])
                self.assertTrue(config.Projections)
                self.assertFalse(config.Band_calc)
                self.assertFalse(DFTConfig(Engine=engine).Projections)
                self.assertNotIn('Projected_band_plot', DFTConfig.__dataclass_fields__)

    def test_gpaw_soc_projections_preserve_the_unsupported_method_guard(self):
        with self.assertRaisesRegex(NotImplementedError, 'SOC projected'):
            DFTConfig(Engine='GPAW', Band_calc=True, SOC_calc=True,
                      Projections=[{'atoms': [0], 'orbital': 'p'}])

    def test_qe_dry_run_projects_only_when_the_list_is_nonempty(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'Si.upf').write_text(
                '<UPF><PP_HEADER pseudo_type="NC" z_valence="4"/></UPF>',
                encoding='utf-8')
            for projections in ([], [{'atoms': [0], 'orbital': 'p'}]):
                config = DFTConfig(Engine='QE', Ground_calc=True, Band_calc=True,
                    bulk_configuration=Atoms('Si', cell=[5, 5, 5], pbc=True),
                    Pseudo_dir=str(root), Pseudopotentials={'Si': 'Si.upf'},
                    Projections=projections)
                with patch('nanoworks.engine.qe.run_qe_program') as run:
                    plan = prepare_qe_dry_run(config, root / f'projected-{bool(projections)}')
                run.assert_not_called()
                projection_jobs = [job for job in plan['jobs']
                                   if job['executable'] == 'projwfc.x']
                self.assertEqual(len(projection_jobs), int(bool(projections)))

    def test_qe_band_reference_reads_relax_logs_before_stale_scf(self):
        import os

        for label in ('RELAX', 'VC-RELAX'):
            with self.subTest(label=label), tempfile.TemporaryDirectory() as tmp:
                struct = str(Path(tmp) / 'AgF2')
                scf = Path(struct + '-GROUND-QE-Log-SCF.txt')
                scf.write_text('old SCF', encoding='utf-8')
                relaxed = Path(struct + f'-GROUND-QE-Log-{label}.txt')
                relaxed.write_text('new relaxation', encoding='utf-8')
                os.utime(scf, ns=(1000000000, 1000000000))
                os.utime(relaxed, ns=(2000000000, 2000000000))
                result = {'fermi_energy_ev': -4.4819}
                engine = SimpleNamespace(parse_pw_output=Mock(return_value=result))
                self.assertIs(_load_qe_ground_reference(struct, engine), result)
                engine.parse_pw_output.assert_called_once_with(relaxed)

    def test_qe_band_reference_keeps_scf_only_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            struct = str(Path(tmp) / 'AgF2')
            scf = Path(struct + '-GROUND-QE-Log-SCF.txt')
            scf.write_text('SCF output', encoding='utf-8')
            result = {'fermi_energy_ev': 0.0}
            engine = SimpleNamespace(parse_pw_output=Mock(return_value=result))
            self.assertIs(_load_qe_ground_reference(struct, engine), result)
            engine.parse_pw_output.assert_called_once_with(scf)

    def test_qe_band_reference_missing_ground_log_allows_band_fallback(self):
        with tempfile.TemporaryDirectory() as tmp:
            engine = SimpleNamespace(parse_pw_output=Mock())
            self.assertIsNone(_load_qe_ground_reference(str(Path(tmp) / 'AgF2'), engine))
            engine.parse_pw_output.assert_not_called()

    def test_qe_spectral_reference_prefers_ground_scf_over_nscf_fermi(self):
        # Archived WSe2 QE SOC values: band uses SCF and DOS used NSCF.
        ground = {'fermi_energy_ev': -2.1107}
        nscf = {'fermi_energy_ev': -2.6577}
        engine = SimpleNamespace(
            resolve_qe_band_reference=Mock(
                side_effect=lambda result: {
                    'energy_ev': result['fermi_energy_ev'],
                    'source': 'fermi',
                }
            )
        )
        reference = _resolve_qe_spectral_reference(engine, ground, nscf)
        self.assertEqual(reference['energy_ev'], -2.1107)
        engine.resolve_qe_band_reference.assert_called_once_with(ground)

    def test_qe_spectral_reference_uses_nscf_when_ground_missing(self):
        nscf = {'fermi_energy_ev': -2.6577}
        engine = SimpleNamespace(
            resolve_qe_band_reference=Mock(
                return_value={'energy_ev': -2.6577, 'source': 'fermi'}
            )
        )
        reference = _resolve_qe_spectral_reference(engine, None, nscf)
        self.assertEqual(reference['energy_ev'], -2.6577)
        engine.resolve_qe_band_reference.assert_called_once_with(nscf)

    def test_qe_spectral_reference_skips_unusable_ground_result(self):
        ground = {'fermi_energy_ev': None}
        nscf = {'fermi_energy_ev': -1.6395}

        def resolve(result):
            if result['fermi_energy_ev'] is None:
                raise ValueError('No energy reference')
            return {'energy_ev': result['fermi_energy_ev'], 'source': 'fermi'}

        engine = SimpleNamespace(resolve_qe_band_reference=Mock(side_effect=resolve))
        reference = _resolve_qe_spectral_reference(engine, ground, nscf)
        self.assertEqual(reference['energy_ev'], -1.6395)
        self.assertEqual(engine.resolve_qe_band_reference.call_count, 2)
        with self.assertRaisesRegex(ValueError, 'No usable QE spectral'):
            _resolve_qe_spectral_reference(engine, None, None)

    def test_elastic_fit_rejects_finite_but_underdetermined_solution(self):
        import numpy as np

        design = np.array([[1., 0., 0.], [0., 1., 0.], [1., 1., 0.]])
        fit = np.linalg.lstsq(design, [150., 50., 200.], rcond=None)
        self.assertTrue(np.all(np.isfinite(fit[0])))
        with self.assertRaisesRegex(RuntimeError, 'rank 2 for 3 independent constants'):
            _validate_gpaw_elastic_fit(fit[0], fit)

    def test_elastic_fit_accepts_full_rank_with_empty_residuals(self):
        import numpy as np

        fit = np.linalg.lstsq(np.eye(3), [150., 50., 80.], rcond=None)
        self.assertEqual(fit[1].size, 0)
        _validate_gpaw_elastic_fit(fit[0], fit)

    def test_gpaw_elastic_reuses_stresses_and_writes_cartesian_tensor(self):
        import io
        import zipfile
        import numpy as np
        from ase.io import read

        archive = Path(__file__).resolve().parents[1] / 'docs/source/_static/examples/tic-gpaw-elastic-audit-reference.zip'
        with zipfile.ZipFile(archive) as z:
            name = next(n for n in z.namelist() if n.endswith('deformations.traj'))
            frames = read(io.BytesIO(z.read(name)), format='traj', index=':')
        for atoms in frames:
            atoms.info['nanoworks_elastic_signature'] = 'verified-test-stresses'
        ref = frames[2]
        with tempfile.TemporaryDirectory() as tmp:
            prefix = str(Path(tmp) / 'TiC')
            Path(prefix + '-GROUND-GPAW-Result-State.gpw').touch()
            write(prefix + '-ELASTIC-GPAW-Result-Elastic-deformations.traj', frames)
            config = DFTConfig(Engine='GPAW', Elastic_calc=True, bulk_configuration=ref)
            solver = object.__new__(DFTSolver)
            solver.__dict__.update(vars(config))
            solver.config, solver.struct = config, prefix
            solver.scf_settings = {}
            solver.engine = SimpleNamespace(
                resolve_elastic_settings=Mock(return_value=('PBE', {}, {}, False)),
                load_gpaw_calc=Mock(return_value=ref.calc),
                create_elastic_calc=Mock(side_effect=AssertionError('Cached stresses must be reused')),
            )
            with patch('nanoworks.dftsolve._gpaw_saved_reference_atoms', return_value=ref), \
                 patch('nanoworks.dftsolve._elastic_cache_signature', return_value='verified-test-stresses'), \
                 patch('nanoworks.dftsolve.reconstruct_full_tensor', side_effect=AssertionError('No canonical reconstruction')):
                solver._elasticcalc_gpaw()
            solver.engine.create_elastic_calc.assert_not_called()
            text = Path(prefix + '-ELASTIC-GPAW-Result-Elastic-AllResults.txt').read_text()
            self.assertIn('input Cartesian; Voigt order xx yy zz yz xz xy', text)
            self.assertIn('Cartesian strain rank: 6 of 6', text)
            self.assertIn('Raw response maximum asymmetry (GPa): 0.135749', text)
            matrix_text = text[text.index('[['):text.index(']]') + 2]
            values = np.fromstring(matrix_text.replace('[', '').replace(']', ''), sep=' ').reshape(6, 6)
            self.assertAlmostEqual(values[0, 3], -13.31)
            self.assertAlmostEqual(values[3, 0], -13.31)
            self.assertAlmostEqual(values[0, 0], 490.18)

    def test_elastic_fit_rejects_nonfinite_coefficients_and_constants(self):
        import numpy as np

        fit = np.linalg.lstsq(np.eye(3), [150., 50., 80.], rcond=None)
        for invalid in (np.nan, np.inf):
            with self.subTest(value=invalid):
                constants = fit[0].copy()
                constants[2] = invalid
                with self.assertRaisesRegex(RuntimeError, 'non-finite'):
                    _validate_gpaw_elastic_fit(constants, fit)
                raw_fit = (constants, *fit[1:])
                with self.assertRaisesRegex(RuntimeError, 'non-finite'):
                    _validate_gpaw_elastic_fit(fit[0], raw_fit)

    @patch('nanoworks.dftsolve._spacegroup_label', return_value='Fm-3m (No. 225)')
    def test_cubic_elastic_tensor_retains_three_equal_shear_constants(self, symmetry):
        import numpy as np

        tensor = reconstruct_full_tensor(np.array([150., 50., 80.]), object())
        np.testing.assert_array_equal(np.diag(tensor), [150., 150., 150., 80., 80., 80.])
        self.assertEqual(tensor[0, 1], 50.)
        np.testing.assert_array_equal(tensor, tensor.T)
        # Unequal C44 and (C11-C12)/2 must retain cubic anisotropy.
        for axis in (3, 4, 5):
            strain = np.zeros(6)
            strain[axis] = 0.01
            self.assertAlmostEqual((tensor @ strain)[axis], 0.8)

    @patch('nanoworks.dftsolve._spacegroup_label', return_value='P6_3/mmc (No. 194)')
    def test_hexagonal_elastic_tensor_uses_elastic_constant_order(self, symmetry):
        import numpy as np

        # Elastic returns C11, C33, C12, C13, C44.
        tensor = reconstruct_full_tensor(np.array([200., 300., 60., 40., 55.]), object())
        expected = np.array([
            [200., 60., 40., 0., 0., 0.],
            [60., 200., 40., 0., 0., 0.],
            [40., 40., 300., 0., 0., 0.],
            [0., 0., 0., 55., 0., 0.],
            [0., 0., 0., 0., 55., 0.],
            [0., 0., 0., 0., 0., 70.],
        ])
        np.testing.assert_array_equal(tensor, expected)

    @patch('nanoworks.dftsolve.check_symmetry')
    def test_spacegroup_label_uses_dataset_attributes(self, check):
        class AttributeDataset:
            international = 'Fd-3m'
            number = 227

            def __getitem__(self, key):
                raise AssertionError('Deprecated dataset dictionary access')

        check.return_value = AttributeDataset()
        atoms = Atoms('Si2', cell=[5, 5, 5], pbc=True)
        self.assertEqual(_spacegroup_label(atoms), 'Fd-3m (No. 227)')
        check.assert_called_once_with(atoms, symprec=1e-2, verbose=False)

    @patch('nanoworks.dftsolve.check_symmetry')
    def test_spacegroup_label_supports_legacy_dictionary(self, check):
        check.return_value = {'international': 'P1', 'number': 1}
        atoms = Atoms('Si', cell=[5, 5, 5], pbc=True)
        self.assertEqual(_spacegroup_label(atoms, symprec=1e-3), 'P1 (No. 1)')
        check.assert_called_once_with(atoms, symprec=1e-3, verbose=False)

    @patch('nanoworks.dftsolve.check_symmetry')
    def test_spacegroup_label_rejects_missing_dataset(self, check):
        check.return_value = None
        with self.assertRaisesRegex(RuntimeError, 'Spacegroup not found'):
            _spacegroup_label(Atoms('Si', cell=[5, 5, 5], pbc=True))

    def test_elastic_fit_rejects_missing_strain_direction(self):
        import numpy as np

        reference = Atoms('Si', cell=[5, 5, 5], pbc=True)
        xx = np.diag([1, 0, 0])
        yy = np.diag([0, 1, 0])
        systems = []
        for amplitude in [-0.01, 0.0, 0.01]:
            atoms = reference.copy()
            atoms.set_cell(reference.cell @ (np.eye(3) + amplitude * xx))
            systems.append(atoms)
        with self.assertRaisesRegex(RuntimeError, 'strain yy lacks'):
            _validate_elastic_strain_coverage(reference, systems, [xx, yy], ['xx', 'yy'])

    def test_elastic_fit_accepts_fallback_strain_amplitudes(self):
        import numpy as np

        reference = Atoms('Si', cell=[[5, 0, 0], [1, 5, 0], [0, 0, 5]], pbc=True)
        shear = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
        systems = []
        for amplitude in [-0.001, 0.005]:
            atoms = reference.copy()
            atoms.set_cell(reference.cell @ (np.eye(3) + amplitude * shear))
            systems.append(atoms)
        _validate_elastic_strain_coverage(reference, systems, [shear], ['xy'])

    def test_saved_gpaw_geometry_preserves_input_isotope_masses(self):
        saved = Atoms('Si2', cell=[5.4, 5.4, 5.4], pbc=True)
        supplied = Atoms('Si2', cell=[5.0, 5.0, 5.0], pbc=True,
                         masses=[29.0, 30.0])
        calculator = Mock()
        calculator.get_atoms.return_value = saved
        calculator.get_number_of_spins.return_value = 1
        result = _gpaw_saved_reference_atoms(calculator, False, supplied)
        self.assertIs(result, saved)
        self.assertEqual(result.cell.lengths().tolist(), [5.4, 5.4, 5.4])
        self.assertEqual(result.get_masses().tolist(), [29.0, 30.0])

    def test_saved_gpaw_geometry_rejects_element_order_mismatch(self):
        calculator = Mock()
        calculator.get_atoms.return_value = Atoms('SiO')
        with self.assertRaisesRegex(ValueError, 'element order differs'):
            _gpaw_saved_reference_atoms(calculator, False, Atoms('OSi'))

    def test_elastic_reference_uses_saved_geometry_and_converged_spin(self):
        saved = Atoms('Fe2', positions=[[0, 0, 0], [1.4, 1.4, 1.4]],
                      cell=[2.8, 2.8, 2.8], pbc=True)
        calculator = Mock()
        calculator.get_atoms.return_value = saved
        calculator.get_number_of_spins.return_value = 2
        calculator.get_magnetic_moments.return_value = [2.1, -2.1]
        result = _gpaw_saved_reference_atoms(calculator, True)
        self.assertIs(result, saved)
        self.assertEqual(result.cell.lengths().tolist(), [2.8, 2.8, 2.8])
        self.assertEqual(result.get_initial_magnetic_moments().tolist(), [2.1, -2.1])

    def test_elastic_reference_rejects_nonmagnetic_state_for_spin_run(self):
        calculator = Mock()
        calculator.get_number_of_spins.return_value = 1
        with self.assertRaisesRegex(ValueError, 'do not match Spin_calc'):
            _gpaw_saved_reference_atoms(calculator, True)

    def test_elastic_reference_rejects_magnetic_state_for_nonspin_run(self):
        calculator = Mock()
        calculator.get_number_of_spins.return_value = 2
        with self.assertRaisesRegex(ValueError, 'do not match Spin_calc'):
            _gpaw_saved_reference_atoms(calculator, False)

    def test_unconverged_gpaw_geometry_stops_workflow(self):
        optimizer = Mock()
        optimizer.run.return_value = False
        with self.assertRaisesRegex(RuntimeError, 'did not converge within 100 steps'):
            _run_gpaw_geometry_optimizer(optimizer, 0.05, 100)
        optimizer.run.assert_called_once_with(fmax=0.05, steps=100)

    def test_converged_gpaw_geometry_can_continue(self):
        optimizer = Mock()
        optimizer.run.return_value = True
        _run_gpaw_geometry_optimizer(optimizer, 0.05, 100)
        optimizer.run.assert_called_once_with(fmax=0.05, steps=100)

    def test_failed_elastic_cache_write_preserves_previous_trajectory(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'deformations.traj'
            path.write_bytes(b'previous trajectory')

            def fail(temporary, systems, **kwargs):
                Path(temporary).write_bytes(b'partial trajectory')
                raise OSError('simulated disk write failure')

            with patch('nanoworks.dftsolve.write', side_effect=fail):
                with self.assertRaisesRegex(OSError, 'disk write failure'):
                    _write_elastic_cache(path, [])
            self.assertEqual(path.read_bytes(), b'previous trajectory')
            self.assertEqual(list(Path(directory).iterdir()), [path])

    def test_elastic_cache_tracks_settings_and_rejects_legacy_records(self):
        from ase.calculators.singlepoint import SinglePointCalculator

        settings = {'cutoff': 400, 'kpoints': [4, 4, 4], 'ground_state': [100, 123]}
        signature = _elastic_cache_signature(settings)
        atoms = Atoms('Si', cell=[5, 5, 5], pbc=True)
        atoms.calc = SinglePointCalculator(
            atoms, energy=-5.0, stress=[1.0, 2.0, 3.0, 0.0, 0.0, 0.0],
        )
        self.assertFalse(_elastic_cache_matches([atoms], signature))
        atoms.info['nanoworks_elastic_signature'] = signature
        self.assertTrue(_elastic_cache_matches([atoms], signature))
        for key, value in [('cutoff', 500), ('kpoints', [6, 6, 6]), ('ground_state', [100, 124])]:
            with self.subTest(key=key):
                changed = _elastic_cache_signature(dict(settings, **{key: value}))
                self.assertFalse(_elastic_cache_matches([atoms], changed))
        self.assertFalse(_elastic_cache_matches([], signature))

    @patch('nanoworks.dftsolve.SinglePointCalculator')
    def test_elastic_results_reject_nonfinite_samples_before_releasing_calculator(self, snapshot):
        import numpy as np

        for field in ('energy', 'stress', 'forces'):
            for value in (np.nan, np.inf):
                with self.subTest(field=field, value=value):
                    energy = value if field == 'energy' else -5.0
                    stress = np.zeros((3, 3))
                    forces = np.zeros((1, 3))
                    if field == 'stress':
                        stress[0, 0] = value
                    if field == 'forces':
                        forces[0, 0] = value
                    calculator = object()
                    atoms = Mock(calc=calculator)
                    atoms.get_potential_energy.return_value = energy
                    atoms.get_forces.return_value = forces
                    with self.assertRaisesRegex(RuntimeError, 'non-finite'):
                        _freeze_elastic_calculator(atoms, stress)
                    self.assertIs(atoms.calc, calculator)
        snapshot.assert_not_called()

    def test_elastic_results_release_original_calculator(self):
        from ase.calculators.singlepoint import SinglePointCalculator

        atoms = Atoms('Si', cell=[5, 5, 5], pbc=True)
        original = SinglePointCalculator(
            atoms, energy=-5.0, forces=[[0.1, 0.2, 0.3]],
            stress=[1.0, 2.0, 3.0, 0.0, 0.0, 0.0],
        )
        atoms.calc = original
        stress = atoms.get_stress(voigt=False)
        _freeze_elastic_calculator(atoms, stress)
        self.assertIsNot(atoms.calc, original)
        self.assertEqual(atoms.get_potential_energy(), -5.0)
        self.assertEqual(atoms.get_forces().tolist(), [[0.1, 0.2, 0.3]])
        self.assertEqual(atoms.get_stress(voigt=False).tolist(), stress.tolist())

    @patch('ase.calculators.dftd3.DFTD3')
    def test_elastic_dispersion_wraps_calculator_and_preserves_xc(self, d3):
        calculator = object()
        corrected = _wrap_gpaw_dispersion(calculator, ' d3 ', 'PBE')
        self.assertIs(corrected, d3.return_value)
        d3.assert_called_once_with(dft=calculator, xc='PBE')

    @patch('ase.calculators.dftd3.DFTD3')
    def test_elastic_without_dispersion_retains_calculator(self, d3):
        calculator = object()
        self.assertIs(
            _wrap_gpaw_dispersion(calculator, 'None', 'PBE'),
            calculator,
        )
        d3.assert_not_called()


    def test_phonon_settings_rejected_before_calculation_configuration_completes(self):
        for engine in ('GPAW', 'QE'):
            with self.subTest(engine=engine), self.assertRaisesRegex(ValueError, 'Phonon_T_step'):
                DFTConfig(Engine=engine, Phonon_calc=True, Phonon_thermal_calc=True, Phonon_T_step=0)

    def test_phonon_preflight_reports_finite_displacement_size_and_mesh(self):
        config = DFTConfig(Engine='GPAW', Phonon_calc=True, Phonon_supercell=[2, 2, 1],
            Phonon_qpts_x=8, Phonon_qpts_y=8, Phonon_qpts_z=1,
            bulk_configuration=Atoms('Si2', cell=[5, 5, 5], pbc=True))
        report = check_dft_configuration(config, 'Si', check_executables=False, check_saved_state=False)
        self.assertEqual(report['phonon']['method'], 'finite-displacement')
        self.assertEqual(report['phonon']['supercell_atoms'], 8)
        self.assertEqual(report['phonon']['dos_mesh'], [8, 8, 1])
        self.assertEqual(json.loads(format_dft_preflight_json(report))['phonon'], report['phonon'])
        self.assertIn('8 atoms, 4 unit cells', format_dft_preflight_report(report))

    def test_finite_displacement_preflight_reports_custom_masses(self):
        for engine, hubbard in (('GPAW', None), ('QE', {'Ni-3d': 6})):
            with self.subTest(engine=engine):
                config = DFTConfig(Engine=engine, Phonon_calc=True, Hubbard_U=hubbard,
                    bulk_configuration=Atoms('Ni2', cell=[4, 4, 4], pbc=True, masses=[60, 62]))
                report = check_dft_configuration(config, 'Ni', check_executables=False, check_saved_state=False)
                self.assertEqual(report['phonon']['atomic_masses_amu'], [60, 62])
                self.assertEqual(report['phonon']['mass_source'], 'ASE explicit masses')
                self.assertIn('60 to 62 amu', format_dft_preflight_report(report))

    def test_invalid_phonon_masses_are_preflight_errors_before_engine_execution(self):
        for engine, hubbard in (('GPAW', None), ('QE', {'Ni-3d': 6})):
            with self.subTest(engine=engine):
                config = DFTConfig(Engine=engine, Phonon_calc=True, Hubbard_U=hubbard,
                    bulk_configuration=Atoms('Ni2', cell=[4, 4, 4], pbc=True))
                config.bulk_configuration.set_masses([0, 60])
                report = check_dft_configuration(config, 'Ni', check_executables=False, check_saved_state=False)
                self.assertFalse(report['ok'])
                check = next(item for item in report['checks'] if item['name'] == 'phonon-settings')
                self.assertIn('atomic masses', check['detail'])
                with patch('nanoworks.dftsolve.load_engine_module') as load:
                    with self.assertRaisesRegex(ValueError, 'atomic masses'):
                        DFTSolver('Ni', config)
                load.assert_not_called()

    def test_geometry_mass_validation_precedes_output_directory_creation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / 'phonon.py'
            path.write_text("Engine='QE'\nHubbard_U={'Ni-3d':6}\nPhonon_calc=True\n")
            atoms = Atoms('Ni', cell=[4, 4, 4], pbc=True, masses=[0])
            with patch('nanoworks.dftsolve.read', return_value=atoms):
                with self.assertRaisesRegex(ValueError, 'atomic masses'):
                    struct_from_file(path, 'Ni.cif', report_structure=False)
            self.assertFalse((Path(tmpdir) / 'Ni').exists())

    def test_auto_phonon_mass_validation_precedes_generated_outputs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            geometry = Path(tmpdir) / 'Ni.cif'
            geometry.write_text('geometry is supplied by the mocked reader')
            atoms = Atoms('Ni', cell=[4, 4, 4], pbc=True, masses=[0])
            with patch('nanoworks.dftsolve.read', return_value=atoms):
                with self.assertRaisesRegex(ValueError, 'atomic masses'):
                    struct_from_auto(geometry, report_structure=False,
                        overrides={'Engine': 'QE', 'Phonon_calc': True, 'Hubbard_U': {'Ni-3d': 6}})
            self.assertFalse((Path(tmpdir) / 'Ni').exists())

    def test_geometry_override_replaces_unused_invalid_input_masses(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / 'phonon.py'
            path.write_text("from ase import Atoms\nEngine='QE'\nHubbard_U={'Ni-3d':6}\n"
                "Phonon_calc=True\nbulk_configuration=Atoms('Ni',cell=[4,4,4],pbc=True,masses=[0])\n")
            atoms = Atoms('Ni', cell=[4, 4, 4], pbc=True, masses=[60])
            with patch('nanoworks.dftsolve.read', return_value=atoms):
                _, config = struct_from_file(path, 'Ni.cif', create_output=False, report_structure=False)
            self.assertEqual(config.bulk_configuration.get_masses().tolist(), [60])

    def test_phonon_preflight_blocks_parameters_mutated_after_configuration(self):
        config = DFTConfig(Engine='QE', Phonon_calc=True)
        config.Phonon_qpts_z = 2.5
        report = check_dft_configuration(config, 'Si', check_executables=False, check_saved_state=False)
        self.assertFalse(report['ok'])
        check = next(check for check in report['checks'] if check['name'] == 'phonon-settings')
        self.assertIn('Phonon_qpts_z', check['detail'])

    def test_native_dfpt_preflight_reports_qpoint_grid_without_force_atom_estimate(self):
        config = DFTConfig(Engine='QE', Phonon_calc=True, Phonon_supercell=[3, 3, 1])
        report = check_dft_configuration(config, 'Si', check_executables=False, check_saved_state=False)
        self.assertEqual(report['phonon']['dfpt_qpoint_grid'], [3, 3, 1])
        self.assertNotIn('supercell_atoms', report['phonon'])

    def test_force_resume_shell_skips_hits_runs_misses_and_aborts_invalid_plans(self):
        for check_status in (0, 1, 2, 3):
            with self.subTest(check_status=check_status):
                commands = guard_qe_force_commands(
                    {'cache_check_command': ['bash', '-c', f'exit {check_status}']},
                    ['echo force-scf', 'echo record-force'])
                result = subprocess.run(['bash', '-c', '\n'.join([
                    'set -euo pipefail', *commands, 'echo postprocess'])],
                    capture_output=True, text=True, check=False)
                self.assertEqual(result.returncode, check_status if check_status in (1, 2) else 0)
                self.assertEqual(result.stdout.splitlines(), {
                    0: ['postprocess'],
                    1: [],
                    2: [],
                    3: ['force-scf', 'record-force', 'postprocess'],
                }[check_status])

    def test_force_resume_shell_stops_before_recording_failed_scf(self):
        commands = guard_qe_force_commands(
            {'cache_check_command': ['bash', '-c', 'exit 3']},
            ['exit 7', 'echo record-force'])
        result = subprocess.run(['bash', '-c', '\n'.join([
            'set -euo pipefail', *commands, 'echo postprocess'])],
            capture_output=True, text=True, check=False)
        self.assertEqual(result.returncode, 7)
        self.assertEqual(result.stdout, '')

    def test_qe_hubbard_phonons_use_force_executable(self):
        config = DFTConfig(Engine='QE', Phonon_calc=True, Hubbard_U={'Ni-3d': 6.0},
                           DOS_calc=False, Band_calc=False, Density_calc=False)
        self.assertEqual(required_dft_executables(config), ('pw.x',))

    def test_qe_hubbard_phonon_dry_run_and_slurm_include_serial_postprocessor(self):
        try:
            import phonopy
        except ModuleNotFoundError:
            self.skipTest('phonopy is optional')
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            (root / 'Ni.upf').write_text(
                '<UPF><PP_HEADER element="Ni" z_valence="10.0"/>'
                '<PP_PSWFC><PP_CHI.1 label="3D"/></PP_PSWFC></UPF>', encoding='utf-8')
            config = DFTConfig(Engine='QE', Phonon_calc=True, Hubbard_U={'Ni-3d': 6.0},
                DOS_calc=False, Band_calc=False, Density_calc=False,
                Spin_calc=True, Magmom_per_atom=[2, -2], Pseudo_dir=str(root),
                Pseudopotentials={'Ni': 'Ni.upf'}, Phonon_supercell=[[2, 0, 0], [0, 1, 0], [0, 0, 1]],
                Phonon_path='GX', Phonon_npoints=5,
                bulk_configuration=Atoms('Ni2', cell=[4, 4, 4],
                    positions=[[0, 0, 0], [2, 2, 2]], pbc=True))
            plan = prepare_qe_dry_run(config, root / 'Ni', parallel_cores=4)
            force_jobs = [job for job in plan['jobs'] if job['id'].startswith('phonon-force-')]
            self.assertGreater(len(force_jobs), 1)
            self.assertTrue(all(job['executable'] == 'pw.x' for job in force_jobs))
            post = next(job for job in plan['jobs'] if job['id'] == 'phonon-postprocess')
            self.assertEqual(post['depends_on'], [job['id'] for job in force_jobs])
            self.assertIn('nanoworks.qe_phonon', post['command'])
            self.assertNotIn('ph.x', [job['executable'] for job in plan['jobs']])
            slurm = write_qe_slurm_script(plan)
            # Both decks verify each force immediately after its SCF; Python runs once.
            for script_path in (Path(plan['script_file']), slurm):
                script = script_path.read_text()
                python_lines = [line for line in script.splitlines() if 'nanoworks.qe_phonon' in line]
                self.assertTrue(all(not line.startswith('srun') for line in python_lines))
                self.assertEqual(sum('--begin' in line for line in python_lines), 1)
                self.assertEqual(sum('--record-force' in line for line in python_lines), len(force_jobs))
                self.assertEqual(sum('--check-force' in line for line in python_lines), len(force_jobs))
                self.assertIn('--begin', python_lines[0])
                self.assertNotIn('--record-force', python_lines[-1])
                for job in force_jobs:
                    force_line = next(line for line in script.splitlines()
                                      if job['input_file'] in line and 'pw.x' in line)
                    record_line = next(line for line in python_lines
                                       if '--record-force ' + job['id'] in line)
                    self.assertLess(script.index(force_line), script.index(record_line))
                    self.assertLess(script.index(record_line), script.index(python_lines[-1]))

    def test_phonon_atom_conversion_preserves_antiferromagnetic_moments(self):
        try:
            from phonopy import Phonopy
        except ModuleNotFoundError:
            self.skipTest('phonopy is optional')
        import numpy as np
        # Use the body-centred AFM fixture also used by the postprocess tests.
        # The former (1/3, 1/3, 1/3) basis triggers a magnetic UNI matching
        # failure in some spglib versions, unrelated to atom conversion.
        atoms = Atoms('Ni2', scaled_positions=[[0, 0, 0], [.5, .5, .5]],
                      cell=[3, 3, 3], pbc=True, magmoms=[2, -2])
        unitcell = convert_atoms_to_phonopy(atoms)
        np.testing.assert_array_equal(unitcell.magnetic_moments, [2, -2])
        phonon = Phonopy(unitcell, [[2, 0, 0], [0, 1, 0], [0, 0, 1]])
        phonon.generate_displacements(distance=0.01)
        self.assertTrue(phonon.supercells_with_displacements)
        for supercell in phonon.supercells_with_displacements:
            restored = convert_atoms_to_ase(supercell)
            self.assertEqual(sorted(restored.get_initial_magnetic_moments()), [-2, -2, 2, 2])
            np.testing.assert_array_equal(restored.get_initial_magnetic_moments(),
                                          supercell.magnetic_moments)
            np.testing.assert_allclose(restored.positions, supercell.positions)

    def test_phonon_atom_roundtrip_preserves_arbitrary_afm_basis(self):
        try:
            from phonopy.structure.atoms import PhonopyAtoms
        except ModuleNotFoundError:
            self.skipTest('phonopy is optional')
        import numpy as np
        # Conversion itself must preserve an arbitrary basis without invoking
        # magnetic space-group discovery or hiding symmetry-search failures.
        atoms = Atoms('Ni2', positions=[[0, 0, 0], [1, 1, 1]],
                      cell=[3, 3, 3], pbc=True, magmoms=[2, -2], masses=[60, 62])
        unitcell = convert_atoms_to_phonopy(atoms)
        self.assertIsInstance(unitcell, PhonopyAtoms)
        np.testing.assert_array_equal(unitcell.masses, [60, 62])
        np.testing.assert_array_equal(unitcell.magnetic_moments, [2, -2])
        restored = convert_atoms_to_ase(unitcell)
        self.assertEqual(restored.get_chemical_symbols(), atoms.get_chemical_symbols())
        np.testing.assert_allclose(restored.positions, atoms.positions)
        np.testing.assert_allclose(restored.cell, atoms.cell)
        np.testing.assert_array_equal(restored.get_initial_magnetic_moments(), [2, -2])
        np.testing.assert_array_equal(restored.get_masses(), [60, 62])
        np.testing.assert_array_equal(convert_atoms_to_ase(atoms).get_masses(), [60, 62])

    def test_force_cache_can_be_explicitly_invalidated(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'sample')
            path = Path(tmpdir) / 'forces.npy'
            np.save(path, [[99, 99, 99]])
            solver.run_gpaw = Mock(return_value=np.array([[1., 2., 3.]]))
            result = solver.load_or_compute_force(path, object(), object(), reuse_cache=False)
            np.testing.assert_array_equal(result, [[1, 2, 3]])
            solver.run_gpaw.assert_called_once()
            np.testing.assert_array_equal(np.load(path), result)

    def test_partial_gpaw_phonon_run_resumes_only_missing_displacements(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'Ni')
            atoms = Atoms('Ni2')
            first, second = Path(tmpdir) / 'force-0.npy', Path(tmpdir) / 'force-1.npy'
            expected = np.array([[.1, 0, 0], [-.1, 0, 0]])
            solver.run_gpaw = Mock(side_effect=[expected, RuntimeError('interrupted SCF')])
            solver.load_or_compute_force(first, object(), atoms, cache_signature='displacement-0')
            with self.assertRaisesRegex(RuntimeError, 'interrupted SCF'):
                solver.load_or_compute_force(second, object(), atoms, cache_signature='displacement-1')
            solver.run_gpaw = Mock(return_value=expected * 2)
            # Global completion is still false, but individual provenance is sufficient.
            reused = solver.load_or_compute_force(first, object(), atoms,
                reuse_cache=False, cache_signature='displacement-0')
            solver.run_gpaw.assert_not_called()
            calculated = solver.load_or_compute_force(second, object(), atoms,
                reuse_cache=False, cache_signature='displacement-1')
            solver.run_gpaw.assert_called_once()
            np.testing.assert_array_equal(reused, expected)
            np.testing.assert_array_equal(calculated, expected * 2)

    def test_altered_gpaw_force_record_recomputes_only_that_displacement(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'Ni')
            atoms = Atoms('Ni2')
            path = Path(tmpdir) / 'force.npy'
            solver.run_gpaw = Mock(return_value=np.zeros((2, 3)))
            solver.load_or_compute_force(path, object(), atoms, cache_signature='settings-A')
            np.save(path, np.ones((2, 3)))
            solver.run_gpaw.reset_mock()
            result = solver.load_or_compute_force(path, object(), atoms, cache_signature='settings-A')
            solver.run_gpaw.assert_called_once()
            np.testing.assert_array_equal(result, np.zeros((2, 3)))

    def test_cli_overrides_parse_literals_and_last_value_wins(self):
        result = parse_dft_overrides([
            'Wavefunction_cutoff=450', 'Wavefunction_cutoff=600',
            'DOS_calc=True', 'Ground_gamma=None', 'Band_path=GXM',
            "Projections=[{'atoms': [0], 'orbital': 'p', 'j': 1.5}]",
        ], engine='qe')
        self.assertEqual(result['Engine'], 'QE')
        self.assertEqual(result['Wavefunction_cutoff'], 600)
        self.assertIs(result['DOS_calc'], True)
        self.assertIsNone(result['Ground_gamma'])
        self.assertEqual(result['Band_path'], 'GXM')
        self.assertEqual(result['Projections'][0]['j'], 1.5)

    def test_cli_overrides_reject_unknown_code_and_engine_conflict(self):
        for expression in (
            'Missing_keyword=1', 'DOS_calc', 'DOS_calc=false',
            "DOS_calc='False'", 'Ground_gamma=1',
            "Band_path=__import__('os').getcwd()", 'Wavefunction_cutoff=1e999',
        ):
            with self.subTest(expression=expression):
                with self.assertRaises(ValueError):
                    parse_dft_overrides([expression])
        with self.assertRaisesRegex(ValueError, 'conflicts'):
            parse_dft_overrides(['Engine=GPAW'], engine='QE')
        self.assertEqual(parse_dft_overrides(['Engine=qe'], engine='QE'), {'Engine': 'QE'})

    def test_cli_engine_override_precedes_defaults_and_validation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / 'cli_engine_override_input.py'
            source = "Engine = 'unsupported'\nGround_calc = True\n"
            path.write_text(source, encoding='utf-8')
            _, config = struct_from_file(
                path, None, create_output=False, report_structure=False,
                overrides=parse_dft_overrides(['Wavefunction_cutoff=600'], 'QE'),
            )
            self.assertEqual(config.Engine, 'QE')
            self.assertEqual(config.XC_calc, 'PBE')
            self.assertEqual(config.Opt_calc_type, 'RPA')
            self.assertEqual(config.Wavefunction_cutoff, 600)
            self.assertEqual(path.read_text(), source)
            self.assertFalse((Path(tmpdir) / 'results').exists())

    def test_auto_overrides_are_validated_and_preserved_in_generated_input(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            geometry = Path(tmpdir) / 'cli_auto_si.cif'
            write(geometry, Atoms('Si', positions=[[0, 0, 0]], cell=[5, 5, 5], pbc=True))
            struct, config = struct_from_auto(
                geometry, report_structure=False,
                overrides=parse_dft_overrides(['DOS_calc=False', 'Wavefunction_cutoff=650'], 'QE'),
            )
            self.assertEqual(config.Engine, 'QE')
            self.assertFalse(config.DOS_calc)
            self.assertEqual(config.Wavefunction_cutoff, 650)
            text = Path(struct + '-CONFIG-NANOWORKS-Input-Auto.py').read_text()
            ast.parse(text)
            self.assertIn("Engine = 'QE'", text)
            self.assertIn('DOS_calc = False', text)
            self.assertIn('Wavefunction_cutoff = 650', text)

    def test_auto_reports_selected_kpoint_settings_after_overrides(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            geometry = Path(tmpdir) / 'si.cif'
            write(geometry, Atoms('Si', positions=[[0, 0, 0]],
                                  cell=[5, 5, 5], pbc=True))
            for overrides, expected in (
                ({'Ground_kpts_x': 2, 'Ground_kpts_y': 3,
                  'Ground_kpts_z': 4}, 'Ground k-point mesh: [2, 3, 4]'),
                ({'Ground_kpts_density': 2.5},
                 'Ground k-point density: 2.5 (overrides the explicit mesh)'),
            ):
                with self.subTest(overrides=overrides), patch(
                    'nanoworks.dftsolve.parprint'
                ) as output:
                    struct_from_auto(geometry, write_output=False,
                                     overrides=overrides)
                    lines = [call.args[0] for call in output.call_args_list]
                    self.assertIn(expected, lines)
                    self.assertFalse(any('K-points set to' in line for line in lines))
            self.assertEqual(list(Path(tmpdir).iterdir()), [geometry])

    def test_cli_override_metadata_in_preflight_json(self):
        config = DFTConfig(Ground_calc=True)
        config._cli_overrides = {'Ground_calc': True, 'Engine': 'GPAW'}
        report = check_dft_configuration(
            config, 'unused', check_executables=False, check_saved_state=False,
        )
        self.assertEqual(json.loads(format_dft_preflight_json(report))['overrides'], config._cli_overrides)

    def test_main_passes_cli_overrides_to_input_loader(self):
        config = DFTConfig(Engine='QE', Ground_calc=True)
        report = {'ok': True, 'engine': 'QE', 'stages': ['ground'], 'checks': [], 'errors': []}
        with (
            patch.object(sys, 'argv', ['dftsolve', '-i', 'input.py', '-E', 'QE', '-s', 'DOS_calc=True', '--check', '--json']),
            patch('nanoworks.dftsolve.struct_from_file', return_value=('unused', config)) as loader,
            patch('nanoworks.dftsolve.check_dft_configuration', return_value=report),
            patch('nanoworks.dftsolve.parprint'),
        ):
            self.assertEqual(main(), 0)
        self.assertEqual(loader.call_args.kwargs['overrides'], {'Engine': 'QE', 'DOS_calc': True})

    def test_main_plots_saved_optics_without_input_or_engine(self):
        with (
            patch.object(sys, 'argv', ['dftsolve', '--plot', 'summary.json']),
            patch('nanoworks.dftsolve.REQUESTED_PARALLEL', None),
            patch('nanoworks.result_plotting.plot_saved_result', return_value={
                'figure_files': {'x': ['one.png']}, 'output_directory': 'figures'}) as plot,
            patch('nanoworks.dftsolve.struct_from_file') as loader,
            patch('nanoworks.dftsolve.load_engine_module') as engine,
            patch('nanoworks.dftsolve.parprint'),
        ):
            self.assertEqual(main(), 0)
        plot.assert_called_once_with('summary.json')
        loader.assert_not_called()
        engine.assert_not_called()

    def test_offline_plot_cli_rejects_conflicting_calculation_options(self):
        for extra in (['-i', 'input.py'], ['--check'], ['-s', 'DOS_calc=True'],
                      ['--scheduler', 'slurm'], ['-p', '2'], ['--slurm-module', 'qe']):
            with (
                self.subTest(extra=extra),
                patch.object(sys, 'argv', ['dftsolve', '--plot', 'summary.json', *extra]),
                patch('nanoworks.dftsolve.REQUESTED_PARALLEL', None),
                patch('nanoworks.result_plotting.plot_saved_result') as plot,
                patch('nanoworks.dftsolve.parprint'),
            ):
                self.assertEqual(main(), 2)
            plot.assert_not_called()

    def test_offline_plot_cli_returns_error_for_invalid_results(self):
        with (
            patch.object(sys, 'argv', ['dftsolve', '--plot', 'summary.json']),
            patch('nanoworks.dftsolve.REQUESTED_PARALLEL', None),
            patch('nanoworks.result_plotting.plot_saved_result', side_effect=ValueError('table content differs')),
            patch('nanoworks.dftsolve.parprint') as output,
        ):
            self.assertEqual(main(), 2)
        self.assertIn('table content differs', output.call_args.args[0])

    def test_invalid_override_check_json_stays_machine_readable(self):
        with (
            patch.object(sys, 'argv', ['dftsolve', '-s', 'DOS_calc=false', '--check', '--json']),
            patch('nanoworks.dftsolve.parprint') as output,
            patch('nanoworks.dftsolve.struct_from_file') as loader,
        ):
            self.assertEqual(main(), 2)
        loader.assert_not_called()
        payload = json.loads(output.call_args.args[0])
        self.assertFalse(payload['ok'])
        self.assertEqual(payload['errors'][0]['name'], 'configuration')

    def test_check_json_reports_input_file_errors(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            malformed = root / 'malformed.py'
            malformed.write_text('Ground_calc = (\n', encoding='utf-8')
            missing_import = root / 'missing_import.py'
            missing_import.write_text('import _nanoworks_nonexistent_test_module\n',
                                      encoding='utf-8')
            for args, diagnostic in (
                ([], 'input file'),
                (['-a'], 'geometry file'),
                (['-i', str(root / 'absent.py')], 'absent.py'),
                (['-i', str(malformed)], 'malformed.py'),
                (['-i', str(missing_import)], '_nanoworks_nonexistent_test_module'),
            ):
                with (
                    self.subTest(args=args),
                    patch.object(sys, 'argv', ['dftsolve', '--check', '--json', *args]),
                    patch.object(sys, 'path', sys.path[:]),
                    patch('nanoworks.dftsolve.parprint') as output,
                    patch('nanoworks.dftsolve.check_dft_configuration') as preflight,
                    patch('nanoworks.dftsolve.run_calculation_stages') as run,
                ):
                    self.assertEqual(main(), 2)
                    output.assert_called_once()
                    payload = json.loads(output.call_args.args[0])
                    self.assertFalse(payload['ok'])
                    self.assertEqual(payload['schema_version'], 1)
                    self.assertEqual(payload['errors'][0]['name'], 'configuration')
                    self.assertIn(diagnostic, payload['errors'][0]['detail'])
                    preflight.assert_not_called()
                    run.assert_not_called()
            self.assertEqual(set(root.iterdir()), {malformed, missing_import})

    def test_gpaw_child_command_preserves_override_and_energy_arguments(self):
        arguments = ['-i', 'input.py', '-E', 'GPAW', '-s', 'DOS_calc=True', '-e']
        command = build_gpaw_process_command(None, arguments)
        self.assertEqual(command[-len(arguments):], arguments)

    def test_import_does_not_suppress_runtime_warnings(self):
        completed = subprocess.run(
            [
                sys.executable,
                '-c',
                (
                    'import warnings; '
                    'warnings.resetwarnings(); '
                    'import nanoworks.dftsolve; '
                    "warnings.warn('visible warning', RuntimeWarning)"
                ),
            ],
            capture_output=True,
            check=False,
            text=True,
        )

        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn('RuntimeWarning: visible warning', completed.stderr)

    def test_input_rejects_unknown_or_removed_keywords(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_file = Path(tmpdir) / 'invalid_input.py'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Ground_convergence = {'energy': 1e-8}\n",
                encoding='utf-8',
            )

            with self.assertRaisesRegex(
                ValueError,
                'Unknown dftsolve keyword.*Ground_convergence',
            ):
                struct_from_file(
                    input_file,
                    None,
                    create_output=False,
                    report_structure=False,
                )

    def test_input_rejects_removed_occupation_dictionary(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_file = Path(tmpdir) / 'invalid_input.py'
            input_file.write_text(
                "Occupation = {'name': 'fermi-dirac', 'width': 0.05}\n",
                encoding='utf-8',
            )

            with self.assertRaisesRegex(
                ValueError,
                'Unknown dftsolve keyword.*Occupation',
            ):
                struct_from_file(
                    input_file,
                    None,
                    create_output=False,
                    report_structure=False,
                )

    def test_input_rejects_removed_setup_params_keyword(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_file = Path(tmpdir) / 'invalid_input.py'
            input_file.write_text(
                "Setup_params = {'O': ':p,7.0'}\n",
                encoding='utf-8',
            )

            with self.assertRaisesRegex(
                ValueError,
                'Unknown dftsolve keyword.*Setup_params',
            ):
                struct_from_file(
                    input_file,
                    None,
                    create_output=False,
                    report_structure=False,
                )

    def test_input_rejects_removed_cut_off_energy_keyword(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_file = Path(tmpdir) / 'invalid_input.py'
            input_file.write_text(
                "Cut_off_energy = 500\n",
                encoding='utf-8',
            )

            with self.assertRaisesRegex(
                ValueError,
                'Unknown dftsolve keyword.*Cut_off_energy',
            ):
                struct_from_file(
                    input_file,
                    None,
                    create_output=False,
                    report_structure=False,
                )

    def test_config_normalizes_portable_cutoff_settings(self):
        self.assertIsNone(DFTConfig(Engine='QE').Density_cutoff_ratio)
        self.assertEqual(DFTConfig(Engine='GPAW').Density_cutoff_ratio, 4.0)
        config = DFTConfig(
            Wavefunction_cutoff='500',
            Density_cutoff_ratio='8',
        )

        self.assertEqual(config.Wavefunction_cutoff, 500.0)
        self.assertEqual(config.Density_cutoff_ratio, 8.0)

        with self.assertRaisesRegex(
            ValueError,
            'Density_cutoff_ratio',
        ):
            DFTConfig(Density_cutoff_ratio=0.5)

    def test_config_normalizes_elastic_dimensionality_settings(self):
        config = DFTConfig(
            Elastic_dimensionality='2d',
            Elastic_normal_axis='Z',
        )

        self.assertEqual(config.Elastic_dimensionality, '2D')
        self.assertEqual(config.Elastic_normal_axis, 'z')

        with self.assertRaisesRegex(ValueError, 'Elastic_dimensionality'):
            DFTConfig(Elastic_dimensionality='slab')

        with self.assertRaisesRegex(ValueError, 'Elastic_normal_axis'):
            DFTConfig(Elastic_normal_axis='c')

    def test_config_normalizes_and_validates_electrostatic_settings(self):
        config = DFTConfig(
            Engine='QE',
            Electrostatic_boundary='2D',
            Electrostatic_normal_axis='Z',
        )

        self.assertEqual(config.Electrostatic_boundary, 'isolated-2d')
        self.assertEqual(config.Electrostatic_normal_axis, 'z')
        self.assertFalse(config.Dipole_correction)

        with self.assertRaisesRegex(NotImplementedError, 'supports only'):
            DFTConfig(
                Engine='QE',
                Electrostatic_boundary='isolated-2d',
                Electrostatic_normal_axis='x',
            )

        with self.assertRaisesRegex(NotImplementedError, 'GPAW backend'):
            DFTConfig(
                Engine='GPAW',
                Electrostatic_boundary='isolated-2d',
            )

    def test_config_normalizes_portable_hybrid_settings(self):
        config = DFTConfig(
            Engine='QE',
            XC_calc='HSE-06',
            XC_exx_fraction='0.30',
            XC_omega='0.12',
        )

        self.assertEqual(config.XC_calc, 'HSE06')
        self.assertEqual(config.XC_exx_fraction, 0.30)
        self.assertEqual(config.XC_omega, 0.12)

        with self.assertRaisesRegex(
            NotImplementedError,
            'QE does not support hybrid functional B3LYP',
        ):
            DFTConfig(Engine='QE', XC_calc='B3LYP')

        with self.assertRaisesRegex(ValueError, 'screened HSE'):
            DFTConfig(
                Engine='GPAW',
                XC_calc='PBE0',
                XC_omega=0.11,
            )

    def test_config_validates_hybrid_stage_capabilities(self):
        qe = DFTConfig(
            Engine='QE',
            XC_calc='HSE06',
            DOS_calc=True,
            Band_calc=True,
            Density_calc=True,
        )
        self.assertTrue(qe.DOS_calc)

        gpaw = DFTConfig(
            Engine='GPAW',
            XC_calc='PBE0',
            Geo_optim=True,
            Elastic_calc=True,
            Optical_calc=True,
        )
        self.assertTrue(gpaw.Geo_optim)

        invalid = (
            (
                {
                    'Engine': 'QE',
                    'XC_calc': 'HSE06',
                    'Geo_optim': True,
                },
                'geometry',
            ),
            (
                {
                    'Engine': 'QE',
                    'XC_calc': 'HSE06',
                    'Elastic_calc': True,
                },
                'elastic',
            ),
            (
                {
                    'Engine': 'QE',
                    'XC_calc': 'HSE06',
                    'Phonon_calc': True,
                },
                'phonon',
            ),
            (
                {
                    'Engine': 'QE',
                    'XC_calc': 'HSE06',
                    'Optical_calc': True,
                },
                'optical',
            ),
            (
                {
                    'Engine': 'GPAW',
                    'XC_calc': 'HSE06',
                    'Geo_optim': True,
                    'Relax_cell': [True, True, True, False, False, False],
                },
                'cell-relaxation',
            ),
            (
                {
                    'Engine': 'GPAW',
                    'XC_calc': 'HSE06',
                    'Phonon_calc': True,
                },
                'phonon',
            ),
        )
        for settings, stage in invalid:
            with self.subTest(settings=settings):
                with self.assertRaisesRegex(NotImplementedError, stage):
                    DFTConfig(**settings)

    def test_gpaw_hybrid_bands_fail_during_configuration(self):
        for xc in ('HSE-06', 'HSE03', 'PBE0', 'B3LYP', 'EXX',
                   {'name': 'HSE06', 'backend': 'pw'}):
            for ground in (False, True):
                with self.subTest(xc=xc, ground=ground):
                    with self.assertRaisesRegex(NotImplementedError, 'Band_calc=False'):
                        DFTConfig(Engine='GPAW', XC_calc=xc,
                                  Ground_calc=ground, Band_calc=True)
        config = DFTConfig(Engine='GPAW', XC_calc='HSE06',
                           DOS_calc=True, Density_calc=True, Band_calc=False)
        self.assertTrue(config.DOS_calc)
        self.assertTrue(config.Density_calc)
        # Also catch requests altered after configuration in --check.
        config.Band_calc = True
        with patch('nanoworks.dftsolve.load_engine_module', return_value=Mock()):
            report = check_dft_configuration(
                config, 'Si', check_executables=False, check_saved_state=False)
        self.assertFalse(report['ok'])
        self.assertTrue(any(item['name'] == 'hybrid-band'
                            for item in report['checks']))

    def test_config_validates_exx_kpoint_density_capability(self):
        config = DFTConfig(
            Engine='QE',
            XC_calc='HSE06',
            EXX_kpoint_density='2.5',
        )

        self.assertEqual(config.EXX_kpoint_density, 2.5)

        with self.assertRaisesRegex(ValueError, 'requires XC_calc'):
            DFTConfig(
                Engine='QE',
                XC_calc='PBE',
                EXX_kpoint_density=2.5,
            )

        with self.assertRaisesRegex(
            NotImplementedError,
            'QE backend only',
        ):
            DFTConfig(
                Engine='GPAW',
                XC_calc='HSE06',
                EXX_kpoint_density=2.5,
            )

    def test_config_validates_exx_cutoff_capability(self):
        config = DFTConfig(
            Engine='QE',
            XC_calc='HSE06',
            Wavefunction_cutoff=400,
            EXX_cutoff='800',
        )

        self.assertEqual(config.EXX_cutoff, 800.0)

        with self.assertRaisesRegex(
            ValueError,
            'greater than Wavefunction_cutoff',
        ):
            DFTConfig(
                Engine='QE',
                XC_calc='HSE06',
                Wavefunction_cutoff=400,
                EXX_cutoff=400,
            )

        with self.assertRaisesRegex(
            NotImplementedError,
            'QE backend only',
        ):
            DFTConfig(
                Engine='GPAW',
                XC_calc='HSE06',
                Wavefunction_cutoff=400,
                EXX_cutoff=800,
            )

    def test_config_normalizes_portable_hubbard_u(self):
        config = DFTConfig(
            Hubbard_U={
                ' O-02p ': '7',
                'Zn-3d': 10,
            },
        )

        self.assertEqual(
            config.Hubbard_U,
            {
                'O-2p': 7.0,
                'Zn-3d': 10.0,
            },
        )

    def test_config_rejects_implicit_hubbard_orbital(self):
        with self.assertRaisesRegex(ValueError, 'explicit'):
            DFTConfig(Hubbard_U={'O-p': 7.0})

    def test_config_normalizes_portable_occupation_settings(self):
        config = DFTConfig(
            Occupation_scheme='cold',
            Smearing_width=0.2,
        )

        self.assertEqual(
            config.Occupation_scheme,
            'marzari-vanderbilt',
        )
        self.assertEqual(config.Smearing_width, 0.2)

        fixed = DFTConfig(
            Occupation_scheme='fixed',
            Smearing_width=0.5,
        )
        self.assertEqual(fixed.Occupation_scheme, 'fixed')
        self.assertIsNone(fixed.Smearing_width)

    def test_gpaw_soc_dos_rejects_tetrahedron_integration(self):
        with self.assertRaisesRegex(
            ValueError,
            'GPAW SOC DOS.*smearing',
        ):
            DFTConfig(
                Engine='GPAW',
                DOS_calc=True,
                SOC_calc=True,
                DOS_integration='tetrahedron',
            )

    def test_required_qe_executables_follow_selected_stages(self):
        config = DFTConfig(
            Engine='QE',
            Ground_calc=True,
            Elastic_calc=True,
            DOS_calc=True,
            Band_calc=True,
            Projections=[{'atoms': [0], 'orbital': None}],
            Density_calc=True,
            Phonon_calc=True,
            Optical_calc=True,
        )

        self.assertEqual(
            set(required_dft_executables(config)),
            {
                'bands.x',
                'dos.x',
                'epsilon.x',
                'matdyn.x',
                'ph.x',
                'pp.x',
                'projwfc.x',
                'pw.x',
                'q2r.x',
                'thermo_pw.x',
            },
        )

    def test_qe_soc_dos_requires_projwfc(self):
        config = DFTConfig(
            Engine='QE',
            Ground_calc=True,
            DOS_calc=True,
            SOC_calc=True,
        )

        self.assertEqual(
            set(required_dft_executables(config)),
            {'dos.x', 'projwfc.x', 'pw.x'},
        )
        self.assertEqual(config.Pseudo_relativistic, 'full')

    def test_qe_preflight_accepts_complete_optical_workflow(self):
        config = DFTConfig(
            Engine='QE',
            Ground_calc=True,
            Optical_calc=True,
            vdW_calc='D3',
            Pseudo_relativistic='FULL',
            bulk_configuration=Atoms(
                'Si2',
                cell=[5.4, 5.4, 5.4],
                pbc=True,
            ),
        )

        with (
            patch('nanoworks.pseudos.read_upf_z_valence', return_value=4.),
            patch(
                'nanoworks.dftsolve.shutil.which',
                side_effect=lambda name: f'/usr/bin/{name}',
            ),
            patch(
                'nanoworks.dftsolve.get_qe_pseudo_dir',
                return_value=Path('/pseudos'),
            ) as pseudo_dir,
            patch(
                'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                return_value={
                    'Si': 'Si.upf',
                },
            ) as pseudo_resolver,
        ):
            report = check_dft_configuration(
                config,
                struct='silicon',
                parallel_cores=2,
            )

        self.assertTrue(
            report['ok']
        )
        self.assertEqual(
            report['errors'],
            [],
        )
        pseudo_dir.assert_called_once_with(
            family='pseudodojo',
            xc='pbe',
            relativistic='full',
            accuracy='standard',
        )
        pseudo_resolver.assert_called_once_with(
            config.bulk_configuration,
            family='pseudodojo',
            xc='pbe',
            relativistic='full',
            accuracy='standard',
        )
        self.assertIn(
            '[OK] executable:epsilon.x: /usr/bin/epsilon.x',
            format_dft_preflight_report(report),
        )

    def test_qe_preflight_reports_inherited_sampling_and_invalid_mesh(self):
        config = DFTConfig(
            Engine='QE', Ground_calc=True, DOS_calc=True,
            bulk_configuration=Atoms('Si', cell=[5, 5, 5], pbc=True),
            Ground_kpts_x=3, Ground_kpts_y=4, Ground_kpts_z=5,
            DOS_kpts_z=1,
        )
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   return_value=(Path('/pseudos'), {'Si': 'Si.upf'})):
            report = check_dft_configuration(config, 'unused',
                check_executables=False, check_saved_state=False)
            checks = {item['name']: item for item in report['checks']}
            self.assertIn('3 x 4 x 5', checks['kpoints:ground']['detail'])
            self.assertIn('3 x 4 x 1', checks['kpoints:dos']['detail'])
            config.DOS_kpts_z = 1.5
            report = check_dft_configuration(config, 'unused',
                check_executables=False, check_saved_state=False)
            self.assertFalse(report['ok'])
            self.assertTrue(any(item['name'] == 'kpoints:dos'
                                for item in report['errors']))

    def test_qe_preflight_reports_missing_executable(self):
        config = DFTConfig(
            Engine='QE',
            Ground_calc=True,
            Optical_calc=True,
            bulk_configuration=Atoms(
                'Si2',
                cell=[5.4, 5.4, 5.4],
                pbc=True,
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.shutil.which',
                side_effect=lambda name: (
                    None
                    if name == 'epsilon.x'
                    else f'/usr/bin/{name}'
                ),
            ),
            patch(
                'nanoworks.dftsolve.get_qe_pseudo_dir',
                return_value=Path('/pseudos'),
            ),
            patch(
                'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                return_value={
                    'Si': 'Si.upf',
                },
            ),
        ):
            report = check_dft_configuration(
                config,
                struct='silicon',
            )

        self.assertFalse(
            report['ok']
        )
        self.assertIn(
            'epsilon.x was not found in PATH.',
            [
                error['detail']
                for error in report['errors']
            ],
        )

        payload = json.loads(
            format_dft_preflight_json(report)
        )
        self.assertEqual(
            payload['schema_version'],
            1,
        )
        self.assertFalse(
            payload['ok']
        )
        self.assertEqual(
            payload['error_count'],
            len(payload['errors']),
        )
        self.assertIsInstance(
            payload['stages'],
            list,
        )

    def test_qe_preflight_requires_thermo_pw_for_elastic_stage(self):
        config = DFTConfig(
            Engine='QE',
            Ground_calc=True,
            Elastic_calc=True,
            bulk_configuration=Atoms(
                'Si2',
                cell=[5.4, 5.4, 5.4],
                pbc=True,
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.shutil.which',
                side_effect=lambda name: f'/usr/bin/{name}',
            ),
            patch(
                'nanoworks.dftsolve.get_qe_pseudo_dir',
                return_value=Path('/pseudos'),
            ),
            patch(
                'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                return_value={
                    'Si': 'Si.upf',
                },
            ),
        ):
            report = check_dft_configuration(
                config,
                struct='silicon',
            )

        self.assertTrue(report['ok'])
        self.assertIn(
            'executable:thermo_pw.x',
            [check['name'] for check in report['checks']],
        )

    def test_qe_preflight_requires_saved_state_when_ground_is_skipped(self):
        config = DFTConfig(
            Engine='QE',
            Ground_calc=False,
            Density_calc=True,
            bulk_configuration=Atoms(
                'Si2',
                cell=[5.4, 5.4, 5.4],
                pbc=True,
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.shutil.which',
                return_value='/usr/bin/pp.x',
            ),
            patch(
                'nanoworks.engine.qe.has_qe_state',
                return_value=False,
            ),
        ):
            report = check_dft_configuration(
                config,
                struct='silicon',
            )

        self.assertFalse(
            report['ok']
        )
        self.assertIn(
            'ground-state',
            [
                error['name']
                for error in report['errors']
            ],
        )

    def test_qe_preflight_rejects_non_soc_state_for_soc_postprocessing(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            struct = Path(tmpdir) / 'tungsten'
            save_dir = Path(
                str(struct) + '-GROUND-QE-Result-State'
            ) / 'nanoworks.save'
            save_dir.mkdir(parents=True)
            (save_dir / 'data-file-schema.xml').write_text(
                '<espresso><spin>'
                '<noncolin>false</noncolin>'
                '<spinorbit>false</spinorbit>'
                '</spin></espresso>',
                encoding='utf-8',
            )
            config = DFTConfig(
                Engine='QE',
                Ground_calc=False,
                DOS_calc=True,
                SOC_calc=True,
                bulk_configuration=Atoms(
                    'W',
                    cell=[3.16, 3.16, 3.16],
                    pbc=True,
                ),
            )

            with (
                patch(
                    'nanoworks.dftsolve.shutil.which',
                    return_value='/usr/bin/qe',
                ),
                patch(
                    'nanoworks.dftsolve.get_qe_pseudo_dir',
                    return_value=Path('/pseudos/full'),
                ),
                patch(
                    'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                    return_value={'W': 'W.upf'},
                ),
            ):
                report = check_dft_configuration(
                    config,
                    struct=struct,
                )

        self.assertFalse(report['ok'])
        self.assertIn(
            'ground-state-spin-mode',
            [error['name'] for error in report['errors']],
        )

    def test_check_cli_does_not_create_output_or_run_calculations(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir = Path(tmpdir)
            input_file = tmpdir / 'preflight_input.py'
            geometry_file = tmpdir / 'silicon.cif'
            output_dir = tmpdir / 'check-results'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Ground_calc = True\n"
                "Outdirname = 'check-results'\n",
                encoding='utf-8',
            )
            write(
                geometry_file,
                Atoms(
                    'Si2',
                    scaled_positions=[
                        (0.0, 0.0, 0.0),
                        (0.25, 0.25, 0.25),
                    ],
                    cell=[5.4, 5.4, 5.4],
                    pbc=True,
                ),
            )
            report = {
                'ok': True,
                'engine': 'QE',
                'stages': ('ground',),
                'checks': [],
                'errors': [],
            }

            with (
                patch.object(
                    sys,
                    'argv',
                    [
                        'dftsolve',
                        '--check',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ],
                ),
                patch(
                    'nanoworks.dftsolve.check_dft_configuration',
                    return_value=report,
                ) as check,
                patch(
                    'nanoworks.dftsolve.format_dft_preflight_report',
                    return_value='Result: READY',
                ),
                patch(
                    'nanoworks.dftsolve.parprint',
                ) as output,
            ):
                return_code = main()

            self.assertEqual(
                return_code,
                0,
            )
            self.assertFalse(
                output_dir.exists()
            )
            check.assert_called_once()
            output.assert_any_call(
                'Result: READY'
            )

    def test_check_json_cli_uses_machine_readable_formatter(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir = Path(tmpdir)
            input_file = tmpdir / 'preflight_input.py'
            geometry_file = tmpdir / 'silicon.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Ground_calc = True\n",
                encoding='utf-8',
            )
            write(
                geometry_file,
                Atoms(
                    'Si2',
                    scaled_positions=[
                        (0.0, 0.0, 0.0),
                        (0.25, 0.25, 0.25),
                    ],
                    cell=[5.4, 5.4, 5.4],
                    pbc=True,
                ),
            )
            report = {
                'ok': False,
                'engine': 'QE',
                'stages': ('ground',),
                'checks': [],
                'errors': [{
                    'status': 'error',
                    'name': 'executable:pw.x',
                    'detail': 'pw.x was not found in PATH.',
                }],
            }

            with (
                patch.object(
                    sys,
                    'argv',
                    [
                        'dftsolve',
                        '--check',
                        '--json',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ],
                ),
                patch(
                    'nanoworks.dftsolve.check_dft_configuration',
                    return_value=report,
                ),
                patch(
                    'nanoworks.dftsolve.parprint',
                ) as output,
            ):
                return_code = main()

            self.assertEqual(
                return_code,
                2,
            )
            rendered = output.call_args.args[0]
            payload = json.loads(rendered)
            self.assertEqual(
                payload['error_count'],
                1,
            )
            self.assertEqual(
                payload['stages'],
                ['ground'],
            )

    def test_json_cli_requires_check_mode(self):
        with (
            patch.object(
                sys,
                'argv',
                [
                    'dftsolve',
                    '--json',
                ],
            ),
            patch(
                'nanoworks.dftsolve.parprint',
            ) as output,
        ):
            return_code = main()

        self.assertEqual(
            return_code,
            2,
        )
        output.assert_called_once_with(
            'ERROR: --json requires --check.'
        )

    def test_qe_dry_run_writes_inputs_plan_and_script_without_execution(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            struct = Path(tmpdir) / 'dry-run' / 'silicon'
            config = DFTConfig(
                Engine='QE',
                Ground_calc=True,
                Elastic_calc=True,
                DOS_calc=True,
                Band_calc=True,
                Band_path='GXG',
                Projections=[{'atoms': [0], 'orbital': None}],
                Density_calc=True,
                Phonon_calc=True,
                Phonon_path='GXG',
                Optical_calc=True,
                DOS_integration='smearing',
                SCF_accuracy='tight',
                SCF_max_steps=180,
                SCF_mixing=0.25,
                Electronic_solver='robust',
                Electrostatic_boundary='isolated-2d',
                vdW_calc='D3',
                bulk_configuration=Atoms(
                    'Si2',
                    scaled_positions=[
                        (0.0, 0.0, 0.0),
                        (0.25, 0.25, 0.25),
                    ],
                    cell=[5.4, 5.4, 5.4],
                    pbc=True,
                ),
            )

            with (
                patch('nanoworks.pseudos.read_upf_z_valence', return_value=4.),
                patch(
                    'nanoworks.dftsolve.get_qe_pseudo_dir',
                    return_value=Path('/pseudos'),
                ),
                patch(
                    'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                    return_value={
                        'Si': 'Si.upf',
                    },
                ),
                patch(
                    'nanoworks.dftsolve.shutil.which',
                    return_value=None,
                ),
                patch(
                    'nanoworks.engine.qe.subprocess.run',
                ) as execute,
            ):
                plan = prepare_qe_dry_run(
                    config,
                    struct=struct,
                    parallel_cores=4,
                )

            execute.assert_not_called()
            optical_job = next(job for job in plan['jobs'] if job['id'] == 'optical-nscf')
            optical_input = Path(optical_job['input_file']).read_text(encoding='utf-8')
            self.assertIn('nosym = .true.', optical_input)
            self.assertIn('noinv = .true.', optical_input)
            self.assertEqual(
                plan['schema_version'],
                1,
            )
            self.assertEqual(
                plan['parallel_cores'],
                4,
            )
            self.assertFalse(
                plan['spin_polarized']
            )
            job_ids = {
                job['id']
                for job in plan['jobs']
            }
            self.assertEqual(
                job_ids,
                {
                    'ground',
                    'elastic',
                    'dos-nscf',
                    'dos-total',
                    'dos-projected',
                    'band',
                    'band-projections',
                    'density-pseudo-total',
                    'phonon-grid',
                    'phonon-force-constants',
                    'phonon-band',
                    'phonon-dos',
                    'optical-nscf',
                    'optical-epsilon',
                },
            )

            for job in plan['jobs']:
                self.assertTrue(
                    Path(job['input_file']).is_file()
                )
                self.assertEqual(
                    job['command'][:3],
                    ['mpiexec', '-np', '4'],
                )

            elastic_job = next(
                job for job in plan['jobs']
                if job['id'] == 'elastic'
            )
            self.assertEqual(
                elastic_job['executable'],
                'thermo_pw.x',
            )
            self.assertTrue(elastic_job['input_from_stdin'])
            self.assertIsNone(elastic_job['metadata']['thermo_pw_version'])
            self.assertEqual(
                elastic_job['metadata']['thermo_pw_reference_version'],
                '2.1.0',
            )
            self.assertEqual(
                elastic_job['metadata']['dimensionality']['resolved'],
                '3D',
            )
            thermo_control = (
                Path(elastic_job['working_directory'])
                / 'thermo_control'
            )
            self.assertIn(
                "what='scf_elastic_constants'",
                thermo_control.read_text(encoding='utf-8'),
            )
            self.assertIn("elastic_algorithm='standard'", thermo_control.read_text())
            self.assertIn('continue_zero_ibrav=.true.', thermo_control.read_text())

            plan_file = Path(plan['plan_file'])
            script_file = Path(plan['script_file'])
            self.assertTrue(
                plan_file.is_file()
            )
            self.assertTrue(
                script_file.is_file()
            )
            self.assertTrue(
                script_file.stat().st_mode & 0o111
            )
            syntax_check = subprocess.run(
                [
                    'bash',
                    '-n',
                    str(script_file),
                ],
                capture_output=True,
                check=False,
                text=True,
            )
            self.assertEqual(
                syntax_check.returncode,
                0,
                syntax_check.stderr,
            )
            stored_plan = json.loads(
                plan_file.read_text(encoding='utf-8')
            )
            self.assertEqual(
                stored_plan['jobs'],
                plan['jobs'],
            )
            ground_input = Path(
                plan['jobs'][0]['input_file']
            ).read_text(encoding='utf-8')
            self.assertIn("calculation = 'scf'", ground_input)
            self.assertIn('conv_thr = 1e-08', ground_input)
            self.assertIn('mixing_beta = 0.25', ground_input)
            self.assertIn('electron_maxstep = 180', ground_input)
            self.assertIn("diagonalization = 'cg'", ground_input)
            pw_inputs = [
                Path(job['input_file']).read_text(encoding='utf-8')
                for job in plan['jobs']
                if job['executable'] == 'pw.x'
            ]
            self.assertTrue(pw_inputs)
            for input_text in pw_inputs:
                self.assertIn("assume_isolated = '2D'", input_text)
                self.assertIn("vdw_corr = 'grimme-d3'", input_text)

            jobs = {
                job['id']: job
                for job in plan['jobs']
            }
            dos_input = Path(
                jobs['dos-total']['input_file']
            ).read_text(encoding='utf-8')
            pdos_input = Path(
                jobs['dos-projected']['input_file']
            ).read_text(encoding='utf-8')
            self.assertIn("bz_sum = 'smearing'", dos_input)
            self.assertIn('degauss = ', dos_input)
            self.assertIn('ngauss = 0', dos_input)
            self.assertIn('degauss = ', pdos_input)
            self.assertIn('ngauss = 0', pdos_input)

            slurm_script = write_qe_slurm_script(
                plan,
                wall_time='2-12:30:00',
                memory='64G',
                partition='compute',
                account='project123',
                qos='normal',
                modules=[
                    'gcc/13.2',
                    'quantum-espresso/7.4.1',
                ],
                job_name='Si combined workflow',
                profile_file='/profiles/truba.json',
            )
            slurm_text = slurm_script.read_text(
                encoding='utf-8'
            )
            self.assertIn(
                '#SBATCH --job-name=Si-combined-workflow',
                slurm_text,
            )
            self.assertIn(
                '#SBATCH --ntasks=4',
                slurm_text,
            )
            self.assertIn(
                '#SBATCH --time=2-12:30:00',
                slurm_text,
            )
            self.assertIn(
                '#SBATCH --mem=64G',
                slurm_text,
            )
            self.assertIn(
                '#SBATCH --partition=compute',
                slurm_text,
            )
            self.assertIn(
                '#SBATCH --account=project123',
                slurm_text,
            )
            self.assertIn(
                '#SBATCH --qos=normal',
                slurm_text,
            )
            self.assertIn(
                'module load gcc/13.2',
                slurm_text,
            )
            self.assertIn(
                'module load quantum-espresso/7.4.1',
                slurm_text,
            )
            self.assertEqual(
                slurm_text.count('srun -n 4'),
                len(plan['jobs']),
            )
            thermo_command = next(
                line
                for line in slurm_text.splitlines()
                if 'srun -n 4 thermo_pw.x' in line
            )
            self.assertNotIn('thermo_pw.x -i', thermo_command)
            self.assertIn(
                '< ' + elastic_job['input_file'],
                thermo_command,
            )
            slurm_syntax = subprocess.run(
                [
                    'bash',
                    '-n',
                    str(slurm_script),
                ],
                capture_output=True,
                check=False,
                text=True,
            )
            self.assertEqual(
                slurm_syntax.returncode,
                0,
                slurm_syntax.stderr,
            )
            stored_slurm_plan = json.loads(
                plan_file.read_text(encoding='utf-8')
            )
            self.assertEqual(
                stored_slurm_plan['scheduler'],
                'slurm',
            )
            self.assertEqual(
                stored_slurm_plan['slurm']['ntasks'],
                4,
            )
            self.assertEqual(
                stored_slurm_plan['slurm']['profile_file'],
                '/profiles/truba.json',
            )

    def test_qe_spin_dry_run_writes_combined_spin_workflow(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            struct = Path(tmpdir) / 'spin-dry-run' / 'iron'
            config = DFTConfig(
                Engine='QE',
                Ground_calc=True,
                DOS_calc=True,
                Band_calc=True,
                Band_path='GX',
                Projections=[{'atoms': [0], 'orbital': None}],
                Density_calc=True,
                Spin_calc=True,
                Magmom_per_atom=2.0,
                bulk_configuration=Atoms(
                    'Fe',
                    cell=[2.87, 2.87, 2.87],
                    pbc=True,
                ),
            )

            with (
                patch(
                    'nanoworks.dftsolve.get_qe_pseudo_dir',
                    return_value=Path('/pseudos'),
                ),
                patch(
                    'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                    return_value={
                        'Fe': 'Fe.upf',
                    },
                ),
                patch(
                    'nanoworks.engine.qe.read_upf_z_valence',
                    return_value=8.0,
                ),
                patch(
                    'nanoworks.dftsolve.shutil.which',
                    return_value=None,
                ),
            ):
                plan = prepare_qe_dry_run(
                    config,
                    struct=struct,
                    parallel_cores=2,
                )

            self.assertTrue(
                plan['spin_polarized']
            )

            jobs = {
                job['id']: job
                for job in plan['jobs']
            }
            self.assertEqual(
                set(jobs),
                {
                    'ground',
                    'dos-nscf',
                    'dos-total',
                    'dos-projected',
                    'band',
                    'band-projections',
                    'density-pseudo-total',
                    'density-pseudo-up',
                    'density-pseudo-down',
                    'density-spin-density',
                },
            )

            for job_id in (
                'ground',
                'dos-nscf',
                'band',
            ):
                input_text = Path(
                    jobs[job_id]['input_file']
                ).read_text(
                    encoding='utf-8'
                )
                self.assertIn(
                    'nspin = 2',
                    input_text,
                )
                self.assertIn(
                    'starting_magnetization(1) = 0.25',
                    input_text,
                )

            density_components = {
                'density-pseudo-total': 0,
                'density-pseudo-up': 1,
                'density-pseudo-down': 2,
            }

            for job_id, spin_component in density_components.items():
                input_text = Path(
                    jobs[job_id]['input_file']
                ).read_text(
                    encoding='utf-8'
                )
                self.assertIn(
                    f'spin_component = {spin_component}',
                    input_text,
                )

            spin_density_text = Path(
                jobs[
                    'density-spin-density'
                ][
                    'input_file'
                ]
            ).read_text(
                encoding='utf-8'
            )
            self.assertIn(
                'plot_num = 6',
                spin_density_text,
            )
            self.assertNotIn(
                'spin_component',
                spin_density_text,
            )

            stored_plan = json.loads(
                Path(plan['plan_file']).read_text(
                    encoding='utf-8'
                )
            )
            self.assertTrue(
                stored_plan['spin_polarized']
            )

    def test_qe_soc_dry_run_uses_spinors_and_band_projections(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            struct = Path(tmpdir) / 'soc-dry-run' / 'tungsten'
            config = DFTConfig(
                Engine='QE',
                Ground_calc=True,
                DOS_calc=True,
                Band_calc=True,
                Projections=[{'atoms': [0], 'orbital': None}],
                Density_calc=True,
                Band_path='GX',
                SOC_calc=True,
                bulk_configuration=Atoms(
                    'W',
                    cell=[3.16, 3.16, 3.16],
                    pbc=True,
                ),
            )

            config._cli_overrides = {'Engine': 'QE', 'SOC_calc': True}

            with (
                patch(
                    'nanoworks.dftsolve.get_qe_pseudo_dir',
                    return_value=Path('/pseudos/full'),
                ) as pseudo_dir,
                patch(
                    'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                    return_value={'W': 'W.upf'},
                ),
                patch(
                    'nanoworks.dftsolve.shutil.which',
                    return_value=None,
                ),
            ):
                plan = prepare_qe_dry_run(
                    config,
                    struct=struct,
                    parallel_cores=2,
                )

            pseudo_dir.assert_called_once_with(
                family='pseudodojo',
                xc='pbe',
                relativistic='full',
                accuracy='standard',
            )
            self.assertEqual(plan['overrides'], config._cli_overrides)
            self.assertEqual(json.loads(Path(plan['plan_file']).read_text())['overrides'], config._cli_overrides)
            jobs = {job['id']: job for job in plan['jobs']}
            self.assertTrue(plan['spin_orbit'])
            self.assertFalse(plan['spin_polarized'])
            self.assertEqual(
                set(jobs),
                {
                    'ground',
                    'dos-nscf',
                    'dos-total',
                    'dos-projected',
                    'band',
                    'band-projections',
                    'density-pseudo-total',
                },
            )

            for job_id in ('ground', 'dos-nscf', 'band'):
                input_text = Path(
                    jobs[job_id]['input_file']
                ).read_text(encoding='utf-8')
                self.assertIn('noncolin = .true.', input_text)
                self.assertIn('lspinorb = .true.', input_text)
                self.assertNotIn('nspin = 2', input_text)

            self.assertIn(
                'total-angular-momentum (l_j) projections',
                ' '.join(plan['notes']),
            )

            self.assertEqual(
                jobs['dos-projected']['metadata']['projection_basis'],
                'total-angular-momentum',
            )
            self.assertEqual(
                jobs['band-projections']['metadata']['projection_basis'],
                'total-angular-momentum',
            )
            self.assertTrue(
                jobs['band-projections']['metadata']['spin_orbit']
            )

            density_text = Path(
                jobs['density-pseudo-total']['input_file']
            ).read_text(encoding='utf-8')
            self.assertIn('plot_num = 0', density_text)
            self.assertNotIn('spin_component', density_text)

    def test_dry_run_cli_stops_before_calculation_stages(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir = Path(tmpdir)
            input_file = tmpdir / 'dry_run_input.py'
            geometry_file = tmpdir / 'silicon.cif'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Ground_calc = True\n",
                encoding='utf-8',
            )
            write(
                geometry_file,
                Atoms(
                    'Si2',
                    scaled_positions=[
                        (0.0, 0.0, 0.0),
                        (0.25, 0.25, 0.25),
                    ],
                    cell=[5.4, 5.4, 5.4],
                    pbc=True,
                ),
            )
            report = {
                'ok': True,
                'engine': 'QE',
                'stages': ('ground',),
                'checks': [],
                'errors': [],
            }
            plan = {
                'stages': ['ground'],
                'jobs': [{}],
                'plan_file': '/tmp/plan.json',
                'script_file': '/tmp/run.sh',
            }

            with (
                patch.object(
                    sys,
                    'argv',
                    [
                        'dftsolve',
                        '--dry-run',
                        '--scheduler',
                        'slurm',
                        '--slurm-time',
                        '12:00:00',
                        '--slurm-account',
                        'project123',
                        '--slurm-qos',
                        'normal',
                        '--slurm-module',
                        'gcc/13.2',
                        '--slurm-module',
                        'quantum-espresso/7.4.1',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ],
                ),
                patch(
                    'nanoworks.dftsolve.check_dft_configuration',
                    return_value=report,
                ) as check,
                patch(
                    'nanoworks.dftsolve.prepare_qe_dry_run',
                    return_value=plan,
                ) as prepare,
                patch(
                    'nanoworks.dftsolve.write_qe_slurm_script',
                ) as write_slurm,
                patch(
                    'nanoworks.dftsolve.run_calculation_stages',
                ) as execute,
                patch(
                    'nanoworks.dftsolve.parprint',
                ),
            ):
                return_code = main()

            self.assertEqual(
                return_code,
                0,
            )
            check.assert_called_once()
            prepare.assert_called_once()
            write_slurm.assert_called_once_with(
                plan,
                wall_time='12:00:00',
                memory=None,
                partition=None,
                account='project123',
                qos='normal',
                modules=[
                    'gcc/13.2',
                    'quantum-espresso/7.4.1',
                ],
                job_name=None,
                profile_file=None,
            )
            execute.assert_not_called()

    def test_slurm_scheduler_requires_dry_run(self):
        with (
            patch.object(
                sys,
                'argv',
                [
                    'dftsolve',
                    '--scheduler',
                    'slurm',
                ],
            ),
            patch(
                'nanoworks.dftsolve.parprint',
            ) as output,
        ):
            return_code = main()

        self.assertEqual(
            return_code,
            2,
        )
        output.assert_called_once_with(
            'ERROR: --scheduler requires --dry-run.'
        )

    def test_cluster_profile_implies_slurm_and_cli_overrides_values(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir = Path(tmpdir)
            input_file = tmpdir / 'dry_run_input.py'
            geometry_file = tmpdir / 'silicon.cif'
            profile_file = tmpdir / 'truba.json'
            input_file.write_text(
                "Engine = 'QE'\n"
                "Ground_calc = True\n",
                encoding='utf-8',
            )
            write(
                geometry_file,
                Atoms(
                    'Si2',
                    scaled_positions=[
                        (0.0, 0.0, 0.0),
                        (0.25, 0.25, 0.25),
                    ],
                    cell=[5.4, 5.4, 5.4],
                    pbc=True,
                ),
            )
            profile_file.write_text(
                json.dumps({
                    'slurm': {
                        'time': '2-00:00:00',
                        'memory': '64G',
                        'partition': 'compute',
                        'account': 'project123',
                        'modules': ['qe/profile'],
                    },
                }),
                encoding='utf-8',
            )
            report = {
                'ok': True,
                'engine': 'QE',
                'stages': ('ground',),
                'checks': [],
                'errors': [],
            }
            plan = {
                'stages': ['ground'],
                'jobs': [{}],
                'plan_file': '/tmp/plan.json',
                'script_file': '/tmp/run.sh',
            }

            with (
                patch.object(
                    sys,
                    'argv',
                    [
                        'dftsolve',
                        '--dry-run',
                        '--cluster-profile',
                        str(profile_file),
                        '--slurm-time',
                        '06:00:00',
                        '--slurm-module',
                        'qe/override',
                        '-i',
                        str(input_file),
                        '-g',
                        str(geometry_file),
                    ],
                ),
                patch(
                    'nanoworks.dftsolve.check_dft_configuration',
                    return_value=report,
                ),
                patch(
                    'nanoworks.dftsolve.prepare_qe_dry_run',
                    return_value=plan,
                ),
                patch(
                    'nanoworks.dftsolve.write_qe_slurm_script',
                ) as write_slurm,
                patch(
                    'nanoworks.dftsolve.parprint',
                ),
            ):
                return_code = main()

            self.assertEqual(
                return_code,
                0,
            )
            write_slurm.assert_called_once_with(
                plan,
                wall_time='06:00:00',
                memory='64G',
                partition='compute',
                account='project123',
                qos=None,
                modules=['qe/override'],
                job_name=None,
                profile_file=str(profile_file.resolve()),
            )

    def test_slurm_writer_rejects_invalid_wall_time(self):
        plan = {
            'engine': 'QE',
            'dry_run': True,
            'parallel_cores': 4,
            'jobs': [{
                'executable': 'pw.x',
                'input_file': '/tmp/input.in',
                'output_file': '/tmp/output.out',
                'working_directory': None,
            }],
            'plan_file': '/tmp/plan.json',
            'script_file': '/tmp/run.sh',
        }

        with self.assertRaisesRegex(
            ValueError,
            'Slurm time',
        ):
            write_qe_slurm_script(
                plan,
                wall_time='12:90:00',
            )

    def test_load_slurm_profile_accepts_json_settings(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            profile_file = Path(tmpdir) / 'truba.json'
            profile_file.write_text(
                json.dumps({
                    'slurm': {
                        'time': '2-00:00:00',
                        'memory': '64G',
                        'partition': 'compute',
                        'account': 'project123',
                        'qos': 'normal',
                        'modules': [
                            'gcc/13.2',
                            'quantum-espresso/7.4.1',
                        ],
                        'job_name': 'nanoworks-qe',
                    },
                }),
                encoding='utf-8',
            )

            profile = load_slurm_profile(
                profile_file
            )

        self.assertEqual(
            profile['time'],
            '2-00:00:00',
        )
        self.assertEqual(
            profile['modules'],
            [
                'gcc/13.2',
                'quantum-espresso/7.4.1',
            ],
        )
        self.assertEqual(
            profile['profile_file'],
            str(profile_file.resolve()),
        )

    def test_load_slurm_profile_resolves_named_user_profile(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            profile_file = (
                Path(tmpdir)
                / '.config'
                / 'nanoworks'
                / 'clusters'
                / 'truba.json'
            )
            profile_file.parent.mkdir(
                parents=True
            )
            profile_file.write_text(
                json.dumps({
                    'slurm': {
                        'account': 'project123',
                    },
                }),
                encoding='utf-8',
            )

            with patch(
                'nanoworks.dftsolve.Path.home',
                return_value=Path(tmpdir),
            ):
                profile = load_slurm_profile(
                    'truba'
                )

        self.assertEqual(
            profile['account'],
            'project123',
        )

    def test_load_slurm_profile_rejects_unknown_setting(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            profile_file = Path(tmpdir) / 'invalid.json'
            profile_file.write_text(
                json.dumps({
                    'slurm': {
                        'shell_command': 'unsafe',
                    },
                }),
                encoding='utf-8',
            )

            with self.assertRaisesRegex(
                ValueError,
                'shell_command',
            ):
                load_slurm_profile(
                    profile_file
                )

    def test_slurm_writer_rejects_unsafe_module_name(self):
        plan = {
            'engine': 'QE',
            'dry_run': True,
            'parallel_cores': 4,
            'jobs': [{
                'executable': 'pw.x',
                'input_file': '/tmp/input.in',
                'output_file': '/tmp/output.out',
                'working_directory': None,
            }],
            'plan_file': '/tmp/plan.json',
            'script_file': '/tmp/run.sh',
        }

        with self.assertRaisesRegex(
            ValueError,
            'module name',
        ):
            write_qe_slurm_script(
                plan,
                modules=['qe/7.3; touch unsafe'],
            )

    def test_qe_hybrid_dry_run_writes_stage_specific_scf_inputs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            struct = Path(tmpdir) / 'hybrid-dry-run' / 'silicon'
            config = DFTConfig(
                Engine='QE',
                XC_calc='HSE06',
                Ground_calc=True,
                DOS_calc=True,
                Band_calc=True,
                Band_path='GXG',
                Band_npoints=5,
                Projections=[{'atoms': [0], 'orbital': None}],
                Ground_kpts_x=2,
                Ground_kpts_y=2,
                Ground_kpts_z=2,
                bulk_configuration=Atoms(
                    'Si2',
                    scaled_positions=[
                        (0.0, 0.0, 0.0),
                        (0.25, 0.25, 0.25),
                    ],
                    cell=[5.4, 5.4, 5.4],
                    pbc=True,
                ),
            )

            with (
                patch(
                    'nanoworks.dftsolve.get_qe_pseudo_dir',
                    return_value=Path('/pseudos'),
                ),
                patch(
                    'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                    return_value={
                        'Si': 'Si.upf',
                    },
                ),
                patch(
                    'nanoworks.engine.qe.subprocess.run',
                ) as execute,
            ):
                plan = prepare_qe_dry_run(
                    config,
                    struct=struct,
                )

            execute.assert_not_called()
            jobs = {
                job['id']: job
                for job in plan['jobs']
            }
            self.assertEqual(
                set(jobs),
                {
                    'ground',
                    'dos-hybrid-scf',
                    'dos-total',
                    'dos-projected',
                    'band-hybrid-scf',
                    'band-postprocess',
                    'band-projections',
                },
            )
            self.assertEqual(
                jobs['dos-total']['depends_on'],
                ['dos-hybrid-scf'],
            )
            self.assertEqual(
                jobs['band-postprocess']['depends_on'],
                ['band-hybrid-scf'],
            )
            self.assertEqual(
                jobs['band-projections']['depends_on'],
                ['band-postprocess'],
            )

            dos_scf = Path(
                jobs['dos-hybrid-scf']['input_file']
            ).read_text(encoding='utf-8')
            band_scf = Path(
                jobs['band-hybrid-scf']['input_file']
            ).read_text(encoding='utf-8')
            bands_postprocess = Path(
                jobs['band-postprocess']['input_file']
            ).read_text(encoding='utf-8')

            self.assertIn(
                "calculation = 'scf'",
                dos_scf,
            )
            self.assertNotIn(
                'ADDITIONAL_K_POINTS',
                dos_scf,
            )
            self.assertIn(
                'ADDITIONAL_K_POINTS crystal',
                band_scf,
            )
            self.assertIn(
                'nqx1 = 2',
                band_scf,
            )
            self.assertIn(
                '&BANDS',
                bands_postprocess,
            )
            self.assertEqual(
                jobs['band-hybrid-scf']['metadata']['helper_count'],
                0,
            )
            self.assertEqual(
                jobs['band-postprocess'][
                    'metadata'
                ][
                    'band_indices'
                ],
                list(range(config.Band_npoints)),
            )
            hybrid_slurm = write_qe_slurm_script(
                plan,
                wall_time='08:00:00',
            ).read_text(encoding='utf-8')
            self.assertIn(
                'srun -n 1 bands.x -i',
                hybrid_slurm,
            )
            self.assertIn(
                'srun -n 1 projwfc.x -i',
                hybrid_slurm,
            )

    def test_opticalcalc_dispatches_to_gpaw(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Engine = 'GPAW'
        expected = object()
        solver._opticalcalc_gpaw = Mock(
            return_value=expected
        )

        result = solver.opticalcalc()

        self.assertIs(
            result,
            expected,
        )
        solver._opticalcalc_gpaw.assert_called_once_with()

    def test_opticalcalc_dispatches_to_qe(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Engine = 'QE'
        expected = object()
        solver._opticalcalc_qe = Mock(
            return_value=expected
        )

        result = solver.opticalcalc()

        self.assertIs(
            result,
            expected,
        )
        solver._opticalcalc_qe.assert_called_once_with()

    def test_qe_opticalcalc_runs_nscf_epsilon_and_writes_tables(self):
        optical_data = {
            'energies_ev': [0.0, 1.0],
            'directions': {
                direction: {
                    'epsilon_real': [1.0, 2.0],
                    'epsilon_imaginary': [0.0, 0.5],
                    'refractive_index': [1.0, 1.5],
                    'extinction_coefficient': [0.0, 0.2],
                    'absorption_cm_inverse': [0.0, 1000.0],
                    'reflectivity': [0.0, 0.05],
                }
                for direction in 'xyz'
            },
        }

        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(
                DFTSolver
            )
            solver.Engine = 'QE'
            solver.Mode = 'PW'
            solver.SOC_calc = False
            solver.Opt_calc_type = 'RPA'
            solver.XC_calc = 'PBE'
            solver.struct = str(
                Path(tmpdir) / 'silicon'
            )
            solver.bulk_configuration = Atoms(
                'Si2',
                cell=[5.4, 5.4, 5.4],
                pbc=True,
            )
            solver.Gamma = False
            solver.Ground_gamma = None
            solver.Ground_kpts_density = None
            solver.Ground_kpts_x = 2
            solver.Ground_kpts_y = 2
            solver.Ground_kpts_z = 2
            solver.Opt_kpts_density = None
            solver.Opt_kpts_x = 4
            solver.Opt_kpts_y = 4
            solver.Opt_kpts_z = 4
            solver.Opt_gamma = None
            solver.Spin_calc = False
            solver.Wavefunction_cutoff = 500.0
            solver.Density_cutoff_ratio = 4.0
            solver.EXX_kpoint_density = None
            solver.EXX_cutoff = None
            solver.Total_charge = 0.0
            solver.Opt_num_of_bands = 16
            solver.Hubbard_U = None
            solver.XC_exx_fraction = None
            solver.XC_omega = None
            solver.Opt_FD_smearing = 0.05
            solver.Opt_eta = 0.1
            solver.Opt_BSE_min_en = 0.0
            solver.Opt_BSE_max_en = 10.0
            solver.Opt_BSE_num_of_data = 101
            solver.Opt_min_en = 0.0
            solver.Opt_max_en = 10.0
            solver.Opt_num_of_data = 101
            solver.Opt_shift_en = 0.2
            solver.parallel_cores = 2
            solver._generate_optical_figures = Mock()

            def write_tables(data, output_prefix):
                self.assertIs(
                    data,
                    optical_data,
                )
                output_files = {}

                for direction in 'xyz':
                    output_file = Path(
                        f"{output_prefix}-AllData_"
                        f"{direction}direction.dat"
                    )
                    output_file.write_text(
                        'header\n'
                        '0 1 0 1 0 0 0\n'
                        '1 2 0.5 1.5 0.2 1000 0.05\n',
                        encoding='utf-8',
                    )
                    output_files[direction] = output_file

                return output_files

            solver.engine = SimpleNamespace(
                validate_qe_xc=Mock(
                    return_value='pbe'
                ),
                has_qe_state=Mock(
                    return_value=True
                ),
                run_nscf=Mock(
                    return_value={'result': {}}
                ),
                run_epsilon=Mock(
                    return_value={
                        'optical_data': optical_data,
                    }
                ),
                write_epsilon_optical_data=Mock(
                    side_effect=write_tables
                ),
            )

            with (
                patch('nanoworks.pseudos.read_upf_z_valence', return_value=4.),
                patch(
                    'nanoworks.dftsolve.get_qe_pseudo_dir',
                    return_value=Path('pseudos'),
                ),
                patch(
                    'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                    return_value={
                        'Si': 'Si.upf',
                    },
                ),
                patch(
                    'nanoworks.dftsolve.parprint',
                ),
            ):
                result = solver._opticalcalc_qe()
                summary = json.loads(Path(result['summary_file']).read_text())
                self.assertEqual(summary['engine'], 'QE')
                self.assertEqual(set(summary['tables']), {'x', 'y', 'z'})
                self.assertEqual(summary['tables']['x']['npoints'], 2)

        nscf_call = solver.engine.run_nscf.call_args.kwargs
        self.assertEqual(
            nscf_call['kpoint_size'],
            (4, 4, 4),
        )
        self.assertTrue(
            nscf_call['nosym']
        )
        self.assertTrue(nscf_call['noinv'])
        self.assertEqual(
            nscf_call['nbands'],
            16,
        )
        epsilon_call = solver.engine.run_epsilon.call_args.kwargs
        self.assertEqual(
            epsilon_call['wmax'],
            10.0,
        )
        self.assertEqual(
            epsilon_call['nw'],
            101,
        )
        self.assertEqual(
            epsilon_call['intersmear'],
            0.1,
        )
        self.assertEqual(
            result['epsilon']['optical_data'],
            optical_data,
        )
        self.assertEqual(
            solver._generate_optical_figures.call_count,
            3,
        )

    def test_qe_opticalcalc_rejects_bse(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Mode = 'PW'
        solver.SOC_calc = False
        solver.Opt_calc_type = 'BSE'

        with self.assertRaisesRegex(
            NotImplementedError,
            "Opt_calc_type = 'RPA' only",
        ):
            solver._opticalcalc_qe()

    def test_opticalcalc_rejects_unknown_engine(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Engine = 'UNKNOWN'

        with self.assertRaisesRegex(
            ValueError,
            'Unsupported optical engine: UNKNOWN',
        ):
            solver.opticalcalc()

    def test_run_calculation_stages_runs_ground_only_by_default(self):
        solver = Mock()
        config = SimpleNamespace()

        run_calculation_stages(
            solver,
            config,
        )

        solver.groundcalc.assert_called_once_with()
        solver.elasticcalc.assert_not_called()
        solver.doscalc.assert_not_called()
        solver.bandcalc.assert_not_called()
        solver.densitycalc.assert_not_called()
        solver.phononcalc.assert_not_called()
        solver.opticalcalc.assert_not_called()

    def test_run_calculation_stages_keeps_optical_last(self):
        calls = []
        solver = SimpleNamespace(
            groundcalc=lambda: calls.append('ground'),
            elasticcalc=lambda: calls.append('elastic'),
            doscalc=lambda: calls.append('dos'),
            bandcalc=lambda: calls.append('band'),
            densitycalc=lambda: calls.append('density'),
            phononcalc=lambda: calls.append('phonon'),
            opticalcalc=lambda: calls.append('optical'),
        )
        config = SimpleNamespace(
            Elastic_calc=True,
            DOS_calc=True,
            Band_calc=True,
            Density_calc=True,
            Phonon_calc=True,
            Optical_calc=True,
        )

        run_calculation_stages(
            solver,
            config,
        )

        self.assertEqual(
            calls,
            [
                'ground',
                'elastic',
                'dos',
                'band',
                'density',
                'phonon',
                'optical',
            ],
        )

    def test_run_calculation_stages_accepts_selected_stage_group(self):
        calls = []
        solver = SimpleNamespace(
            groundcalc=lambda: calls.append('ground'),
            doscalc=lambda: calls.append('dos'),
            opticalcalc=lambda: calls.append('optical'),
        )
        config = SimpleNamespace(
            DOS_calc=True,
            Optical_calc=True,
        )

        run_calculation_stages(
            solver,
            config,
            stages=('optical',),
        )

        self.assertEqual(
            calls,
            ['optical'],
        )

    def test_unsupported_gpaw_optics_stops_before_engine_and_state_loading(self):
        for name, value, message in (('Mode', 'LCAO', 'PW mode'),
                                     ('Spin_calc', True, 'Spin_calc')):
            with self.subTest(name=name):
                config = DFTConfig(Engine='GPAW', Optical_calc=True, Opt_calc_type='BSE')
                setattr(config, name, value)
                with patch('nanoworks.dftsolve.load_engine_module') as load:
                    with self.assertRaisesRegex(ValueError, message):
                        DFTSolver('sample', config)
                load.assert_not_called()
                solver = object.__new__(DFTSolver)
                solver.__dict__.update(vars(config))
                solver.engine = SimpleNamespace(prepare_optical_calc=Mock())
                with self.assertRaisesRegex(ValueError, message):
                    solver._opticalcalc_gpaw()
                solver.engine.prepare_optical_calc.assert_not_called()

    def test_invalid_optical_input_rejected_before_engine_loading(self):
        for engine in ('GPAW', 'QE'):
            with self.subTest(engine=engine):
                config = DFTConfig(Engine=engine, Optical_calc=True, Opt_calc_type='RPA')
                config.Opt_eta = float('nan')
                with patch('nanoworks.dftsolve.load_engine_module') as load:
                    with self.assertRaisesRegex(ValueError, 'Opt_eta'):
                        DFTSolver('sample', config)
                load.assert_not_called()

    def test_invalid_bse_bands_stop_before_engine_loading_and_optical_preparation(self):
        config = DFTConfig(Engine='GPAW', Optical_calc=True, Opt_calc_type='BSE')
        # Validate again after an existing configuration is edited.
        config.Opt_BSE_conduction = [config.Opt_num_of_bands]
        with patch('nanoworks.dftsolve.load_engine_module') as load:
            with self.assertRaisesRegex(ValueError, 'Opt_BSE_conduction'):
                DFTSolver('sample', config)
        load.assert_not_called()
        solver = object.__new__(DFTSolver)
        solver.__dict__.update(vars(config))
        solver.engine = Mock()
        with self.assertRaisesRegex(ValueError, 'Opt_BSE_conduction'):
            solver._opticalcalc_gpaw()
        solver.engine.prepare_optical_calc.assert_not_called()

    def test_gpaw_bse_passes_optical_shift_to_response_without_shifting_grid(self):
        import numpy as np
        for shift in (0., 1.25, -.5):
            with self.subTest(shift=shift), tempfile.TemporaryDirectory() as tmpdir:
                config = DFTConfig(Engine='GPAW', Optical_calc=True,
                                   Opt_calc_type='BSE', Opt_shift_en=shift)
                solver = object.__new__(DFTSolver)
                solver.__dict__.update(vars(config))
                solver.struct = str(Path(tmpdir) / 'sample')
                solver.engine = SimpleNamespace(is_hybrid=Mock(return_value=False),
                                                 prepare_optical_calc=Mock(return_value=Mock()))
                solver.config = config
                prepared = solver.engine.prepare_optical_calc.return_value
                prepared.get_atoms.return_value = Atoms('Si2', cell=[5, 5, 5], pbc=True)
                prepared.get_number_of_spins.return_value = 1
                solver._export_gpaw_optical_tables = Mock()
                solver._plot_optical_results = Mock()
                solver._write_optical_summary = Mock()
                solver._export_gpaw_optical_tables.return_value = []
                bse = Mock()
                with patch.dict(sys.modules, {'gpaw.response.bse': SimpleNamespace(BSE=bse)}):
                    solver._opticalcalc_gpaw()
                solver._write_optical_summary.assert_called_once_with({})
                self.assertEqual(bse.call_args.kwargs['eshift'], shift)
                grid = bse.return_value.get_dielectric_function.call_args.kwargs['w_w']
                np.testing.assert_array_equal(grid, np.linspace(
                    config.Opt_min_en, config.Opt_max_en, config.Opt_num_of_data))
                solver.engine.prepare_optical_calc.return_value.diagonalize_full_hamiltonian.assert_called_once()
                solver._export_gpaw_optical_tables.assert_called_once()

    def test_gpaw_bse_and_rpa_use_the_same_derived_property_conversion(self):
        import numpy as np
        for method in ('BSE', 'RPA'):
            with self.subTest(method=method), tempfile.TemporaryDirectory() as tmpdir:
                solver = object.__new__(DFTSolver)
                solver.struct = str(Path(tmpdir) / 'sample')
                solver.Opt_calc_type = method
                prefix = solver.struct + '-OPTICAL-GPAW-Result-Calculation'
                if method == 'BSE':
                    np.savetxt(prefix + '-BSE_dielec.csv', [[0, 3, 4], [1, 3, 4]], delimiter=',')
                else:
                    for direction in 'xyz':
                        np.savetxt(prefix + f'-RPA_dielec_{direction}direction.csv',
                                   [[0, 3, 4, 3, 4], [1, 3, 4, 3, 4]], delimiter=',')
                outputs = solver._export_gpaw_optical_tables()
                self.assertEqual(len(outputs), 1 if method == 'BSE' else 6)
                for path in outputs:
                    data = np.loadtxt(path, skiprows=1)
                    np.testing.assert_array_equal(data[:, 3:5], [[2, 1], [2, 1]])
                    self.assertAlmostEqual(data[1, 5], 101354.61433096675, places=5)
                    np.testing.assert_allclose(data[:, 6], [.2, .2])

    def test_gpaw_lfc_x_absorption_uses_lfc_extinction(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'sample')
            solver.Opt_calc_type = 'RPA'
            prefix = solver.struct + '-OPTICAL-GPAW-Result-Calculation'
            for direction in 'xyz':
                np.savetxt(prefix + f'-RPA_dielec_{direction}direction.csv',
                           [[0, 3, 4, 0, 8], [1, 3, 4, 0, 8]], delimiter=',')
            solver._export_gpaw_optical_tables()
            nlfc = np.loadtxt(prefix + '-RPA-NLFC-AllData_xdirection.dat', skiprows=1)
            lfc = np.loadtxt(prefix + '-RPA-LFC-AllData_xdirection.dat', skiprows=1)
            self.assertEqual(nlfc[1, 4], 1.)
            self.assertEqual(lfc[1, 4], 2.)
            self.assertAlmostEqual(lfc[1, 5] / nlfc[1, 5], 2.)

    def test_invalid_last_gpaw_rpa_direction_preserves_previous_tables(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'sample')
            solver.Opt_calc_type = 'RPA'
            prefix = solver.struct + '-OPTICAL-GPAW-Result-Calculation'
            for direction in 'xyz':
                grid = [0, 2] if direction == 'z' else [0, 1]
                np.savetxt(prefix + f'-RPA_dielec_{direction}direction.csv',
                           [[grid[0], 3, 4, 3, 4], [grid[1], 3, 4, 3, 4]], delimiter=',')
            target = Path(prefix + '-RPA-NLFC-AllData_xdirection.dat')
            target.write_text('previous completed optical table')
            with self.assertRaisesRegex(RuntimeError, 'different photon-energy grids'):
                solver._export_gpaw_optical_tables()
            self.assertEqual(target.read_text(), 'previous completed optical table')

    def test_gpaw_bse_export_uses_only_active_method_and_propagates_plot_failure(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'sample')
            solver.Opt_calc_type = 'BSE'
            table = np.ones((2, 7)); table[:, 0] = [0, 1]
            np.savetxt(solver.struct + '-OPTICAL-GPAW-Result-Calculation-BSE-AllData.dat', table, header='columns')
            # A stale file from another method must not be read or plotted.
            Path(solver.struct + '-OPTICAL-GPAW-Result-Calculation-RPA-LFC-AllData_xdirection.dat').write_text('invalid old RPA data')
            solver._generate_optical_figures = Mock(side_effect=OSError('disk full'))
            with self.assertRaisesRegex(RuntimeError, 'Optical export failed.*disk full'):
                solver._plot_optical_results()
            solver._generate_optical_figures.assert_called_once()
            self.assertEqual(solver._generate_optical_figures.call_args.args[2], 'BSE')

    def test_missing_gpaw_rpa_spectrum_stops_before_plotting(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'sample')
            solver.Opt_calc_type = 'RPA'
            solver._generate_optical_figures = Mock()
            with self.assertRaisesRegex(RuntimeError, 'Optical export failed.*FileNotFoundError'):
                solver._plot_optical_results()
            solver._generate_optical_figures.assert_not_called()

    def test_gpaw_rpa_receives_optical_matrix_block_count(self):
        config = DFTConfig(Engine='GPAW', Optical_calc=True, Opt_calc_type='RPA', Opt_nblocks=2)
        solver = object.__new__(DFTSolver)
        solver.__dict__.update(vars(config))
        solver.struct = 'sample'
        solver.engine = Mock()
        solver.engine.is_hybrid.return_value = False
        solver.config = config
        prepared = solver.engine.prepare_optical_calc.return_value
        prepared.get_atoms.return_value = Atoms('Si2', cell=[5, 5, 5], pbc=True)
        prepared.get_number_of_spins.return_value = 1
        response = Mock(side_effect=RuntimeError('response constructor reached'))
        with patch.dict(sys.modules, {'gpaw.response.df': SimpleNamespace(DielectricFunction=response)}):
            with patch('nanoworks.dftsolve.world', SimpleNamespace(size=4)):
                with self.assertRaisesRegex(RuntimeError, 'response constructor reached'):
                    solver._opticalcalc_gpaw()
        self.assertEqual(response.call_args.kwargs['nblocks'], 2)
        solver.engine.prepare_optical_calc.assert_called_once()

    def test_invalid_optical_blocks_stop_before_loading_ground_state(self):
        config = DFTConfig(Engine='GPAW', Optical_calc=True, Opt_calc_type='RPA', Opt_nblocks=3)
        solver = object.__new__(DFTSolver)
        solver.__dict__.update(vars(config))
        solver.struct = 'sample'
        solver.engine = Mock()
        with patch('nanoworks.dftsolve.world', SimpleNamespace(size=4)):
            with self.assertRaisesRegex(ValueError, 'Opt_nblocks'):
                solver._opticalcalc_gpaw()
        solver.engine.prepare_optical_calc.assert_not_called()

    def test_default_optical_blocks_remain_auto_until_execution(self):
        config = DFTConfig(Engine='GPAW', Optical_calc=True, Opt_calc_type='RPA')
        self.assertIsNone(config.Opt_nblocks)

    def test_mixed_gpaw_optical_workflow_requires_process_split(self):
        self.assertTrue(
            should_split_gpaw_optical(
                SimpleNamespace(
                    Engine='GPAW',
                    Ground_calc=True,
                    Optical_calc=True,
                )
            )
        )
        self.assertFalse(
            should_split_gpaw_optical(
                SimpleNamespace(
                    Engine='GPAW',
                    Ground_calc=False,
                    Optical_calc=True,
                )
            )
        )
        self.assertFalse(
            should_split_gpaw_optical(
                SimpleNamespace(
                    Engine='QE',
                    Ground_calc=True,
                    Optical_calc=True,
                )
            )
        )

    def test_build_serial_gpaw_process_command_uses_fresh_python(self):
        command = build_gpaw_process_command(
            None,
            ['-i', 'input.py', '-g', 'geometry.cif'],
        )

        self.assertEqual(
            command[0],
            sys.executable,
        )
        self.assertTrue(
            command[1].endswith('nanoworks/dftsolve.py')
        )
        self.assertEqual(
            command[2:],
            ['-i', 'input.py', '-g', 'geometry.cif'],
        )

    def test_gpaw_stage_processes_are_sequential_and_stop_on_failure(self):
        completed = [
            SimpleNamespace(returncode=0),
            SimpleNamespace(returncode=7),
        ]

        with (
            patch.dict('os.environ', {'GPAW_MPI_BACKEND': 'mpi4py'}),
            patch(
                'nanoworks.dftsolve.build_gpaw_process_command',
                return_value=['python', 'dftsolve.py'],
            ),
            patch(
                'nanoworks.dftsolve.subprocess.run',
                side_effect=completed,
            ) as run,
            patch(
                'nanoworks.dftsolve.parprint',
            ) as output,
        ):
            return_code = run_gpaw_stage_processes(
                4,
                ['-i', 'input.py'],
            )

        self.assertEqual(
            return_code,
            7,
        )
        self.assertEqual(
            run.call_count,
            2,
        )
        self.assertEqual(
            run.call_args_list[0].kwargs['env'][GPAW_STAGE_GROUP_ENV],
            'electronic',
        )
        self.assertEqual(
            run.call_args_list[1].kwargs['env'][GPAW_STAGE_GROUP_ENV],
            'optical',
        )
        for call in run.call_args_list:
            self.assertEqual(call.kwargs['env']['GPAW_MPI_BACKEND'], 'mpi4py')
        self.assertEqual(
            run.call_args_list[0].kwargs['env']['OMP_NUM_THREADS'],
            '1',
        )
        self.assertIn(
            'exit code 7',
            output.call_args.args[0],
        )

    def test_release_stage_resources_detaches_calculator_and_synchronizes(self):
        atoms = SimpleNamespace(
            calc=object(),
        )
        solver = SimpleNamespace(
            bulk_configuration=atoms,
        )

        with (
            patch(
                'nanoworks.dftsolve.gc.collect'
            ) as collect,
            patch(
                'nanoworks.dftsolve.world.barrier'
            ) as barrier,
        ):
            release_stage_resources(
                solver
            )

        self.assertIsNone(
            atoms.calc
        )
        collect.assert_called_once_with()
        barrier.assert_called_once_with()

    def test_run_calculation_stages_releases_resources_around_optical(self):
        atoms = SimpleNamespace(
            calc=object(),
        )
        calculator_seen_by_optical = []

        def run_optical():
            calculator_seen_by_optical.append(
                atoms.calc
            )
            atoms.calc = object()

        solver = SimpleNamespace(
            bulk_configuration=atoms,
            groundcalc=lambda: None,
            opticalcalc=run_optical,
        )
        config = SimpleNamespace(
            Optical_calc=True,
        )

        with (
            patch(
                'nanoworks.dftsolve.gc.collect'
            ) as collect,
            patch(
                'nanoworks.dftsolve.world.barrier'
            ) as barrier,
        ):
            run_calculation_stages(
                solver,
                config,
            )

        self.assertEqual(
            calculator_seen_by_optical,
            [None],
        )
        self.assertIsNone(
            atoms.calc
        )
        self.assertEqual(
            collect.call_count,
            2,
        )
        self.assertEqual(
            barrier.call_count,
            2,
        )

    def test_load_existing_final_structure(self):
        initial = Atoms(
            'Si',
            positions=[
                [0.0, 0.0, 0.0],
            ],
            cell=[4.0, 4.0, 4.0],
            pbc=True,
        )

        final = Atoms(
            'Si',
            positions=[
                [0.25, 0.25, 0.25],
            ],
            cell=[5.0, 5.0, 5.0],
            pbc=True,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(
                DFTSolver
            )

            solver.struct = str(
                Path(tmpdir)
                / 'silicon'
            )
            solver.Engine = 'QE'
            solver.bulk_configuration = initial
            solver.config = SimpleNamespace(
                bulk_configuration=initial,
            )

            final_file = Path(
                solver.struct
                + '-GROUND-QE-Result-Final.cif'
            )

            write(
                final_file,
                final,
            )

            with patch(
                'nanoworks.dftsolve.parprint'
            ) as warning:
                loaded = (
                    solver
                    ._load_existing_final_structure()
                )

            self.assertTrue(
                loaded
            )
            self.assertAlmostEqual(
                solver.bulk_configuration.cell.lengths()[0],
                5.0,
            )
            self.assertIs(
                solver.config.bulk_configuration,
                solver.bulk_configuration,
            )
            self.assertIn(
                'WARNING:',
                warning.call_args.args[0],
            )
            self.assertIn(
                str(final_file),
                warning.call_args.args[0],
            )

    def test_saved_final_geometry_restores_current_input_custom_masses(self):
        import numpy as np
        for engine in ('GPAW', 'QE'):
            with self.subTest(engine=engine), tempfile.TemporaryDirectory() as tmpdir:
                initial = Atoms('Si2', cell=[4, 4, 4], pbc=True, masses=[28, 30])
                final = Atoms('Si2', positions=[[0, 0, 0], [1.5, 1.5, 1.5]],
                              cell=[6, 6, 6], pbc=True)
                solver = object.__new__(DFTSolver)
                solver.struct = str(Path(tmpdir) / 'silicon')
                solver.Engine = engine
                solver.bulk_configuration = initial
                solver.config = SimpleNamespace(bulk_configuration=initial)
                write(solver.struct + f'-GROUND-{engine}-Result-Final.cif', final)
                self.assertTrue(solver._load_existing_final_structure())
                np.testing.assert_array_equal(solver.bulk_configuration.get_masses(), [28, 30])
                np.testing.assert_allclose(solver.bulk_configuration.positions, final.positions)
                np.testing.assert_allclose(solver.bulk_configuration.cell, final.cell)
                self.assertIs(solver.config.bulk_configuration, solver.bulk_configuration)
                np.testing.assert_array_equal(initial.get_masses(), [28, 30])

    def test_saved_geometry_rejects_ambiguous_custom_mass_assignment(self):
        initial = Atoms('SiO', cell=[4, 4, 4], pbc=True, masses=[30, 18])
        for symbols in ('OSi', 'Si'):
            with self.subTest(symbols=symbols), tempfile.TemporaryDirectory() as tmpdir:
                solver = object.__new__(DFTSolver)
                solver.struct = str(Path(tmpdir) / 'sample')
                solver.Engine = 'QE'
                solver.bulk_configuration = initial
                solver.config = SimpleNamespace(bulk_configuration=initial)
                final = Atoms(symbols, cell=[6, 6, 6], pbc=True)
                final.positions = [[index, index, index] for index in range(len(final))]
                write(solver.struct + '-GROUND-QE-Result-Final.cif', final)
                with self.assertRaisesRegex(ValueError, 'Cannot restore custom atomic masses'):
                    solver._load_existing_final_structure()
                self.assertIs(solver.bulk_configuration, initial)
                self.assertIs(solver.config.bulk_configuration, initial)

    def test_saved_geometry_rejects_site_mismatch_with_default_masses(self):
        for engine in ('GPAW', 'QE'):
            for symbols in ('ONi', 'Ni'):
                with self.subTest(engine=engine, symbols=symbols), tempfile.TemporaryDirectory() as tmpdir:
                    initial = Atoms('NiO', cell=[4, 4, 4], pbc=True)
                    self.assertFalse(initial.has('masses'))
                    solver = object.__new__(DFTSolver)
                    solver.struct = str(Path(tmpdir) / 'sample')
                    solver.Engine = engine
                    solver.bulk_configuration = initial
                    solver.config = SimpleNamespace(bulk_configuration=initial)
                    final = Atoms(symbols, cell=[6, 6, 6], pbc=True)
                    final.positions = [[index, index, index] for index in range(len(final))]
                    write(solver.struct + f'-GROUND-{engine}-Result-Final.cif', final)
                    with patch('nanoworks.dftsolve.parprint') as warning:
                        with self.assertRaisesRegex(ValueError, 'Cannot reuse saved final geometry'):
                            solver._load_existing_final_structure()
                    self.assertIs(solver.bulk_configuration, initial)
                    self.assertIs(solver.config.bulk_configuration, initial)
                    warning.assert_not_called()

    def test_load_existing_final_structure_when_missing(self):
        initial = Atoms(
            'Si',
            cell=[4.0, 4.0, 4.0],
            pbc=True,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(
                DFTSolver
            )

            solver.struct = str(
                Path(tmpdir)
                / 'silicon'
            )
            solver.Engine = 'GPAW'
            solver.bulk_configuration = initial
            solver.config = SimpleNamespace(
                bulk_configuration=initial,
            )

            with patch(
                'nanoworks.dftsolve.parprint'
            ) as warning:
                loaded = (
                    solver
                    ._load_existing_final_structure()
                )

            self.assertFalse(
                loaded
            )
            self.assertIs(
                solver.bulk_configuration,
                initial,
            )
            warning.assert_not_called()

    def test_qe_engine_specific_defaults(self):
        config = DFTConfig(
            Engine='qe',
        )

        self.assertEqual(
            config.Engine,
            'QE',
        )
        self.assertEqual(
            config.XC_calc,
            'PBE',
        )
        self.assertEqual(config.DOS_integration, 'tetrahedron')
        self.assertEqual(config.DOS_width, 0.0)
        self.assertTrue(
            config.Fix_symmetry
        )
        self.assertEqual(
            config.SCF_accuracy,
            'normal',
        )
        self.assertEqual(config.Pseudo_family, 'pseudodojo')
        self.assertEqual(config._pseudo_xc, 'pbe')
        self.assertEqual(config.Pseudo_relativistic, 'scalar')
        self.assertIsNone(config.Pseudo_dir)
        self.assertIsNone(config.Pseudopotentials)
        self.assertIsNone(
            config.Phonon_PW_cutoff
        )
        self.assertIsNone(
            config.Phonon_kpts_x
        )
        self.assertIsNone(
            config.Phonon_kpts_y
        )
        self.assertIsNone(
            config.Phonon_kpts_z
        )
        self.assertEqual(
            config.Opt_calc_type,
            'RPA',
        )
        self.assertEqual(
            (
                config.Opt_min_en,
                config.Opt_max_en,
                config.Opt_num_of_data,
            ),
            (0.0, 20.0, 1001),
        )

    def test_qe_managed_pseudos_follow_xc_and_soc_without_explicit_keywords(self):
        for xc_calc in ('PBE', 'HSE03', 'HSE06', 'PBE0'):
            with self.subTest(xc_calc=xc_calc):
                config = DFTConfig(Engine='QE', XC_calc=xc_calc)
                self.assertEqual(config.Pseudo_family, 'pseudodojo')
                self.assertEqual(config._pseudo_xc, 'pbe')
                self.assertEqual(config.Pseudo_relativistic, 'scalar')
        soc = DFTConfig(Engine='QE', XC_calc='PBE', SOC_calc=True)
        self.assertEqual(soc._pseudo_xc, 'pbe')
        self.assertEqual(soc.Pseudo_relativistic, 'full')

    def test_fully_relativistic_selection_remains_available_without_pseudo_xc(self):
        explicit = DFTConfig(Engine='QE', XC_calc='PBE',
                             Pseudo_family='pseudodojo', Pseudo_relativistic='full')
        self.assertEqual(explicit.Pseudo_relativistic, 'full')
        self.assertEqual(explicit._pseudo_xc, 'pbe')

    def test_custom_lda_files_infer_the_reference_without_a_family_override(self):
        config = DFTConfig(Engine='QE', XC_calc='LDA', Ground_calc=True,
            Pseudo_dir='/custom', Pseudopotentials={'Si': 'Si-LDA.upf'})
        self.assertEqual(config._pseudo_xc, 'lda')
        self.assertEqual(config.Pseudo_family, 'pseudodojo')
        from nanoworks.dftsolve import resolve_qe_pseudo_configuration

        directory, files = resolve_qe_pseudo_configuration(config, Atoms('Si'))
        self.assertEqual(directory, '/custom')
        self.assertEqual(files, {'Si': 'Si-LDA.upf'})

    def test_pseudopotential_settings_are_validated(self):
        with self.assertRaisesRegex(
            ValueError,
            "Pseudo_relativistic must be 'scalar' or 'full'",
        ):
            DFTConfig(Pseudo_relativistic='invalid')

        with self.assertRaisesRegex(
            TypeError,
            'symbol-to-filename mapping',
        ):
            DFTConfig(Pseudopotentials=['Si.upf'])

    def test_qe_soc_rejects_unsupported_magnetic_mode(self):
        with self.assertRaisesRegex(
            NotImplementedError,
            'magnetic spin-orbit',
        ):
            DFTConfig(
                Engine='QE',
                SOC_calc=True,
                Spin_calc=True,
            )

        config = DFTConfig(
            Engine='QE',
            SOC_calc=True,
            Band_calc=True,
            Projections=[{'atoms': [0], 'orbital': None}],
        )
        self.assertTrue(config.Projections)
        self.assertEqual(config.Pseudo_relativistic, 'full')

    def test_qe_soc_projection_selection_survives_input_normalization(self):
        from nanoworks.engine.qe import prepare_qe_band_projection_data

        config = DFTConfig(
            Engine='QE', SOC_calc=True, Band_calc=True,
            Projections=[{'atoms': [0], 'orbital': 'p', 'j': 1.5}],
        )
        source = {
            'natoms': 1, 'nkpoints': 1, 'nbands': 1, 'spin_orbit': True,
            'states': [
                {'atom_index': 0, 'orbital': 'p', 'j': 0.5,
                 'weights': [[0.2]]},
                {'atom_index': 0, 'orbital': 'p', 'j': 1.5,
                 'weights': [[0.7]]},
            ],
        }
        result = prepare_qe_band_projection_data(source, config.Projections)
        self.assertEqual(result['projections'][0]['j'], 1.5)
        self.assertEqual(result['projections'][0]['weights'], [[0.7]])
        self.assertEqual(result['projections'][0]['selected_state_count'], 1)

    def test_projection_j_is_rejected_outside_qe_soc(self):
        for engine, soc in (('QE', False), ('GPAW', False), ('GPAW', True)):
            with self.subTest(engine=engine, soc=soc):
                with self.assertRaisesRegex(NotImplementedError, "Projections 'j'"):
                    DFTConfig(
                        Engine=engine, SOC_calc=soc,
                        Projections=[{'atoms': [0], 'orbital': 'p', 'j': 1.5}],
                    )

    def test_qe_soc_validates_user_supplied_pseudopotentials(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            pseudo_dir = Path(tmpdir)
            (pseudo_dir / 'W-full.upf').write_text(
                '<PP_HEADER has_so="T" />\n',
                encoding='utf-8',
            )
            (pseudo_dir / 'Se-scalar.upf').write_text(
                '<PP_HEADER has_so="F" />\n',
                encoding='utf-8',
            )

            validate_qe_soc_pseudopotentials(
                {'W': 'W-full.upf'},
                pseudo_dir,
            )

            with self.assertRaisesRegex(
                ValueError,
                'requires fully relativistic pseudopotentials',
            ):
                validate_qe_soc_pseudopotentials(
                    {'Se': 'Se-scalar.upf'},
                    pseudo_dir,
                )

    def test_geometry_settings_are_portable_and_validated(self):
        config = DFTConfig(
            Geometry_optimizer='BFGS',
            Geometry_force_tolerance=0.02,
            Geometry_max_step=0.15,
            Geometry_max_steps=75,
        )

        self.assertEqual(config.Geometry_optimizer, 'quasi-newton')
        self.assertEqual(config.Geometry_force_tolerance, 0.02)
        self.assertEqual(config.Geometry_max_step, 0.15)
        self.assertEqual(config.Geometry_max_steps, 75)

        with self.assertRaisesRegex(
            ValueError,
            'Geometry_max_steps must be a positive integer',
        ):
            DFTConfig(Geometry_max_steps=1.5)

    def test_hydrostatic_pressure_uses_portable_gpa_units(self):
        config = DFTConfig(
            Relax_cell=[True, True, True, False, False, False],
            Hydrostatic_pressure=-2.0,
        )

        self.assertEqual(config.Hydrostatic_pressure, -2.0)
        self.assertAlmostEqual(
            ase_scalar_pressure_from_gpa(2.0),
            2.0 * GPa,
        )

        with self.assertRaisesRegex(
            ValueError,
            'requires at least one enabled Relax_cell',
        ):
            DFTConfig(Hydrostatic_pressure=1.0)

    def test_gpaw_engine_specific_defaults(self):
        config = DFTConfig(
            Engine='GPAW',
            SCF_accuracy='tight',
            SCF_mixing=0.2,
            SCF_max_steps=180,
            Electronic_solver='robust',
        )

        self.assertEqual(
            config.XC_calc,
            'LDA',
        )
        self.assertEqual(config.DOS_integration, 'tetrahedron')
        self.assertEqual(config.DOS_width, 0.0)
        self.assertFalse(
            config.Fix_symmetry
        )
        self.assertEqual(config.SCF_accuracy, 'tight')
        self.assertEqual(config.SCF_mixing, 0.2)
        self.assertEqual(config.SCF_max_steps, 180)
        self.assertEqual(config.Electronic_solver, 'robust')
        self.assertEqual(
            config.Phonon_PW_cutoff,
            400,
        )
        self.assertEqual(
            config.Opt_calc_type,
            'BSE',
        )
        self.assertEqual(
            (
                config.Phonon_kpts_x,
                config.Phonon_kpts_y,
                config.Phonon_kpts_z,
            ),
            (3, 3, 3),
        )

    def test_explicit_values_override_engine_defaults(self):
        config = DFTConfig(
            Engine='QE',
            XC_calc='HSE06',
            DOS_integration='tetrahedra',
            DOS_width=0.2,
            Fix_symmetry=False,
            Phonon_PW_cutoff=500,
            Phonon_kpts_x=4,
            Phonon_kpts_y=5,
            Phonon_kpts_z=6,
            Opt_min_en=1.0,
            Opt_max_en=12.0,
            Opt_num_of_data=221,
        )

        self.assertEqual(
            config.XC_calc,
            'HSE06',
        )
        self.assertEqual(config.DOS_integration, 'tetrahedron')
        self.assertEqual(config.DOS_width, 0.0)
        self.assertFalse(
            config.Fix_symmetry
        )
        self.assertEqual(
            config.Phonon_PW_cutoff,
            500,
        )
        self.assertEqual(
            (
                config.Phonon_kpts_x,
                config.Phonon_kpts_y,
                config.Phonon_kpts_z,
            ),
            (4, 5, 6),
        )
        self.assertEqual(
            (
                config.Opt_min_en,
                config.Opt_max_en,
                config.Opt_num_of_data,
            ),
            (1.0, 12.0, 221),
        )

    def test_gpaw_phonon_failure_replaces_previous_success_summary(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'Ni')
            summary = Path(solver.struct + '-PHONON-GPAW-Result-Summary.json')
            summary.write_text(json.dumps({'status': 'complete'}))
            solver._run_phononcalc_gpaw = Mock(side_effect=RuntimeError('export failed'))
            with self.assertRaisesRegex(RuntimeError, 'export failed'):
                solver._phononcalc_gpaw()
            report = json.loads(summary.read_text())
            self.assertEqual(report['status'], 'failed')
            self.assertEqual(report['error'], 'export failed')

    def test_gpaw_phonon_keyboard_interrupt_is_recorded(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(DFTSolver)
            solver.struct = str(Path(tmpdir) / 'Ni')
            solver._run_phononcalc_gpaw = Mock(side_effect=KeyboardInterrupt())
            with self.assertRaises(KeyboardInterrupt):
                solver._phononcalc_gpaw()
            report = json.loads(Path(solver.struct + '-PHONON-GPAW-Result-Summary.json').read_text())
            self.assertEqual(report['status'], 'interrupted')

    def test_phononcalc_dispatches_to_gpaw(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Engine = 'GPAW'

        with patch.object(
            solver,
            '_phononcalc_gpaw',
            return_value='gpaw-phonons',
        ) as workflow:
            result = solver.phononcalc()

        workflow.assert_called_once_with()
        self.assertEqual(
            result,
            'gpaw-phonons',
        )

    def test_phononcalc_dispatches_to_qe(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Engine = 'QE'

        with patch.object(
            solver,
            '_phononcalc_qe',
            return_value='qe-phonons',
        ) as workflow:
            result = solver.phononcalc()

        workflow.assert_called_once_with()
        self.assertEqual(
            result,
            'qe-phonons',
        )

    def test_phononcalc_rejects_unknown_engine(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Engine = 'UNKNOWN'

        with self.assertRaisesRegex(
            ValueError,
            'Unsupported phonon engine',
        ):
            solver.phononcalc()

    def test_qe_phononcalc_runs_native_dfpt_chain(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(
                DFTSolver
            )
            solver.struct = str(
                Path(tmpdir)
                / 'silicon'
            )
            solver.Engine = 'QE'
            solver.Mode = 'PW'
            solver.XC_calc = 'PBE'
            solver.Phonon_thermal_calc = True
            solver.Phonon_T_min = 0.0
            solver.Phonon_T_max = 600.0
            solver.Phonon_T_step = 20.0
            solver.Phonon_PW_cutoff = None
            solver.Phonon_kpts_x = None
            solver.Phonon_kpts_y = None
            solver.Phonon_kpts_z = None
            solver.Phonon_displacement = 1.0e-3
            solver.Phonon_supercell = (
                (2, 0, 0),
                (0, 3, 0),
                (0, 0, 4),
            )
            solver.Phonon_qpts_x = 12
            solver.Phonon_qpts_y = 13
            solver.Phonon_qpts_z = 14
            solver.Phonon_path = 'GX'
            solver.Phonon_npoints = 21
            solver.Phonon_acoustic_sum_rule = True
            solver.parallel_cores = 8
            solver.bulk_configuration = Atoms(
                'Si',
                cell=[5.4, 5.4, 5.4],
                pbc=True,
            )

            band_path = {
                'option': 'crystal',
                'path': 'GX',
                'kpoints': [
                    (0.0, 0.0, 0.0),
                    (0.5, 0.0, 0.0),
                ],
                'npoints': 2,
            }
            thermal_data = {
                'integrated_mode_weight': 5.9,
                'excluded_mode_weight': 0.1,
            }
            solver.engine = SimpleNamespace(
                THZ_PER_CM_MINUS_ONE=0.0299792458,
                validate_qe_xc=Mock(
                    return_value='pbe'
                ),
                has_qe_state=Mock(
                    return_value=True
                ),
                resolve_qe_phonon_qpoint_grid=Mock(
                    return_value=(2, 3, 4)
                ),
                build_band_path=Mock(
                    return_value=band_path
                ),
                run_ph=Mock(
                    return_value={'stage': 'ph'}
                ),
                run_q2r=Mock(
                    return_value={'stage': 'q2r'}
                ),
                run_matdyn_band=Mock(
                    return_value={
                        'stage': 'band',
                        'frequencies': {
                            'nqpoints': 2,
                        },
                    }
                ),
                run_matdyn_dos=Mock(
                    return_value={
                        'stage': 'dos',
                        'dos': {
                            'npoints': 2,
                        },
                    }
                ),
                write_matdyn_band_data=Mock(
                    side_effect=(
                        lambda output_file, **kwargs: output_file
                    )
                ),
                write_matdyn_dos_data=Mock(
                    side_effect=(
                        lambda output_file, **kwargs: output_file
                    )
                ),
                calculate_phonon_thermal_properties=Mock(
                    return_value=thermal_data
                ),
                write_phonon_thermal_properties=Mock(
                    side_effect=(
                        lambda output_file, **kwargs: output_file
                    )
                ),
            )
            solver._plot_qe_phonon_results = Mock(
                return_value=Path(
                    solver.struct
                    + '-PHONON-QE-Graph-Phonon.png'
                )
            )

            workflow = solver._phononcalc_qe()

        solver.engine.validate_qe_xc.assert_called_once_with(
            'PBE',
            pseudo_xc='pbe',
        )
        solver.engine.has_qe_state.assert_called_once_with(
            Path(
                solver.struct
                + '-GROUND-QE-Result-State'
            ),
            prefix='nanoworks',
        )
        solver.engine.run_ph.assert_called_once()
        solver.engine.run_q2r.assert_called_once()
        solver.engine.run_matdyn_band.assert_called_once()
        solver.engine.run_matdyn_dos.assert_called_once()
        solver.engine.write_matdyn_band_data.assert_called_once()
        solver.engine.write_matdyn_dos_data.assert_called_once()
        solver._plot_qe_phonon_results.assert_called_once()
        (
            solver.engine.calculate_phonon_thermal_properties
            .assert_called_once_with(
                {
                    'npoints': 2,
                },
                t_min=0.0,
                t_max=600.0,
                t_step=20.0,
            )
        )
        solver.engine.write_phonon_thermal_properties.assert_called_once()
        self.assertEqual(
            solver.engine.run_ph.call_args.kwargs[
                'qpoint_grid'
            ],
            (2, 3, 4),
        )
        self.assertEqual(
            solver.engine.run_matdyn_dos.call_args.kwargs[
                'qpoint_grid'
            ],
            (12, 13, 14),
        )
        self.assertIs(
            solver.engine.run_matdyn_band.call_args.kwargs[
                'band_path'
            ],
            band_path,
        )
        self.assertEqual(
            workflow['ph'],
            {'stage': 'ph'},
        )
        self.assertEqual(
            workflow['dos'],
            {
                'stage': 'dos',
                'dos': {
                    'npoints': 2,
                },
            },
        )
        self.assertEqual(
            workflow['band_data_file'],
            Path(
                solver.struct
                + '-PHONON-QE-Result-Band-THz.dat'
            ),
        )
        self.assertEqual(
            workflow['dos_data_file'],
            Path(
                solver.struct
                + '-PHONON-QE-Result-DOS-THz.dat'
            ),
        )
        self.assertEqual(
            workflow['graph_file'],
            Path(
                solver.struct
                + '-PHONON-QE-Graph-Phonon.png'
            ),
        )
        self.assertIs(
            workflow['thermal_data'],
            thermal_data,
        )
        self.assertEqual(
            workflow['thermal_data_file'],
            Path(
                solver.struct
                + '-PHONON-QE-Result-Thermal-Properties.dat'
            ),
        )

    def test_plot_qe_phonon_results(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(
                DFTSolver
            )
            solver.engine = SimpleNamespace(
                THZ_PER_CM_MINUS_ONE=0.0299792458,
            )
            output_file = (
                Path(tmpdir)
                / 'phonon.png'
            )

            result = solver._plot_qe_phonon_results(
                output_file=output_file,
                band_path={
                    'distances': [0.0, 0.5, 1.0],
                    'special_distances': [0.0, 1.0],
                    'labels': ['G', 'X'],
                },
                frequencies={
                    'frequencies_thz': [
                        [-0.2, 1.0, 2.0],
                        [0.0, 1.5, 2.5],
                        [0.2, 2.0, 3.0],
                    ],
                },
                dos_data={
                    'frequencies_thz': [-0.2, 0.0, 3.0],
                    'dos': [0.0, 0.02, 0.0],
                },
            )

            self.assertEqual(
                result,
                output_file,
            )
            self.assertTrue(
                output_file.is_file()
            )
            self.assertGreater(
                output_file.stat().st_size,
                0,
            )

    def test_plot_qe_phonon_results_rejects_bad_band_shape(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.engine = SimpleNamespace(
            THZ_PER_CM_MINUS_ONE=0.0299792458,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaisesRegex(
                ValueError,
                'band data dimensions',
            ):
                solver._plot_qe_phonon_results(
                    output_file=(
                        Path(tmpdir)
                        / 'bad.png'
                    ),
                    band_path={
                        'distances': [0.0, 1.0],
                        'special_distances': [],
                        'labels': [],
                    },
                    frequencies={
                        'frequencies_thz': [[1.0, 2.0]],
                    },
                    dos_data={
                        'frequencies_thz': [0.0, 1.0],
                        'dos': [0.0, 1.0],
                    },
                )

    def test_qe_phononcalc_requires_ground_state(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            solver = object.__new__(
                DFTSolver
            )
            solver.struct = str(
                Path(tmpdir)
                / 'silicon'
            )
            solver.Mode = 'PW'
            solver.XC_calc = 'PBE'
            solver.Phonon_thermal_calc = False
            solver.engine = SimpleNamespace(
                validate_qe_xc=Mock(
                    return_value='pbe'
                ),
                has_qe_state=Mock(
                    return_value=False
                ),
            )

            with self.assertRaisesRegex(
                FileNotFoundError,
                'ground-state result',
            ):
                solver._phononcalc_qe()

    def test_qe_groundcalc_passes_hybrid_settings_to_scf(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Mode = 'PW'
        solver.Engine = 'QE'
        solver.struct = 'silicon'
        solver.XC_calc = 'HSE06'
        solver.XC_exx_fraction = 0.30
        solver.XC_omega = 0.12
        solver.Ground_calc = True
        solver.Geo_optim = False
        solver.Gamma = False
        solver.Ground_gamma = None
        solver.Spin_calc = False
        solver.bulk_configuration = Atoms(
            'Si',
            cell=[5.4, 5.4, 5.4],
            pbc=True,
        )
        solver.Wavefunction_cutoff = 500.0
        solver.Density_cutoff_ratio = 4.0
        solver.EXX_kpoint_density = None
        solver.EXX_cutoff = None
        solver.Ground_kpts_density = None
        solver.Ground_kpts_x = 2
        solver.Ground_kpts_y = 2
        solver.Ground_kpts_z = 2
        solver.Total_charge = 0.0
        solver.Ground_num_of_bands = None
        solver.Hubbard_U = None
        solver.Occupation = None
        solver.parallel_cores = 1
        solver.config = SimpleNamespace(
            vdW_calc='NONE',
        )
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(
                return_value='hse06'
            ),
            run_scf=Mock(
                return_value={
                    'result': {
                        'total_energy_ev': -10.0,
                        'total_energy_ry': -0.75,
                    },
                }
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.get_qe_pseudo_dir',
                return_value=Path('pseudos'),
            ),
            patch(
                'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                return_value={
                    'Si': 'Si.upf',
                },
            ),
            patch(
                'nanoworks.dftsolve.write_cif',
            ),
            patch(
                'nanoworks.dftsolve.parprint',
            ),
        ):
            solver._groundcalc_qe()

        solver.engine.validate_qe_xc.assert_called_once_with(
            'HSE06',
            pseudo_xc='pbe',
            allow_hybrid=True,
        )
        call = solver.engine.run_scf.call_args.kwargs
        self.assertEqual(
            call['xc_calc'],
            'HSE06',
        )
        self.assertEqual(
            call['exx_fraction'],
            0.30,
        )
        self.assertEqual(
            call['omega'],
            0.12,
        )

    def test_qe_densitycalc_accepts_hybrid_ground_state(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.struct = 'silicon'
        solver.XC_calc = 'HSE06'
        solver.Spin_calc = False
        solver.parallel_cores = 1
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(
                return_value='hse06'
            ),
            run_pp_density=Mock(
                side_effect=RuntimeError(
                    'stop after density validation'
                )
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.parprint',
            ),
            self.assertRaisesRegex(
                RuntimeError,
                'stop after density validation',
            ),
        ):
            solver._densitycalc_qe()

        solver.engine.validate_qe_xc.assert_called_once_with(
            'HSE06',
            pseudo_xc='pbe',
            allow_hybrid=True,
        )
        solver.engine.run_pp_density.assert_called_once()

    def test_qe_spin_densitycalc_dispatches_all_components(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.struct = 'iron'
        solver.XC_calc = 'PBE'
        solver.Spin_calc = True
        solver.parallel_cores = 4
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(
                return_value='pbe'
            ),
            run_pp_density=Mock(
                side_effect=lambda **kwargs: kwargs
            ),
        )

        with patch(
            'nanoworks.dftsolve.parprint',
        ):
            outputs = solver._densitycalc_qe()

        solver.engine.validate_qe_xc.assert_called_once_with(
            'PBE',
            pseudo_xc='pbe',
            allow_hybrid=True,
        )
        self.assertEqual(
            set(outputs),
            {
                'Pseudo-Total',
                'Pseudo-Up',
                'Pseudo-Down',
                'Spin-Density',
            },
        )

        calls = [
            (
                call.kwargs['cube_file'].name,
                call.kwargs['plot_num'],
                call.kwargs['spin_component'],
            )
            for call in (
                solver.engine.run_pp_density.call_args_list
            )
        ]
        self.assertEqual(
            calls,
            [
                (
                    'iron-EDENSITY-QE-Result-Pseudo-Total.cube',
                    0,
                    0,
                ),
                (
                    'iron-EDENSITY-QE-Result-Pseudo-Up.cube',
                    0,
                    1,
                ),
                (
                    'iron-EDENSITY-QE-Result-Pseudo-Down.cube',
                    0,
                    2,
                ),
                (
                    'iron-EDENSITY-QE-Result-Spin-Density.cube',
                    6,
                    None,
                ),
            ],
        )

        for call in solver.engine.run_pp_density.call_args_list:
            self.assertEqual(
                call.kwargs['state_dir'],
                Path('iron-GROUND-QE-Result-State'),
            )
            self.assertEqual(
                call.kwargs['parallel_cores'],
                4,
            )

    def test_qe_soc_densitycalc_dispatches_total_density_only(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.struct = 'wse2'
        solver.XC_calc = 'PBE'
        solver.Spin_calc = False
        solver.SOC_calc = True
        solver.parallel_cores = 2
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(
                return_value='pbe'
            ),
            run_pp_density=Mock(
                side_effect=lambda **kwargs: kwargs
            ),
        )

        with patch(
            'nanoworks.dftsolve.parprint',
        ):
            outputs = solver._densitycalc_qe()

        self.assertEqual(set(outputs), {'Pseudo-Total'})
        call = solver.engine.run_pp_density.call_args
        self.assertTrue(call.kwargs['spin_orbit'])
        self.assertEqual(call.kwargs['plot_num'], 0)
        self.assertIsNone(call.kwargs['spin_component'])

    def test_qe_doscalc_dispatches_hybrid_dos_workflow(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Mode = 'PW'
        solver.SOC_calc = False
        solver.Engine = 'QE'
        solver.struct = 'silicon'
        solver.XC_calc = 'HSE03'
        solver.XC_exx_fraction = 0.28
        solver.XC_omega = 0.15
        solver.Gamma = False
        solver.Ground_gamma = None
        solver.Ground_kpts_density = None
        solver.Ground_kpts_x = 2
        solver.Ground_kpts_y = 2
        solver.Ground_kpts_z = 2
        solver.DOS_kpts_density = None
        solver.DOS_kpts_x = 4
        solver.DOS_kpts_y = 4
        solver.DOS_kpts_z = 4
        solver.DOS_gamma = None
        solver.DOS_integration = 'tetrahedron'
        solver.DOS_width = 0.0
        solver.Occupation = None
        solver.Spin_calc = False
        solver.bulk_configuration = Atoms(
            'Si',
            cell=[5.4, 5.4, 5.4],
            pbc=True,
        )
        solver.Wavefunction_cutoff = 500.0
        solver.Density_cutoff_ratio = 4.0
        solver.EXX_kpoint_density = None
        solver.EXX_cutoff = None
        solver.Total_charge = 0.0
        solver.DOS_num_of_bands = 16
        solver.DOS_npoints = 161
        solver.Energy_min = -8.0
        solver.Energy_max = 8.0
        solver.Hubbard_U = None
        solver.parallel_cores = 1
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(
                return_value='hse03'
            ),
            has_qe_state=Mock(
                return_value=True
            ),
            resolve_qe_occupation=Mock(
                return_value={
                    'occupations': 'tetrahedra',
                }
            ),
            ev_to_rydberg=Mock(
                side_effect=lambda value: value / 13.605693122994
            ),
            run_nscf=Mock(
                side_effect=RuntimeError(
                    'stop after NSCF'
                )
            ),
            run_hybrid_dos=Mock(
                side_effect=RuntimeError(
                    'stop after hybrid DOS'
                )
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.get_qe_pseudo_dir',
                return_value=Path('pseudos'),
            ),
            patch(
                'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                return_value={
                    'Si': 'Si.upf',
                },
            ),
            patch(
                'nanoworks.dftsolve.parprint',
            ),
            self.assertRaisesRegex(
                RuntimeError,
                'stop after hybrid DOS',
            ),
        ):
            solver._doscalc_qe()

        solver.engine.validate_qe_xc.assert_called_once_with(
            'HSE03',
            pseudo_xc='pbe',
            allow_hybrid=True,
        )
        solver.engine.run_nscf.assert_not_called()
        solver.engine.run_hybrid_dos.assert_called_once()
        hybrid_call = solver.engine.run_hybrid_dos.call_args.kwargs
        self.assertEqual(
            hybrid_call['state_dir'],
            Path('silicon-DOS-QE-Result-State'),
        )
        self.assertEqual(
            hybrid_call['emin'],
            -8.0,
        )
        self.assertEqual(
            hybrid_call['emax'],
            8.0,
        )
        self.assertTrue(
            hybrid_call['relative_to_fermi']
        )
        self.assertEqual(hybrid_call['bz_sum'], 'tetrahedra')
        self.assertIsNone(hybrid_call['degauss'])
        self.assertIsNone(hybrid_call['ngauss'])

    def test_qe_bandcalc_dispatches_hybrid_projected_bands(self):
        solver = object.__new__(
            DFTSolver
        )
        solver.Mode = 'PW'
        solver.SOC_calc = False
        solver.struct = 'silicon'
        solver.XC_calc = 'PBE0'
        solver.XC_exx_fraction = 0.32
        solver.XC_omega = None
        solver.Projections = [{'atoms': [0], 'orbital': None}]
        solver.Gamma = False
        solver.Ground_gamma = None
        solver.Ground_kpts_density = None
        solver.Ground_kpts_x = 2
        solver.Ground_kpts_y = 2
        solver.Ground_kpts_z = 2
        solver.Spin_calc = False
        solver.bulk_configuration = Atoms(
            'Si',
            cell=[5.4, 5.4, 5.4],
            pbc=True,
        )
        solver.Band_path = 'GX'
        solver.Band_npoints = 5
        solver.Wavefunction_cutoff = 500.0
        solver.Density_cutoff_ratio = 4.0
        solver.EXX_kpoint_density = None
        solver.EXX_cutoff = None
        solver.Total_charge = 0.0
        solver.Band_num_of_bands = 16
        solver.Hubbard_U = None
        solver.Occupation = None
        solver.parallel_cores = 1
        band_path = {
            'option': 'crystal',
            'kpoints': [
                (0.0, 0.0, 0.0),
                (0.5, 0.0, 0.0),
            ],
            'npoints': 2,
        }
        solver.engine = SimpleNamespace(
            validate_qe_xc=Mock(
                return_value='pbe0'
            ),
            has_qe_state=Mock(
                return_value=True
            ),
            build_band_path=Mock(
                return_value=band_path
            ),
            resolve_qe_kpoint_size=Mock(
                return_value=(2, 2, 2)
            ),
            run_hybrid_bands=Mock(
                side_effect=RuntimeError(
                    'stop after hybrid bands'
                )
            ),
        )

        with (
            patch(
                'nanoworks.dftsolve.get_qe_pseudo_dir',
                return_value=Path('pseudos'),
            ),
            patch(
                'nanoworks.dftsolve.resolve_qe_pseudopotentials',
                return_value={
                    'Si': 'Si.upf',
                },
            ),
            patch(
                'nanoworks.dftsolve.parprint',
            ),
            self.assertRaisesRegex(
                RuntimeError,
                'stop after hybrid bands',
            ),
        ):
            solver._bandcalc_qe()

        solver.engine.validate_qe_xc.assert_called_once_with(
            'PBE0',
            pseudo_xc='pbe',
            allow_hybrid=True,
        )
        solver.engine.resolve_qe_kpoint_size.assert_called_once_with(
            solver.bulk_configuration,
            density=None,
            size=(2, 2, 2),
        )
        solver.engine.run_hybrid_bands.assert_called_once()

        hybrid_call = (
            solver.engine.run_hybrid_bands.call_args.kwargs
        )
        self.assertEqual(
            hybrid_call['state_dir'],
            Path('silicon-BAND-QE-Result-State'),
        )
        self.assertEqual(
            hybrid_call['band_path'],
            band_path,
        )
        self.assertEqual(
            hybrid_call['qpoint_grid'],
            (2, 2, 2),
        )
        self.assertFalse(
            hybrid_call['gamma']
        )
        self.assertTrue(
            hybrid_call['projected_band']
        )
        self.assertEqual(
            hybrid_call['projections'],
            solver.Projections,
        )
        self.assertEqual(
            hybrid_call['projection_prefix'],
            Path('silicon-BAND-QE-Result-Projections'),
        )

if __name__ == '__main__':
    unittest.main()

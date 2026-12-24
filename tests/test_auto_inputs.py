# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import ast
import io
from contextlib import redirect_stdout
from unittest.mock import patch
import tempfile
import unittest
import sys
from pathlib import Path

from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import kptdensity2monkhorstpack
from ase.io import write

from nanoworks.dftsolve import build_auto_input_lines, struct_from_auto, struct_from_file
from nanoworks.cutoffs import EV_PER_RYDBERG


class TestAutoInputs(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def generate(self, atoms, name='sample', overrides=None):
        geometry = self.root / f'{name}.cif'
        write(geometry, atoms)
        struct, config = struct_from_auto(geometry, overrides=overrides,
                                         report_structure=False)
        path = Path(struct + '-CONFIG-NANOWORKS-Input-Auto.py')
        return geometry, path, config

    def test_structure_report_lists_high_symmetry_labels(self):
        geometry = self.root / 'cell.cif'
        write(geometry, bulk('Si', 'diamond', a=5.43))
        input_file = self.root / 'input.py'
        input_file.write_text("Engine = 'QE'\n", encoding='utf-8')
        points = {'G': [0., 0., 0.], 'X': [.5, 0., 0.], 'L': [.5, .5, .5]}
        output = io.StringIO()
        with patch('nanoworks.dftsolve.get_special_points', return_value=points), \
                redirect_stdout(output):
            struct_from_file(input_file, geometry, create_output=False)
        self.assertIn('High-symmetry points: G, X, L', output.getvalue())
        self.assertNotIn(str(points), output.getvalue())

    def test_auto_mesh_uses_reciprocal_density_and_shrinks_for_supercells(self):
        primitive = bulk('Si', 'diamond', a=5.43, cubic=True)
        meshes = []
        for index, atoms in enumerate((primitive, primitive.repeat((2, 1, 1)))):
            _, _, config = self.generate(atoms, f'cell{index}')
            mesh = (config.Ground_kpts_x, config.Ground_kpts_y, config.Ground_kpts_z)
            expected = kptdensity2monkhorstpack(atoms, 3., even=None)
            self.assertEqual(mesh, tuple(expected))
            meshes.append(mesh)
        self.assertLess(meshes[1][0], meshes[0][0])
        self.assertEqual(meshes[1][1:], meshes[0][1:])

    def test_skewed_cell_mesh_and_vacuum_direction(self):
        atoms = bulk('Si', 'diamond', a=5.43)
        _, _, config = self.generate(atoms, 'skewed')
        self.assertEqual((config.Ground_kpts_x, config.Ground_kpts_y, config.Ground_kpts_z),
                         tuple(kptdensity2monkhorstpack(atoms, 3., even=None)))
        _, _, slab = self.generate(Atoms('Si', cell=[5, 5, 20], pbc=True), 'slab')
        self.assertEqual(slab.Ground_kpts_z, 1)
        self.assertEqual(slab.Electrostatic_boundary, 'periodic')

    def test_minimal_generated_input_round_trips_with_the_geometry(self):
        geometry, path, config = self.generate(bulk('Si', 'diamond', a=5.43),
                                              overrides={'Engine': 'QE'})
        text = path.read_text()
        ast.parse(text)
        for keyword in ('Pseudo_family', 'Pseudo_xc', 'EXX_cutoff', 'XC_omega',
                        'Density_cutoff_ratio', 'Geometry_optimizer', 'Mode'):
            self.assertNotIn(keyword + ' =', text)
        self.assertNotIn('import ', text)
        _, loaded = struct_from_file(path, geometry, create_output=False,
                                     report_structure=False)
        self.assertEqual(build_auto_input_lines(config), build_auto_input_lines(loaded))
        self.assertTrue(loaded.Ground_calc and loaded.DOS_calc and loaded.Band_calc)

    def test_qe_auto_uses_selected_upf_hints_and_pins_cutoff_in_saved_input(self):
        import math

        (self.root / 'Si.upf').write_text(
            '<PP_HEADER pseudo_type="NC" wfc_cutoff="20"/>', encoding='utf-8')
        (self.root / 'unused.upf').write_text(
            '<PP_HEADER pseudo_type="NC" wfc_cutoff="200"/>', encoding='utf-8')
        resources = (self.root, {'Si': 'Si.upf', 'He': 'unused.upf'})
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   return_value=resources):
            geometry, path, config = self.generate(bulk('Si', 'diamond', a=5.43),
                                                  overrides={'Engine': 'QE'})
        self.assertEqual(config.Wavefunction_cutoff, math.ceil(20 * EV_PER_RYDBERG))
        self.assertEqual(path.read_text().count('Wavefunction_cutoff ='), 1)
        _, reloaded = struct_from_file(path, geometry, create_output=False,
                                      report_structure=False)
        self.assertEqual(reloaded.Wavefunction_cutoff, config.Wavefunction_cutoff)

    def test_qe_auto_does_not_resolve_resources_for_an_explicit_cutoff(self):
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration') as resources:
            _, _, config = self.generate(bulk('Si', 'diamond', a=5.43),
                                        overrides={'Engine': 'QE', 'Wavefunction_cutoff': 340})
        resources.assert_not_called()
        self.assertEqual(config.Wavefunction_cutoff, 340)

    def test_missing_managed_qe_resources_keep_the_existing_auto_start(self):
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   side_effect=FileNotFoundError('not installed')):
            _, _, config = self.generate(bulk('Si', 'diamond', a=5.43),
                                        overrides={'Engine': 'QE'})
        self.assertEqual(config.Wavefunction_cutoff, 450)

    def test_paw_without_cutoff_hints_keeps_its_family_and_starting_value(self):
        (self.root / 'Si.upf').write_text(
            '<PP_HEADER pseudo_type="PAW" is_ultrasoft="T" is_paw="T"/>',
            encoding='utf-8')
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   return_value=(self.root, {'Si': 'Si.upf'})) as resources:
            _, path, config = self.generate(bulk('Si', 'diamond', a=5.43),
                                            overrides={'Engine': 'QE', 'Pseudo_family': 'jth'})
        self.assertEqual(resources.call_args.args[0].Pseudo_family, 'jth')
        self.assertEqual(config.Pseudo_family, 'jth')
        self.assertEqual(config.Wavefunction_cutoff, 450)
        self.assertIn("Pseudo_family = 'jth'", path.read_text())

    def test_gpaw_auto_does_not_read_qe_datasets(self):
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration') as resources:
            _, _, config = self.generate(bulk('Si', 'diamond', a=5.43))
        resources.assert_not_called()
        self.assertEqual(config.Wavefunction_cutoff, 450)

    def test_qe_auto_revalidates_hybrid_controls_after_selecting_cutoff(self):
        (self.root / 'Si.upf').write_text(
            '<PP_HEADER pseudo_type="NC" wfc_cutoff="50"/>', encoding='utf-8')
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   return_value=(self.root, {'Si': 'Si.upf'})), \
                self.assertRaisesRegex(ValueError, 'EXX_cutoff'):
            self.generate(bulk('Si', 'diamond', a=5.43), overrides={
                'Engine': 'QE', 'XC_calc': 'HSE06', 'EXX_cutoff': 600,
            })

    def test_qe_auto_validates_exchange_against_selected_basis_not_fallback(self):
        (self.root / 'Si.upf').write_text(
            '<PP_HEADER pseudo_type="NC" wfc_cutoff="20"/>', encoding='utf-8')
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   return_value=(self.root, {'Si': 'Si.upf'})):
            _, _, config = self.generate(bulk('Si', 'diamond', a=5.43), overrides={
                'Engine': 'QE', 'XC_calc': 'HSE06', 'EXX_cutoff': 400,
            })
        self.assertLess(config.Wavefunction_cutoff, config.EXX_cutoff)
        self.assertEqual(config.EXX_cutoff, 400)

    def test_qe_auto_reports_missing_species_without_writing_an_input(self):
        with patch('nanoworks.dftsolve.resolve_qe_pseudo_configuration',
                   return_value=(self.root, {})), \
                self.assertRaisesRegex(ValueError, 'Missing pseudopotential mapping for: Si'):
            self.generate(bulk('Si', 'diamond', a=5.43), overrides={'Engine': 'QE'})
        self.assertFalse(list(self.root.rglob('*Input-Auto.py')))

    def test_auto_writer_keeps_a_resolved_cutoff_even_when_equal_to_default(self):
        from nanoworks.dftsolve import DFTConfig

        lines = build_auto_input_lines(DFTConfig(Engine='QE', Wavefunction_cutoff=340))
        self.assertEqual(sum(line.startswith('Wavefunction_cutoff =') for line in lines), 1)

    def test_auto_projection_input_omits_the_inferred_flag_and_round_trips(self):
        projections = [{'atoms': [0], 'orbital': 'p'}]
        geometry, path, config = self.generate(bulk('Si', 'diamond', a=5.43),
            overrides={'Engine': 'QE', 'Projections': projections})
        self.assertTrue(config.Projected_band_plot)
        self.assertNotIn('Projected_band_plot =', path.read_text())
        _, loaded = struct_from_file(path, geometry, create_output=False,
                                     report_structure=False)
        self.assertTrue(loaded.Projected_band_plot)
        self.assertEqual(loaded.Projections, config.Projections)

    def test_explicit_projection_disable_is_saved_even_with_a_nonempty_list(self):
        geometry, path, config = self.generate(bulk('Si', 'diamond', a=5.43),
            overrides={'Engine': 'QE', 'Projections': [{'atoms': [0], 'orbital': 'p'}],
                       'Projected_band_plot': False})
        self.assertFalse(config.Projected_band_plot)
        self.assertIn('Projected_band_plot = False', path.read_text())
        _, loaded = struct_from_file(path, geometry, create_output=False,
                                     report_structure=False)
        self.assertFalse(loaded.Projected_band_plot)

    def test_explicit_projection_auto_choice_survives_generated_input(self):
        geometry, path, _ = self.generate(bulk('Si', 'diamond', a=5.43),
            overrides={'Engine': 'QE', 'Projections': [{'atoms': [0], 'orbital': 'p'}],
                       'Projected_band_plot': None})
        self.assertIn('Projected_band_plot = None', path.read_text())
        _, loaded = struct_from_file(path, geometry, create_output=False,
                                     report_structure=False)
        self.assertTrue(loaded.Projected_band_plot)

    def test_explicit_default_overrides_are_retained_once_and_arrays_are_literals(self):
        overrides = {'Engine': 'QE', 'DOS_calc': False, 'Gamma': True,
                     'Density_cutoff_ratio': None, 'Ground_kpts_x': 7,
                     'Phonon_supercell': [[3, 0, 0], [0, 2, 0], [0, 0, 1]]}
        geometry, path, config = self.generate(bulk('Si', 'diamond', a=5.43),
                                              overrides=overrides)
        text = path.read_text()
        for name in overrides:
            self.assertEqual(text.count(name + ' ='), 1)
        _, loaded = struct_from_file(path, geometry, create_output=False,
                                     report_structure=False)
        self.assertEqual(build_auto_input_lines(config, overrides),
                         build_auto_input_lines(loaded, overrides))
        self.assertFalse(loaded.DOS_calc)
        self.assertEqual(loaded.Ground_kpts_x, 7)

    def test_loading_same_input_after_edit_and_same_name_in_another_folder(self):
        for dirname, cutoff in (('first', 400), ('second', 600), ('first', 500)):
            directory = self.root / dirname
            directory.mkdir(exist_ok=True)
            path = directory / 'input.py'
            path.write_text(f"Engine = 'QE'\nWavefunction_cutoff = {cutoff}\n", encoding='utf-8')
            _, config = struct_from_file(path, None, create_output=False, report_structure=False)
            self.assertEqual(config.Wavefunction_cutoff, cutoff)

    def test_input_local_imports_work_and_search_path_is_restored_on_errors(self):
        (self.root / '_auto_input_helper.py').write_text('cutoff = 525\n', encoding='utf-8')
        path = self.root / 'local.py'
        path.write_text("from _auto_input_helper import cutoff\n"
                        "Engine = 'QE'\nWavefunction_cutoff = cutoff\n", encoding='utf-8')
        before = sys.path[:]
        _, config = struct_from_file(path, None, create_output=False, report_structure=False)
        self.assertEqual(config.Wavefunction_cutoff, 525)
        self.assertEqual(sys.path, before)
        path.write_text("raise RuntimeError('input failed')\n", encoding='utf-8')
        with self.assertRaisesRegex(RuntimeError, 'input failed'):
            struct_from_file(path, None, create_output=False, report_structure=False)
        self.assertEqual(sys.path, before)

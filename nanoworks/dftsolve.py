#!/usr/bin/env python
# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-FileCopyrightText: 2020 Michael Lamparski
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.
# See THIRD_PARTY_NOTICES.md for included third-party attribution.


'''
dftsolve: High-level Wrapper Script for GPAW
More information: $ dftsolve -h
'''

Description = f'''
 Usage:
 $ dftsolve -p <corenumbers> <args>
'''

import sys
import os, glob
import ast
import gc
import importlib.util
import runpy
import json
import hashlib
import math
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

def log_energy_consumption(meter, struct_name, engine):
    """
    Reads pyRAPL results, write energy consumption to a file MPI-safe 
    """
    if meter is None:
        return
        
    from ase.parallel import paropen
    
    meter.end()
    energyresult = meter.result
   
    # pyRAPL may return None for unavailable energy readings.
    duration = energyresult.duration if energyresult.duration is not None else 0.0
    pkg_energy = sum(energyresult.pkg) if energyresult.pkg is not None else 0.0
    dram_energy = sum(energyresult.dram) if energyresult.dram is not None else 0.0
   
    with paropen(
        struct_name
        + f'-ENERGY-{engine}-Log-Energy_consumption.txt',
        'a',
    ) as f1:
        print("Energy measurement:-----------------------------------------", end="\n", file=f1)
        print(1e-6 * duration, " Computation time in seconds", end="\n", file=f1)
        print(1e-6 * pkg_energy, " CPU energy consumption in Joules", end="\n", file=f1)
       
        if energyresult.dram is None:
            print("0.0 DRAM energy consumption in Joules (Hardware domain unsupported)", end="\n", file=f1)
        else:
            print(1e-6 * dram_energy, " DRAM energy consumption in Joules", end="\n", file=f1)
           
        print(2.77777778e-7 * (1e-6 * pkg_energy + 1e-6 * dram_energy), " Total energy consumption in kWh", end="\n", file=f1)

# Parallel execution request.
#
# GPAW runs the whole dftsolve process under MPI.
# Quantum ESPRESSO keeps dftsolve serial and launches the QE
# executable itself under MPI.
def extract_parallel_request():
    parallel = None
    filtered_args = []

    i = 1

    while i < len(sys.argv):
        arg = sys.argv[i]

        if arg in ['-p', '--parallel']:
            if i + 1 >= len(sys.argv):
                print(
                    "Error: -p/--parallel requires an argument"
                )
                sys.exit(1)

            parallel = sys.argv[i + 1]
            i += 2

        elif arg.startswith('--parallel='):
            parallel = arg.split(
                '=',
                1,
            )[1]
            i += 1

        elif arg.startswith('-p') and arg != '-p':
            parallel = arg[2:]
            i += 1

        else:
            filtered_args.append(arg)
            i += 1

    if parallel is not None:
        try:
            parallel = int(parallel)
        except ValueError:
            print(
                "Error: -p/--parallel must be a positive integer"
            )
            sys.exit(1)

        if parallel <= 0:
            print(
                "Error: -p/--parallel must be a positive integer"
            )
            sys.exit(1)

    return parallel, filtered_args


GPAW_STAGE_GROUP_ENV = 'NANOWORKS_GPAW_STAGE_GROUP'
GPAW_CITATION_PARTS_ENV = 'NANOWORKS_GPAW_CITATION_PARTS'
GPAW_EXPECTED_MPI_SIZE_ENV = 'NANOWORKS_GPAW_EXPECTED_MPI_SIZE'
STARTUP_BANNER_ENV = 'NANOWORKS_STARTUP_BANNER_SHOWN'


def build_gpaw_process_command(
    parallel,
    filtered_args,
):
    """Build a fresh GPAW process command for the requested core count."""
    script_path = os.path.abspath(
        __file__
    )

    if parallel is None:
        return [
            sys.executable,
            script_path,
            *filtered_args,
        ]

    if parallel > 1 and os.environ.get('GPAW_MPI_BACKEND') == 'serial':
        raise RuntimeError(
            'GPAW_MPI_BACKEND=serial cannot be used with multiple MPI processes. '
            'Unset it or choose cgpaw or mpi4py.'
        )

    mpi_exe = (
        shutil.which('mpiexec')
        or shutil.which('mpirun')
        or shutil.which('srun')
    )

    if mpi_exe is None:
        raise RuntimeError(
            "mpiexec, mpirun, or srun not found for "
            "parallel GPAW execution."
        )

    flag = (
        '-n'
        if 'srun' in os.path.basename(mpi_exe)
        else '-np'
    )

    if importlib.util.find_spec('gpaw') is None:
        raise RuntimeError(
            "GPAW is not installed in the current Python environment: "
            f"{sys.executable}"
        )
    
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['VECLIB_MAXIMUM_THREADS'] = '1'
    os.environ['NUMEXPR_NUM_THREADS'] = '1'

    return [
        mpi_exe,
        flag,
        str(parallel),
        sys.executable,
        '-m',
        'gpaw',
        'python',
        '--',
        script_path,
    ] + filtered_args


def restart_gpaw_with_mpi(
    parallel,
    filtered_args,
):
    """Restart dftsolve under MPI for the GPAW backend."""
    try:
        cmd = build_gpaw_process_command(
            parallel,
            filtered_args,
        )
    except RuntimeError as exc:
        print(
            'Error: ' + str(exc)
        )
        sys.exit(1)

    print(
        f"Restarting GPAW calculation with "
        f"{parallel} cores: {' '.join(cmd)}"
    )

    sys.stdout.flush()
    
    child_env = os.environ.copy()
    child_env[STARTUP_BANNER_ENV] = '1'
    child_env[GPAW_EXPECTED_MPI_SIZE_ENV] = str(parallel)

    # GPAW chooses its own backend unless the user explicitly selects one.

    os.execvpe(
        cmd[0],
        cmd,
        child_env,
    )


REQUESTED_PARALLEL, FILTERED_ARGS = (
    extract_parallel_request()
)

# argparse must not see Nanoworks' process-count argument.
sys.argv = [
    sys.argv[0],
    *FILTERED_ARGS,
]

import getopt, time
import textwrap
import pickle
import nanoworks
from nanoworks.engine import (
    normalize_engine_name,
    resolve_calculation_stages,
    resolve_initial_magnetic_moments,
    resolve_gpaw_optical_blocks,
    gpaw_soc_eigenstates,
    create_gpaw_dos_calculator,
    validate_gpaw_mpi_world,
    resolve_stage_kpoint_settings,
    load_engine_module,
)
from nanoworks.tableio import table_header
from nanoworks.citations import append_citations
from nanoworks.dft_citations import (
    completed_dft_components, read_citation_parts, write_citation_part,
)
from nanoworks.band_results import write_band_path_table, write_band_energy_tables
from nanoworks.optical import (
    validate_optical_settings, validate_optical_table, run_optical_exports,
    derive_optical_table, write_optical_table, write_optical_summary,
    generate_optical_figures, resolve_optical_occupation,
    optical_engine_occupation, resolve_qe_optical_bands, describe_rpa_broadening,
)
from nanoworks.dos import (
    ensure_gpaw_soc_dos_weights,
    resolve_dos_settings,
    validate_dos_settings,
)
from nanoworks.pseudos import (
    get_qe_pseudo_dir,
    read_upf_has_spin_orbit,
    resolve_qe_pseudopotentials,
    resolve_qe_pseudo_options,
    validate_qe_pseudo_workflow,
)
from nanoworks.occupations import (
    resolve_engine_occupation,
    validate_occupation_settings,
)
from nanoworks.scf import (
    resolve_gpaw_scf_settings,
    resolve_qe_scf_settings,
    validate_scf_settings,
)
from nanoworks.hubbard import normalize_hubbard_u
from nanoworks.cutoffs import validate_cutoff_settings, resolve_qe_cutoff_settings
from nanoworks.electrostatics import (
    resolve_qe_electrostatic_settings,
    validate_electrostatic_settings,
)
from nanoworks.hybrids import (
    get_unsupported_hybrid_stages,
    resolve_hybrid_settings,
    validate_hybrid_stage_support,
    validate_exx_cutoff,
    validate_exx_kpoint_density,
)
from nanoworks.elasticity import (
    fit_cartesian_elastic_tensor,
    normalize_elastic_dimensionality,
    normalize_elastic_normal_axis,
    resolve_elastic_dimensionality,
)
from argparse import ArgumentParser, HelpFormatter
from dataclasses import dataclass, field
from typing import Optional, Dict, List, Any
from ase import *
from ase.spacegroup.symmetrize import check_symmetry
from ase.dft.kpoints import get_special_points
from ase.parallel import paropen, world, parprint, broadcast
from ase.optimize import QuasiNewton
from ase.io import read, write
from ase.calculators.singlepoint import SinglePointCalculator
from ase.eos import calculate_eos
from ase.units import Bohr, GPa, kJ
import matplotlib.pyplot as plt
from ase.constraints import FixSymmetry
from ase.filters import FrechetCellFilter
from ase.io.cif import write_cif
from pathlib import Path
from nanoworks.phonon_results import prepare_gpaw_postprocess_plan, postprocess_gpaw_plan
from nanoworks.phonon_settings import validate_phonon_settings
from nanoworks.phonon_cache import (
    collective_cache_call, force_signature, load_verified_force,
    load_verified_force_constants, save_verified_force_constants,
    save_verified_force, write_array_atomic, write_json_atomic,
)
import numpy as np

DFT_ENGINE_DEFAULTS = {
    'GPAW': {
        'Opt_num_of_bands': 8,
        'XC_calc': 'LDA',
        'Opt_calc_type': 'BSE',
        'Fix_symmetry': False,
        'Phonon_PW_cutoff': 400,
        'Phonon_kpts_x': 3,
        'Phonon_kpts_y': 3,
        'Phonon_kpts_z': 3,
    },
    'QE': {
        'XC_calc': 'PBE',
        'Opt_calc_type': 'RPA',
        'Fix_symmetry': True,
        'Phonon_PW_cutoff': None,
        'Phonon_kpts_x': None,
        'Phonon_kpts_y': None,
        'Phonon_kpts_z': None,
    },
}

@dataclass
class DFTConfig:
    """
    Configuration dataclass to hold all DFT calculation parameters.
    """
    # Engine, mode and calculation flags
    Engine: str = 'GPAW'
    Mode: str = 'PW'
    Ground_calc: bool = False
    Geo_optim: bool = False
    Elastic_calc: bool = False
    DOS_calc: bool = False
    Band_calc: bool = False
    Density_calc: bool = False
    Phonon_calc: bool = False
    Optical_calc: bool = False
    SOC_calc: bool = False
    vdW_calc: str = 'None'
    
    # Geometry optimization parameters
    Geometry_optimizer: str = 'default'
    Geometry_force_tolerance: float = 0.05
    Geometry_max_step: float = 0.1
    Geometry_max_steps: int = 100
    Fix_symmetry: bool = None
    Relax_cell: List[bool] = field(default_factory=lambda: [False, False, False, False, False, False])
    Hydrostatic_pressure: float = 0.0
    
    # Elastic parameters
    Elastic_kpts_density: Optional[float] = None
    Elastic_kpts_x: Optional[int] = None
    Elastic_kpts_y: Optional[int] = None
    Elastic_kpts_z: Optional[int] = None
    Elastic_gamma: Optional[bool] = None
    Elastic_dimensionality: str = 'auto'
    Elastic_normal_axis: str = 'z'
    
    # Ground state parameters
    Wavefunction_cutoff: float = 340
    Density_cutoff_ratio: Optional[float] = None
    Electrostatic_boundary: str = 'periodic'
    Electrostatic_normal_axis: str = 'z'
    Dipole_correction: bool = False
    Ground_num_of_bands: Optional[int] = None
    Ground_gamma: Optional[bool] = None
    Ground_kpts_density: Optional[float] = None
    Ground_kpts_x: int = 5
    Ground_kpts_y: int = 5
    Ground_kpts_z: int = 5
    Ground_gpts_density: Optional[float] = None
    Ground_gpts_x: int = 8
    Ground_gpts_y: int = 8
    Ground_gpts_z: int = 8
    Hubbard_U: Dict = field(default_factory=dict)
    XC_calc: Any = None
    # Optional hybrid (HSE06/HSE03/PBE0/B3LYP/EXX) tuning. When left as None,
    # GPAW's documented defaults for each functional are used (e.g. HSE06 uses
    # omega=0.11 1/Bohr and 25% exact exchange).
    XC_exx_fraction: Optional[float] = None
    XC_omega: Optional[float] = None
    XC_backend: str = 'pw'
    EXX_kpoint_density: Optional[float] = None
    EXX_cutoff: Optional[float] = None
    # Portable SCF controls. Backends translate these intent-level settings
    # to their native convergence, mixing, iteration, and solver parameters.
    SCF_accuracy: str = 'normal'
    SCF_max_steps: Optional[int] = None
    SCF_mixing: Optional[float] = None
    Electronic_solver: str = 'default'
    Occupation_scheme: str = 'fermi-dirac'
    Smearing_width: Optional[float] = 0.05
    # Advanced/legacy pseudopotential overrides. Ordinary QE inputs need
    # only XC_calc and SOC_calc; Nanoworks selects installed PseudoDojo UPFs.
    # GPAW uses its own PAW setup mechanism.
    Pseudo_family: str = 'pseudodojo'
    Pseudo_xc: Optional[str] = None
    Pseudo_relativistic: str = 'scalar'
    Pseudo_accuracy: str = 'standard'
    Pseudo_dir: Optional[str] = None
    Pseudopotentials: Optional[Dict[str, str]] = None
    Spin_calc: bool = False
    Magmom_per_atom: Any = 1.0
    Magmom_single_atom: Optional[List] = None
    Total_charge: float = 0.0
    
    # DOS parameters
    DOS_npoints: int = 501
    DOS_width: float = 0.1
    DOS_integration: str = 'tetrahedron'
    DOS_num_of_bands: Optional[int] = None
    DOS_kpts_density: Optional[float] = None
    DOS_kpts_x: Optional[int] = None
    DOS_kpts_y: Optional[int] = None
    DOS_kpts_z: Optional[int] = None
    DOS_gamma: Optional[bool] = None
    
    # Band structure parameters
    Gamma: bool = True
    Band_path: Optional[str] = None
    Band_npoints: int = 61
    Band_num_of_bands: Optional[int] = None
    Energy_max: float = 5
    Energy_min: float = -5
    Projected_band_plot: bool = False
    Projections: List[Dict[str, Any]] = field(default_factory=list)
    
    # Electron density parameters
    Refine_grid: int = 4
    
    # Phonon parameters
    Phonon_PW_cutoff: Optional[float] = None
    Phonon_kpts_x: Optional[int] = None
    Phonon_kpts_y: Optional[int] = None
    Phonon_kpts_z: Optional[int] = None
    Phonon_supercell: Any = None
    Phonon_displacement: float = 1e-3
    Phonon_path: Optional[str] = None
    Phonon_npoints: int = 61
    Phonon_acoustic_sum_rule: bool = True
    Phonon_qpts_x: int = 20
    Phonon_qpts_y: int = 20
    Phonon_qpts_z: int = 20
    Phonon_thermal_calc: bool = False
    Phonon_T_min: float = 0.0
    Phonon_T_max: float = 1000.0
    Phonon_T_step: float = 10.0
    
    # Optical parameters
    Opt_calc_type: Optional[str] = None
    Opt_shift_en: float = 0.0
    Opt_BSE_valence: Any = None
    Opt_BSE_conduction: Any = None
    Opt_BSE_min_en: float = 0.0
    Opt_BSE_max_en: float = 20.0
    Opt_BSE_num_of_data: int = 1001
    Opt_min_en: Optional[float] = None
    Opt_max_en: Optional[float] = None
    Opt_num_of_data: Optional[int] = None
    Opt_num_of_bands: Optional[int] = None
    Opt_kpts_density: Optional[float] = None
    Opt_kpts_x: Optional[int] = None
    Opt_kpts_y: Optional[int] = None
    Opt_kpts_z: Optional[int] = None
    Opt_gamma: Optional[bool] = None
    Opt_FD_smearing: Optional[float] = None
    Opt_eta: float = 0.05
    Opt_domega0: float = 0.05
    Opt_omega2: float = 5.0
    Opt_cut_of_energy: float = 100
    Opt_nblocks: Any = None
    
    # General parameters
    Localization: str = "en_UK"
    Outdirname: str = ''
    
    # Bulk configuration
    bulk_configuration: Any = None
    
    def __post_init__(self):
        """Initialize default values that depend on other objects."""
        self.Engine = normalize_engine_name(self.Engine)
        self.Elastic_dimensionality = normalize_elastic_dimensionality(
            self.Elastic_dimensionality
        )
        self.Elastic_normal_axis = normalize_elastic_normal_axis(
            self.Elastic_normal_axis
        )

        try:
            engine_defaults = (
                DFT_ENGINE_DEFAULTS[
                    self.Engine
                ]
            )
        except KeyError:
            raise ValueError(
                "Unsupported DFT engine: "
                f"{self.Engine}"
            )

        for name, value in engine_defaults.items():
            if getattr(
                self,
                name,
            ) is None:
                setattr(
                    self,
                    name,
                    value,
                )

        scf_settings = validate_scf_settings(
            accuracy=self.SCF_accuracy,
            max_steps=self.SCF_max_steps,
            mixing=self.SCF_mixing,
            solver=self.Electronic_solver,
        )
        self.SCF_accuracy = scf_settings['accuracy']
        self.SCF_max_steps = scf_settings['max_steps']
        self.SCF_mixing = scf_settings['mixing']
        self.Electronic_solver = scf_settings['solver']
        occupation_settings = validate_occupation_settings(
            scheme=self.Occupation_scheme,
            width=self.Smearing_width,
        )
        self.Occupation_scheme = occupation_settings['scheme']
        self.Smearing_width = occupation_settings['width']
        dos_settings = validate_dos_settings(
            integration=self.DOS_integration,
            width=self.DOS_width,
        )
        self.DOS_integration = dos_settings['integration']
        self.DOS_width = dos_settings['width_ev']
        self.Hubbard_U = normalize_hubbard_u(self.Hubbard_U)
        cutoff_settings = validate_cutoff_settings(
            wavefunction_cutoff=self.Wavefunction_cutoff,
            density_cutoff_ratio=(
                4.0 if self.Engine == 'GPAW' and self.Density_cutoff_ratio is None
                else self.Density_cutoff_ratio
            ),
        )
        self.Wavefunction_cutoff = cutoff_settings['wavefunction_ev']
        self.Density_cutoff_ratio = cutoff_settings['density_ratio']
        electrostatic_settings = validate_electrostatic_settings(
            boundary=self.Electrostatic_boundary,
            normal_axis=self.Electrostatic_normal_axis,
            dipole_correction=self.Dipole_correction,
        )
        self.Electrostatic_boundary = electrostatic_settings['boundary']
        self.Electrostatic_normal_axis = electrostatic_settings['normal_axis']
        self.Dipole_correction = electrostatic_settings['dipole_correction']
        if self.Engine == 'QE':
            resolve_qe_electrostatic_settings(
                boundary=self.Electrostatic_boundary,
                normal_axis=self.Electrostatic_normal_axis,
                dipole_correction=self.Dipole_correction,
            )
        elif (
            self.Electrostatic_boundary != 'periodic'
            or self.Dipole_correction
        ):
            raise NotImplementedError(
                'The GPAW backend does not yet implement non-default '
                'electrostatic settings.'
            )
        hybrid_settings = resolve_hybrid_settings(
            self.XC_calc,
            exx_fraction=self.XC_exx_fraction,
            omega=self.XC_omega,
            engine=self.Engine,
        )
        if hybrid_settings is not None:
            if isinstance(self.XC_calc, dict):
                self.XC_calc = dict(self.XC_calc)
                self.XC_calc['name'] = hybrid_settings['name']
            else:
                self.XC_calc = hybrid_settings['name']
            self.XC_exx_fraction = hybrid_settings['exx_fraction']
            self.XC_omega = hybrid_settings['omega']
        self.EXX_kpoint_density = validate_exx_kpoint_density(
            self.EXX_kpoint_density
        )
        self.EXX_cutoff = validate_exx_cutoff(
            self.EXX_cutoff,
            self.Wavefunction_cutoff,
        )
        explicit_exx_controls = (
            ('EXX_kpoint_density', self.EXX_kpoint_density),
            ('EXX_cutoff', self.EXX_cutoff),
        )
        for control_name, control_value in explicit_exx_controls:
            if control_value is None:
                continue
            if self.Engine != 'QE':
                raise NotImplementedError(
                    f'{control_name} is currently supported by the '
                    'QE backend only.'
                )
            if hybrid_settings is None:
                raise ValueError(
                    f'{control_name} requires XC_calc to be '
                    'HSE06, HSE03, or PBE0 for QE.'
                )
        if (
            self.Engine == 'GPAW'
            and self.SOC_calc
            and self.DOS_calc
            and self.DOS_integration == 'tetrahedron'
        ):
            raise ValueError(
                'GPAW SOC DOS currently requires '
                "DOS_integration = 'smearing'."
            )
        if (self.Engine == 'GPAW' and self.SOC_calc
                and self.Band_calc and self.Projected_band_plot):
            raise NotImplementedError(
                'GPAW SOC projected bands are not supported; scalar projector '
                'weights cannot represent SOC eigenstates.')
        geometry_optimizer = str(
            self.Geometry_optimizer
        ).strip().lower().replace('_', '-')
        geometry_optimizer_aliases = {
            'default': 'default',
            'quasinewton': 'quasi-newton',
            'quasi-newton': 'quasi-newton',
            'bfgs': 'quasi-newton',
            'lbfgs': 'lbfgs',
            'fire': 'fire',
            'gpmin': 'gpmin',
        }
        try:
            self.Geometry_optimizer = geometry_optimizer_aliases[
                geometry_optimizer
            ]
        except KeyError:
            raise ValueError(
                'Geometry_optimizer must be one of: default, '
                'quasi-newton, lbfgs, fire, gpmin.'
            )

        self.Geometry_force_tolerance = float(
            self.Geometry_force_tolerance
        )
        self.Geometry_max_step = float(self.Geometry_max_step)
        geometry_max_steps = self.Geometry_max_steps
        if isinstance(geometry_max_steps, bool):
            raise TypeError(
                'Geometry_max_steps must be a positive integer.'
            )
        self.Geometry_max_steps = int(geometry_max_steps)
        if self.Geometry_force_tolerance <= 0.0:
            raise ValueError(
                'Geometry_force_tolerance must be greater than zero.'
            )
        if self.Geometry_max_step <= 0.0:
            raise ValueError(
                'Geometry_max_step must be greater than zero.'
            )
        if (
            self.Geometry_max_steps != geometry_max_steps
            or self.Geometry_max_steps <= 0
        ):
            raise ValueError(
                'Geometry_max_steps must be a positive integer.'
            )
        try:
            relax_cell = tuple(self.Relax_cell)
        except TypeError as exc:
            raise TypeError(
                'Relax_cell must contain exactly six booleans.'
            ) from exc
        if (
            len(relax_cell) != 6
            or any(not isinstance(value, bool) for value in relax_cell)
        ):
            raise ValueError(
                'Relax_cell must contain exactly six booleans.'
            )
        self.Relax_cell = list(relax_cell)
        self.Hydrostatic_pressure = float(self.Hydrostatic_pressure)
        if not math.isfinite(self.Hydrostatic_pressure):
            raise ValueError('Hydrostatic_pressure must be finite.')
        if self.Hydrostatic_pressure != 0.0 and not any(self.Relax_cell):
            raise ValueError(
                'Hydrostatic_pressure requires at least one enabled '
                'Relax_cell component.'
            )
        if hybrid_settings is not None:
            hybrid_stages = ['ground']
            if self.Geo_optim:
                hybrid_stages.append(
                    'cell-relaxation'
                    if any(self.Relax_cell)
                    else 'geometry'
                )
            hybrid_stage_flags = (
                ('elastic', self.Elastic_calc),
                ('dos', self.DOS_calc),
                ('band', self.Band_calc),
                ('density', self.Density_calc),
                ('phonon', self.Phonon_calc),
                ('optical', self.Optical_calc),
            )
            hybrid_stages.extend(
                stage
                for stage, enabled in hybrid_stage_flags
                if enabled
            )
            validate_hybrid_stage_support(
                self.XC_calc,
                self.Engine,
                hybrid_stages,
            )
        self.Pseudo_family = str(self.Pseudo_family).strip().lower()
        self.Pseudo_xc = None if self.Pseudo_xc is None else str(self.Pseudo_xc).strip().lower()
        self.Pseudo_relativistic = str(
            self.Pseudo_relativistic
        ).strip().lower()
        self.Pseudo_accuracy = str(self.Pseudo_accuracy).strip().lower()

        for name in ('Pseudo_family', 'Pseudo_accuracy'):
            if not getattr(self, name):
                raise ValueError(f'{name} cannot be empty.')
        if self.Pseudo_xc == '':
            raise ValueError('Pseudo_xc cannot be empty.')

        if self.Pseudo_relativistic not in ('scalar', 'full'):
            raise ValueError(
                "Pseudo_relativistic must be 'scalar' or 'full'."
            )

        if self.Engine == 'QE':
            pseudo_options = resolve_qe_pseudo_options(
                xc_calc=self.XC_calc,
                spin_orbit=self.SOC_calc,
                family=self.Pseudo_family,
                xc=self.Pseudo_xc,
                relativistic=self.Pseudo_relativistic,
                accuracy=self.Pseudo_accuracy,
            )
            self.Pseudo_family = pseudo_options['family']
            self.Pseudo_xc = pseudo_options['xc']
            self.Pseudo_relativistic = pseudo_options['relativistic']
            self.Pseudo_accuracy = pseudo_options['accuracy']
            validate_qe_pseudo_workflow(self)
        elif self.Pseudo_xc is None:
            self.Pseudo_xc = 'pbe'

        if self.Engine == 'QE' and self.SOC_calc:
            # The shared QE pseudo resolver already selected 'full'.
            if self.Spin_calc:
                raise NotImplementedError(
                    'QE magnetic spin-orbit workflows are not supported '
                    'yet. Set Spin_calc = False.'
                )

            if hybrid_settings is not None:
                raise NotImplementedError(
                    'QE hybrid spin-orbit workflows are not supported yet.'
                )

            unsupported_soc_stages = [
                name
                for name, enabled in (
                    ('elastic', self.Elastic_calc),
                    ('phonon', self.Phonon_calc),
                    ('optical', self.Optical_calc),
                )
                if enabled
            ]

            if unsupported_soc_stages:
                raise NotImplementedError(
                    'QE spin-orbit workflows are not supported yet for: '
                    + ', '.join(unsupported_soc_stages)
                    + '.'
                )

        if (
            self.Pseudopotentials is not None
            and not isinstance(self.Pseudopotentials, dict)
        ):
            raise TypeError(
                'Pseudopotentials must be a symbol-to-filename mapping.'
            )
        if self.Phonon_supercell is None:
            self.Phonon_supercell = np.diag([2, 2, 2])
        if self.Phonon_calc:
            phonon_settings, _ = validate_phonon_settings(self, validate_structure=False)
            for name, value in phonon_settings.items():
                setattr(self, name, value)
        if self.Opt_BSE_valence is None:
            self.Opt_BSE_valence = range(0, 3)
        if self.Opt_BSE_conduction is None:
            self.Opt_BSE_conduction = range(4, 7)
        if self.Opt_min_en is None:
            self.Opt_min_en = self.Opt_BSE_min_en
        if self.Opt_max_en is None:
            self.Opt_max_en = self.Opt_BSE_max_en
        if self.Opt_num_of_data is None:
            self.Opt_num_of_data = self.Opt_BSE_num_of_data
        
        if self.Optical_calc:
            for name, value in validate_optical_settings(self).items():
                setattr(self, name, value)

        sanitized_projections = []
        
        for idx, proj in enumerate(self.Projections):
            if isinstance(proj, dict):
                # Fill missing projection options.
                safe_proj = {
                    'atoms': proj.get('atoms', []),
                    'orbital': proj.get('orbital', None),
                    'color': proj.get('color', 'blue'),  # Default to blue if missing
                    'label': proj.get('label', f"Proj-{idx+1}") # Default label if missing
                }
                if proj.get('j') is not None:
                    if self.Engine != 'QE' or not self.SOC_calc:
                        raise NotImplementedError(
                            "Projections 'j' requires the QE backend "
                            'with SOC_calc = True.'
                        )
                    safe_proj['j'] = proj['j']
                sanitized_projections.append(safe_proj)
        
        # Store the normalized projections.
        self.Projections = sanitized_projections


def resolve_qe_pseudo_configuration(config, atoms):
    """Translate portable pseudopotential settings to QE resources."""
    validate_qe_pseudo_workflow(config)
    options = resolve_qe_pseudo_options(
        xc_calc=config.XC_calc,
        spin_orbit=config.SOC_calc,
        family=config.Pseudo_family,
        xc=config.Pseudo_xc,
        relativistic=config.Pseudo_relativistic,
        accuracy=config.Pseudo_accuracy,
    )
    pseudo_dir = config.Pseudo_dir
    if pseudo_dir is None:
        pseudo_dir = get_qe_pseudo_dir(**options)

    pseudopotentials = config.Pseudopotentials
    if pseudopotentials is None:
        pseudopotentials = resolve_qe_pseudopotentials(
            atoms,
            **options,
        )

    elif config.SOC_calc:
        validate_qe_soc_pseudopotentials(
            pseudopotentials,
            pseudo_dir,
        )

    return pseudo_dir, pseudopotentials


def validate_qe_soc_pseudopotentials(pseudopotentials, pseudo_dir):
    """Require spin-orbit data in every user-supplied QE UPF file."""
    for symbol, filename in pseudopotentials.items():
        path = Path(filename).expanduser()

        if not path.is_absolute():
            path = Path(pseudo_dir).expanduser() / path

        try:
            has_spin_orbit = read_upf_has_spin_orbit(path)
        except (FileNotFoundError, ValueError) as exc:
            raise ValueError(
                f"QE SOC could not validate the pseudopotential for "
                f"{symbol}: {exc}"
            ) from exc

        if not has_spin_orbit:
            raise ValueError(
                'QE SOC requires fully relativistic pseudopotentials; '
                f"'{path}' for {symbol} has has_so=F."
            )


def _spacegroup_label(atoms, symprec=1e-2):
    """Report the input structure's symmetry without standard-setting operations."""
    symmetry = check_symmetry(atoms, symprec=symprec, verbose=False)
    if symmetry is None:
        raise RuntimeError('Spacegroup not found')
    # Older ASE/spglib combinations return a dictionary. New datasets use
    # attributes; their dictionary interface is deprecated.
    if isinstance(symmetry, dict):
        symbol, number = symmetry['international'], symmetry['number']
    else:
        symbol, number = symmetry.international, symmetry.number
    return f'{symbol} (No. {number})'


def _load_qe_ground_reference(struct, engine):
    """Read the newest ground-state log, including completed relax workflows."""
    outputs = [Path(struct + f'-GROUND-QE-Log-{label}.txt')
               for label in ('SCF', 'RELAX', 'VC-RELAX')]
    outputs = [path for path in outputs if path.is_file()]
    if not outputs:
        return None
    latest = max(outputs, key=lambda path: path.stat().st_mtime_ns)
    return engine.parse_pw_output(latest)


def _resolve_qe_spectral_reference(engine, primary_result, fallback_result=None):
    """Choose one energy zero for QE spectral stages, preferring ground SCF.

    The DOS NSCF may report a different Fermi level after a changed mesh or
    occupation method. Use the same ground reference as the band export when
    available, falling back to the stage result for standalone workflows.
    """
    for result in (primary_result, fallback_result):
        if result is None:
            continue
        try:
            return engine.resolve_qe_band_reference(result)
        except (KeyError, TypeError, ValueError):
            continue
    raise ValueError('No usable QE spectral energy reference was found.')


def ase_scalar_pressure_from_gpa(pressure_gpa):
    """Convert the portable GPa pressure to ASE's eV/Angstrom^3 unit."""
    pressure_gpa = float(pressure_gpa)
    if not math.isfinite(pressure_gpa):
        raise ValueError('Hydrostatic_pressure must be finite.')
    return pressure_gpa * GPa

class RawFormatter(HelpFormatter):
    """To print Description variable with argparse"""
    def _fill_text(self, text, width, indent):
        return "\n".join([textwrap.fill(line, width) for line in textwrap.indent(textwrap.dedent(text), indent).splitlines()])

def parse_dft_overrides(assignments=None, engine=None):
    """Parse CLI keyword values as literals, never as executable code."""
    overrides = {}
    for assignment in assignments or ():
        name, separator, expression = assignment.partition('=')
        name, expression = name.strip(), expression.strip()
        if not separator or not expression:
            raise ValueError('--set requires Keyword=value.')
        if name not in DFTConfig.__dataclass_fields__:
            raise ValueError(f'Unknown dftsolve keyword: {name}')
        try:
            value = ast.literal_eval(expression)
        except (ValueError, SyntaxError) as exc:
            if expression.isidentifier() and expression not in {'true', 'false', 'null'}:
                value = expression
            else:
                raise ValueError(
                    f'Invalid literal for {name}; use numbers, True/False, '
                    'None, quoted strings, lists, or dictionaries.'
                ) from exc
        field_type = DFTConfig.__dataclass_fields__[name].type
        if (field_type in (bool, Optional[bool])
                and not isinstance(value, bool)
                and not (field_type == Optional[bool] and value is None)):
            raise ValueError(f'{name} requires True or False.')
        try:
            json.dumps(value, allow_nan=False)
        except (TypeError, ValueError) as exc:
            raise ValueError(f'{name} must be a finite JSON-compatible literal.') from exc
        overrides[name] = value
    if 'Engine' in overrides:
        if not isinstance(overrides['Engine'], str):
            raise ValueError('Engine must be GPAW or QE.')
        overrides['Engine'] = overrides['Engine'].strip().upper()
        if overrides['Engine'] not in {'GPAW', 'QE'}:
            raise ValueError('Engine must be GPAW or QE.')
    if engine is not None:
        engine = engine.strip().upper()
        if engine not in {'GPAW', 'QE'}:
            raise ValueError('Engine must be GPAW or QE.')
        if 'Engine' in overrides and overrides['Engine'] != engine:
            raise ValueError('--engine conflicts with --set Engine.')
        overrides['Engine'] = engine
    return overrides


def struct_from_file(
    inputfile,
    geometryfile,
    create_output=True,
    report_structure=True,
    overrides=None,
):
    """Load variables from parse function and return DFTConfig instance."""
    input_path = Path(inputfile)
    source_tree = ast.parse(
        input_path.read_text(encoding='utf-8'),
        filename=str(input_path),
    )
    assigned_names = set()

    for node in source_tree.body:
        if isinstance(node, ast.Assign):
            targets = node.targets
        elif isinstance(node, ast.AnnAssign):
            targets = [node.target]
        else:
            continue

        for target in targets:
            if isinstance(target, ast.Name) and not target.id.startswith('_'):
                assigned_names.add(target.id)

    unknown_names = sorted(
        assigned_names
        - set(DFTConfig.__dataclass_fields__)
    )

    if unknown_names:
        raise ValueError(
            "Unknown dftsolve keyword(s): "
            + ', '.join(unknown_names)
        )

    # Read this exact file afresh; module-name caching can otherwise reuse
    # stale settings from an earlier run or another input with the same name.
    search_path = sys.path[:]
    try:
        sys.path.insert(0, str(Path(inputfile).resolve().parent))
        config_dict = runpy.run_path(str(Path(inputfile).resolve()))
    finally:
        sys.path[:] = search_path

    
    config_values = {k: v for k, v in config_dict.items() if k in DFTConfig.__dataclass_fields__}
    config_values.update(overrides or {})
    config = DFTConfig(**config_values)
    config._cli_overrides = dict(overrides or {})
    
    # If there is a CIF input, use it. Otherwise use the bulk configuration provided above.
    if geometryfile is None:
        if config.Outdirname != '':
            struct = config.Outdirname
        else:
            struct = 'results' # All files will get their names from this file
    else:
        struct = Path(geometryfile).stem
        config.bulk_configuration = read(geometryfile, index='-1')
        if report_structure:
            parprint("Number of atoms imported from CIF file:"+str(config.bulk_configuration.get_global_number_of_atoms()))
            parprint("Spacegroup of CIF file:",_spacegroup_label(config.bulk_configuration, symprec=1e-2))
            parprint("Special Points usable for this spacegroup:",get_special_points(config.bulk_configuration.get_cell()))

    # Validate the final structure after any geometry-file override, before output or SCFs.
    if config.Phonon_calc:
        validate_phonon_settings(config)

    # Output directory
    input_dir = Path(inputfile).parent
    if config.Outdirname != '':
        structpath = input_dir / config.Outdirname
    else:
        structpath = input_dir / struct

    if create_output and not os.path.isdir(structpath):
        os.makedirs(structpath, exist_ok=True)
    struct = os.path.join(str(structpath), struct)
    return struct, config

def build_auto_input_lines(config, overrides=None):
    """Write a compact input while retaining nondefault values and overrides."""
    defaults = DFTConfig(Engine=config.Engine)
    explicit = set(overrides or {})

    def literal(value):
        if isinstance(value, np.ndarray):
            return literal(value.tolist())
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, (list, tuple, range)):
            return [literal(item) for item in value]
        if isinstance(value, dict):
            return {key: literal(item) for key, item in value.items()}
        return value

    lines = [
        '# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin',
        '# SPDX-License-Identifier: MIT',
        '# See LICENSE.md in the project root for license terms.',
        '',
        '# Generated starting settings; check numerical convergence.',
        f'Engine = {config.Engine!r}',
    ]
    for name in DFTConfig.__dataclass_fields__:
        if name in ('Engine', 'bulk_configuration'):
            continue
        value = literal(getattr(config, name))
        default = literal(getattr(defaults, name))
        if name in explicit or value != default:
            lines.append(f'{name} = {value!r}')
    lines.extend(['', '# Supply the geometry with dftsolve -g <structure.cif>.'])
    return lines


def struct_from_auto(
    geometryfile,
    write_output=True,
    report_structure=True,
    overrides=None,
):
    """Generate configuration automatically from geometry file."""
    struct_path = Path(geometryfile)
    struct_name = struct_path.stem
    
    # Generate Auto Config
    atoms = read(geometryfile)
    config = SimpleNamespace()
    config.Mode = 'PW'
    config.Ground_calc = True
    config.XC_calc = 'PBE'
    config.Wavefunction_cutoff = 450
    config.Gamma = True
    
    # ---------------------------------------------------------
    # 1. Magnetism Detection
    # ---------------------------------------------------------
    mag_elements = ['Cr', 'Mn', 'Fe', 'Co', 'Ni']
    symbols = set(atoms.get_chemical_symbols())
    
    if any(s in mag_elements for s in symbols):
        config.Spin_calc = True
        config.Magmom_per_atom = 2.0 

    # ---------------------------------------------------------
    # 2. Dimensionality & K-points (Vacuum detection)
    # ---------------------------------------------------------
    # Use one k-point along detected vacuum directions.
    # Treat axes longer than 12 Å with an occupied span below half the cell length as vacuum directions.
    
    atoms_an = atoms.copy()
    atoms_an.center() # Center atoms to get correct span
    positions = atoms_an.get_positions()
    if len(atoms) > 0:
        spans = np.max(positions, axis=0) - np.min(positions, axis=0)
    else:
        spans = np.zeros(3)
    cell_lengths = atoms.cell.lengths()
    
    # Target density (pts/A^-1)
    target_density = 3.0
    from ase.calculators.calculator import kptdensity2monkhorstpack
    kpts = kptdensity2monkhorstpack(atoms, target_density, even=None).tolist()
    
    is_vacuum = [False, False, False]
    
    for i in range(3):
        if cell_lengths[i] > 12.0 and spans[i] < (cell_lengths[i] * 0.5):
            is_vacuum[i] = True
            kpts[i] = 1
            
    config.Ground_kpts_x = kpts[0]
    config.Ground_kpts_y = kpts[1]
    config.Ground_kpts_z = kpts[2]
    config.Ground_kpts_density = None # Use explicit kpts
    
    config.DOS_calc = True
    config.Band_calc = True
    
    config.bulk_configuration = atoms
    config_values = vars(config).copy()
    config_values.update(overrides or {})
    config = DFTConfig(**config_values)
    config._cli_overrides = dict(overrides or {})
    if config.Phonon_calc:
        validate_phonon_settings(config)
    
    input_dir = struct_path.parent
    structpath = input_dir / (config.Outdirname or struct_name)
    
    if write_output and not os.path.isdir(structpath):
        os.makedirs(structpath, exist_ok=True)
    struct = os.path.join(str(structpath), struct_name)
    
    # Write input file for future use
    input_filename = (
        struct
        + '-CONFIG-NANOWORKS-Input-Auto.py'
    )
    if write_output:
        Path(input_filename).write_text(
            '\n'.join(build_auto_input_lines(config, overrides)) + '\n',
            encoding='utf-8',
        )

    if report_structure:
        parprint(f"Auto-configured for {struct_name}: {config.Engine}, {config.XC_calc}, {config.Wavefunction_cutoff}eV, Spin={config.Spin_calc}")
        parprint(f"Geometry analysis: Cell {cell_lengths}, Spans {spans}")
        parprint(f"Possible vacuum directions (auto heuristic): {is_vacuum}")
        if config.Ground_kpts_density is not None:
            parprint(f"Ground k-point density: {config.Ground_kpts_density} "
                     "(overrides the explicit mesh)")
        else:
            selected_mesh = [config.Ground_kpts_x, config.Ground_kpts_y,
                             config.Ground_kpts_z]
            parprint(f"Ground k-point mesh: {selected_mesh}")
        if write_output:
            parprint(f"Generated input file: {input_filename}")
    
    return struct, config

def autoscale_y(ax, margin=0.1):
    """
    Automatically scales the Y-axis of a matplotlib ax based on the visible X-limits.
    """
    import numpy as np

    def get_bottom_top(line):
        xd = np.asarray(line.get_xdata())
        yd = np.asarray(line.get_ydata())

        lo, hi = ax.get_xlim()

        mask = (xd > lo) & (xd < hi)
        y_displayed = yd[mask]

        # Skip empty visible ranges.
        if len(y_displayed) == 0:
            return np.nan, np.nan

        h = np.max(y_displayed) - np.min(y_displayed)
        bot = np.min(y_displayed) - margin * h
        top = np.max(y_displayed) + margin * h
        return bot, top

    lines = ax.lines
    bot_top = [get_bottom_top(line) for line in lines]

    # Filter out empty/invalid bounds
    bot_top = [bt for bt in bot_top if not np.isnan(bt[0])]

    if len(bot_top) > 0:
        bots, tops = zip(*bot_top)
        ax.set_ylim(min(bots), max(tops))

def _run_gpaw_geometry_optimizer(optimizer, force_tolerance, max_steps):
    """Stop the workflow when the requested geometry remains unconverged."""
    if not optimizer.run(fmax=force_tolerance, steps=max_steps):
        raise RuntimeError(
            f'GPAW geometry optimization did not converge within {max_steps} steps. '
            'Inspect the optimization log and trajectory before continuing.'
        )


def _wrap_gpaw_dispersion(calculator, vdw_calc, xc_calc):
    """Retain the configured dispersion in derived force/stress stages."""
    if str(vdw_calc).strip().upper() == 'D3':
        from ase.calculators.dftd3 import DFTD3
        return DFTD3(dft=calculator, xc=xc_calc)
    return calculator


def _gpaw_saved_reference_atoms(calculator, spin_polarized, input_atoms=None):
    """Restore saved geometry/spin while preserving compatible isotope masses."""
    atoms = calculator.get_atoms()
    if input_atoms is not None:
        if atoms.get_chemical_symbols() != input_atoms.get_chemical_symbols():
            raise ValueError('Saved GPAW state atom count or element order differs from the input.')
        if input_atoms.has('masses'):
            atoms.set_masses(input_atoms.get_masses())
    if calculator.get_number_of_spins() != (2 if spin_polarized else 1):
        raise ValueError('GPAW ground-state spin channels do not match Spin_calc.')
    if spin_polarized:
        atoms.set_initial_magnetic_moments(calculator.get_magnetic_moments())
    return atoms


def _elastic_cache_signature(settings):
    """Bind cached stresses to the reference state and deformation model."""
    encoded = json.dumps(settings, sort_keys=True, allow_nan=False).encode('utf-8')
    return hashlib.sha256(encoded).hexdigest()


def _elastic_cache_matches(systems, signature):
    """Legacy, stale and nonfinite deformation records are not reusable."""
    return bool(systems) and all(
        atoms.info.get('nanoworks_elastic_signature') == signature
        and np.isfinite(atoms.get_stress()).all()
        and np.isfinite(atoms.get_potential_energy())
        for atoms in systems
    )


def _validate_gpaw_elastic_fit(constants, fit_info):
    """Require finite constants and enough rank to determine every fit parameter."""
    coefficients = np.asarray(fit_info[0], dtype=float)
    values = np.asarray(constants, dtype=float)
    if (
        coefficients.size == 0
        or not np.all(np.isfinite(coefficients))
        or not np.all(np.isfinite(values))
    ):
        raise RuntimeError('Elastic fit returned non-finite or missing coefficients.')
    rank = int(fit_info[2])
    if rank < coefficients.size:
        raise RuntimeError(
            f'Elastic fit is underdetermined: rank {rank} for '
            f'{coefficients.size} independent constants.'
        )


def _validate_elastic_strain_coverage(reference, systems, strain_matrices, names):
    """Require both sides of every requested strain direction before fitting."""
    deformations = [
        np.linalg.solve(np.asarray(reference.cell), np.asarray(atoms.cell)) - np.eye(3)
        for atoms in systems
    ]
    for matrix, name in zip(strain_matrices, names):
        matrix = np.asarray(matrix)
        values = []
        for deformation in deformations:
            amplitude = np.sum(deformation * matrix) / np.sum(matrix * matrix)
            if np.allclose(deformation, amplitude * matrix, rtol=0, atol=1e-8):
                values.append(amplitude)
        if not (any(value < -1e-12 for value in values)
                and any(value > 1e-12 for value in values)):
            raise RuntimeError(
                f'Elastic strain {name} lacks valid positive and negative deformations. '
                'Inspect the failed strain calculations before fitting the tensor.'
            )


def _write_elastic_cache(path, systems):
    """Publish a complete trajectory without truncating an earlier cache."""
    import tempfile

    path = Path(path)
    descriptor, name = tempfile.mkstemp(
        prefix=path.name + '.', suffix='.traj', dir=path.parent,
    )
    os.close(descriptor)
    temporary = Path(name)
    try:
        # Called on the root rank through collective_cache_call.
        write(temporary, systems, format='traj', parallel=False)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _freeze_elastic_calculator(atoms, stress):
    """Keep strain results without retaining each GPAW wave-function state."""
    energy = atoms.get_potential_energy()
    forces = atoms.get_forces()
    if not all(np.all(np.isfinite(value)) for value in (energy, stress, forces)):
        raise RuntimeError('Elastic deformation returned non-finite energy, stress or forces.')
    atoms.calc = SinglePointCalculator(
        atoms,
        energy=energy,
        stress=stress,
        forces=forces,
    )


class dftsolve:
    """
    The dftsolve class is a high-level interaction script for GPAW calculations.
    It handles various types of calculations such as ground state, structure optimization,
    elastic properties, density of states, band structure, density, and optical properties.
    The class takes input parameters from a DFTConfig instance and performs the calculations
    accordingly.
    """
    def __init__(
        self,
        struct: str,
        config: DFTConfig,
        parallel_cores: int = 1,
    ):
        """Initialize dftsolve with struct path and configuration.
        
        Args:
            struct: Path to structure files
            config: DFTConfig instance containing all calculation parameters
        """
        self.struct = struct
        self.config = config
        
        # Expose configuration attributes to the calculation methods.
        self.Engine = config.Engine
        if config.Phonon_calc:
            validate_phonon_settings(config)
        if config.Optical_calc:
            validate_optical_settings(config)
        self.engine = load_engine_module(self.Engine)
        portable_scf = {
            'accuracy': config.SCF_accuracy,
            'max_steps': config.SCF_max_steps,
            'mixing': config.SCF_mixing,
            'solver': config.Electronic_solver,
        }

        if self.Engine == 'GPAW':
            self.scf_settings = resolve_gpaw_scf_settings(
                **portable_scf
            )
            mixer_beta = self.scf_settings['mixing']
            self.scf_mixer = (
                self.engine.create_default_mixer()
                if mixer_beta is None
                else self.engine.create_mixer(mixer_beta)
            )
        else:
            self.scf_settings = resolve_qe_scf_settings(
                **portable_scf
            )
            self.scf_mixer = None

        self.parallel_cores = int(
            parallel_cores
        )
        self.Mode = config.Mode
        self.Ground_calc = config.Ground_calc
        self.Geo_optim = config.Geo_optim
        self.Elastic_calc = config.Elastic_calc
        self.DOS_calc = config.DOS_calc
        self.Band_calc = config.Band_calc
        self.Density_calc = config.Density_calc
        self.Optical_calc = config.Optical_calc
        self.SOC_calc = config.SOC_calc
        self.vdW_calc = config.vdW_calc
        self.Geometry_optimizer = config.Geometry_optimizer
        self.Geometry_force_tolerance = config.Geometry_force_tolerance
        self.Geometry_max_step = config.Geometry_max_step
        self.Geometry_max_steps = config.Geometry_max_steps
        self.Fix_symmetry = config.Fix_symmetry
        self.Relax_cell = config.Relax_cell
        self.Hydrostatic_pressure = config.Hydrostatic_pressure
        self.Elastic_kpts_density = config.Elastic_kpts_density
        self.Elastic_kpts_x = config.Elastic_kpts_x
        self.Elastic_kpts_y = config.Elastic_kpts_y
        self.Elastic_kpts_z = config.Elastic_kpts_z
        self.Elastic_gamma = config.Elastic_gamma
        self.Elastic_dimensionality = config.Elastic_dimensionality
        self.Elastic_normal_axis = config.Elastic_normal_axis
        self.Wavefunction_cutoff = config.Wavefunction_cutoff
        self.Density_cutoff_ratio = config.Density_cutoff_ratio
        self.Electrostatic_boundary = config.Electrostatic_boundary
        self.Electrostatic_normal_axis = config.Electrostatic_normal_axis
        self.Dipole_correction = config.Dipole_correction
        self.Ground_gamma = config.Ground_gamma
        self.Ground_kpts_density = config.Ground_kpts_density
        self.Ground_kpts_x = config.Ground_kpts_x
        self.Ground_kpts_y = config.Ground_kpts_y
        self.Ground_kpts_z = config.Ground_kpts_z
        self.Ground_gpts_density = config.Ground_gpts_density
        self.Ground_gpts_x = config.Ground_gpts_x
        self.Ground_gpts_y = config.Ground_gpts_y
        self.Ground_gpts_z = config.Ground_gpts_z
        self.Hubbard_U = config.Hubbard_U
        self.XC_calc = config.XC_calc
        self.XC_exx_fraction = getattr(config, 'XC_exx_fraction', None)
        self.XC_omega = getattr(config, 'XC_omega', None)
        self.XC_backend = getattr(config, 'XC_backend', 'pw')
        self.EXX_kpoint_density = config.EXX_kpoint_density
        self.EXX_cutoff = config.EXX_cutoff
        # Fermi level (eV) of the converged ground state. Stored here so that
        # the DOS and band methods can reference hybrid eigenvalues correctly
        # instead of hard-coding 0.0 eV.
        self.Ground_fermi_level = None
        self.SCF_accuracy = config.SCF_accuracy
        self.SCF_max_steps = config.SCF_max_steps
        self.SCF_mixing = config.SCF_mixing
        self.Electronic_solver = config.Electronic_solver
        self.Ground_num_of_bands = config.Ground_num_of_bands
        self.Occupation_scheme = config.Occupation_scheme
        self.Smearing_width = config.Smearing_width
        self.Occupation = resolve_engine_occupation(
            config.Engine,
            scheme=config.Occupation_scheme,
            width=config.Smearing_width,
        )
        self.Pseudo_family = config.Pseudo_family
        self.Pseudo_xc = config.Pseudo_xc
        self.Pseudo_relativistic = config.Pseudo_relativistic
        self.Pseudo_accuracy = config.Pseudo_accuracy
        self.Pseudo_dir = config.Pseudo_dir
        self.Pseudopotentials = config.Pseudopotentials
        self.Spin_calc = config.Spin_calc
        self.Magmom_per_atom = config.Magmom_per_atom
        self.Magmom_single_atom = config.Magmom_single_atom
        self.Total_charge = config.Total_charge
        self.DOS_npoints = config.DOS_npoints
        self.DOS_width = config.DOS_width
        self.DOS_integration = config.DOS_integration
        self.DOS_kpts_density = config.DOS_kpts_density
        self.DOS_kpts_x = config.DOS_kpts_x
        self.DOS_kpts_y = config.DOS_kpts_y
        self.DOS_kpts_z = config.DOS_kpts_z
        self.DOS_gamma = config.DOS_gamma
        self.DOS_num_of_bands = config.DOS_num_of_bands
        self.Gamma = config.Gamma
        self.Band_path = config.Band_path
        self.Projected_band_plot = config.Projected_band_plot
        self.Projections = config.Projections
        self.Band_npoints = config.Band_npoints
        self.Band_num_of_bands = config.Band_num_of_bands
        self.Energy_max = config.Energy_max
        self.Energy_min = config.Energy_min
        self.Refine_grid = config.Refine_grid
        self.Phonon_PW_cutoff = config.Phonon_PW_cutoff
        self.Phonon_kpts_x = config.Phonon_kpts_x
        self.Phonon_kpts_y = config.Phonon_kpts_y
        self.Phonon_kpts_z = config.Phonon_kpts_z
        self.Phonon_supercell = config.Phonon_supercell
        self.Phonon_displacement = config.Phonon_displacement
        self.Phonon_path = config.Phonon_path
        self.Phonon_npoints = config.Phonon_npoints
        self.Phonon_acoustic_sum_rule = config.Phonon_acoustic_sum_rule
        self.Phonon_qpts_x = config.Phonon_qpts_x
        self.Phonon_qpts_y = config.Phonon_qpts_y
        self.Phonon_qpts_z = config.Phonon_qpts_z
        self.Phonon_thermal_calc = config.Phonon_thermal_calc
        self.Phonon_T_min = config.Phonon_T_min
        self.Phonon_T_max = config.Phonon_T_max
        self.Phonon_T_step = config.Phonon_T_step
        self.Opt_calc_type = config.Opt_calc_type
        self.Opt_shift_en = config.Opt_shift_en
        self.Opt_BSE_valence = config.Opt_BSE_valence
        self.Opt_BSE_conduction = config.Opt_BSE_conduction
        self.Opt_BSE_min_en = config.Opt_BSE_min_en
        self.Opt_BSE_max_en = config.Opt_BSE_max_en
        self.Opt_BSE_num_of_data = config.Opt_BSE_num_of_data
        self.Opt_min_en = config.Opt_min_en
        self.Opt_max_en = config.Opt_max_en
        self.Opt_num_of_data = config.Opt_num_of_data
        self.Opt_num_of_bands = config.Opt_num_of_bands
        self.Opt_kpts_density = config.Opt_kpts_density
        self.Opt_kpts_x = config.Opt_kpts_x
        self.Opt_kpts_y = config.Opt_kpts_y
        self.Opt_kpts_z = config.Opt_kpts_z
        self.Opt_gamma = config.Opt_gamma
        self.Opt_FD_smearing = config.Opt_FD_smearing
        self.Opt_eta = config.Opt_eta
        self.Opt_domega0 = config.Opt_domega0
        self.Opt_omega2 = config.Opt_omega2
        self.Opt_cut_of_energy = config.Opt_cut_of_energy
        self.Opt_nblocks = config.Opt_nblocks

        self.bulk_configuration = config.bulk_configuration
        
        from nanoworks.localization import Translator
        
        # Select the configured language, defaulting to English.
        if hasattr(self.config, 'Localization'):
            current_lang = self.config.Localization
        elif hasattr(self.config, 'Localisation'):
            current_lang = self.config.Localisation
        else:
            current_lang = "en"
            
        self._t = Translator(lang_code=current_lang).get

    def _qe_scf_settings(self):
        """Return QE settings, including for lightweight test instances."""
        settings = getattr(self, 'scf_settings', None)

        if settings is not None:
            return settings

        return resolve_qe_scf_settings(
            accuracy=getattr(self, 'SCF_accuracy', 'normal'),
            max_steps=getattr(self, 'SCF_max_steps', None),
            mixing=getattr(self, 'SCF_mixing', None),
            solver=getattr(self, 'Electronic_solver', 'default'),
        )

    def _qe_electrostatic_settings(self):
        """Return portable electrostatic arguments for QE workflows."""
        return {
            'electrostatic_boundary': getattr(
                self,
                'Electrostatic_boundary',
                'periodic',
            ),
            'electrostatic_normal_axis': getattr(
                self,
                'Electrostatic_normal_axis',
                'z',
            ),
            'dipole_correction': getattr(
                self,
                'Dipole_correction',
                False,
            ),
        }

    def _qe_dispersion_settings(self):
        """Return the portable dispersion argument for QE workflows."""
        config = getattr(self, 'config', None)
        return {
            'vdw_calc': getattr(
                self,
                'vdW_calc',
                getattr(config, 'vdW_calc', 'None'),
            ),
        }

    def _qe_pseudo_configuration(self):
        """Resolve the portable pseudopotential settings for QE."""
        validate_qe_pseudo_workflow(self)
        options = resolve_qe_pseudo_options(
            xc_calc=getattr(self, 'XC_calc', 'PBE'),
            spin_orbit=getattr(self, 'SOC_calc', False),
            family=getattr(self, 'Pseudo_family', None),
            xc=getattr(self, 'Pseudo_xc', None),
            relativistic=getattr(self, 'Pseudo_relativistic', None),
            accuracy=getattr(self, 'Pseudo_accuracy', None),
        )
        pseudo_dir = getattr(self, 'Pseudo_dir', None)
        if pseudo_dir is None:
            pseudo_dir = get_qe_pseudo_dir(**options)

        pseudopotentials = getattr(self, 'Pseudopotentials', None)
        if pseudopotentials is None:
            pseudopotentials = resolve_qe_pseudopotentials(
                self.bulk_configuration,
                **options,
            )

        elif getattr(self, 'SOC_calc', False):
            validate_qe_soc_pseudopotentials(
                pseudopotentials,
                pseudo_dir,
            )

        return pseudo_dir, pseudopotentials

    def _create_gpaw_geometry_optimizer(self, target):
        """Create the ASE optimizer selected by the portable profile."""
        trajectory = (
            self.struct
            + '-GROUND-GPAW-Result-Trajectory.traj'
        )
        common = {
            'trajectory': trajectory,
        }

        if self.Geometry_optimizer == 'fire':
            from ase.optimize.fire import FIRE
            return FIRE(
                target,
                maxstep=self.Geometry_max_step,
                **common,
            )

        if self.Geometry_optimizer == 'lbfgs':
            from ase.optimize.lbfgs import LBFGS
            return LBFGS(
                target,
                maxstep=self.Geometry_max_step,
                **common,
            )

        if self.Geometry_optimizer == 'gpmin':
            from ase.optimize import GPMin
            return GPMin(target, **common)

        return QuasiNewton(
            target,
            maxstep=self.Geometry_max_step,
            **common,
        )

    def _load_existing_final_structure(self):
        """Load a saved final structure for subsequent calculations."""
        final_structure_file = Path(
            self.struct
            + f'-GROUND-{self.Engine}-Result-Final.cif'
        )

        if not final_structure_file.is_file():
            return False

        try:
            final_structure = read(
                final_structure_file,
                index='-1',
            )
        except Exception as exc:
            raise RuntimeError(
                "The existing final structure could not be loaded "
                f"from '{final_structure_file}': {exc}"
            ) from exc

        # Geometry reuse must preserve the indexing of per-site electronic settings,
        # even when the input uses default masses. Same-element permutations cannot
        # be detected from symbols, so the original site ordering remains required.
        if (self.bulk_configuration.get_chemical_symbols()
                != final_structure.get_chemical_symbols()):
            reason = (
                'Cannot restore custom atomic masses'
                if self.bulk_configuration.has('masses')
                else 'Cannot reuse saved final geometry'
            )
            raise ValueError(
                f'{reason}: the saved final structure atom count '
                'or element order differs from the current input. Use the matching ASE '
                'structure and per-site settings, or regenerate the ground-state geometry.'
            )

        # CIF preserves geometry but does not preserve custom ASE masses.
        # The current input remains authoritative for per-site isotope masses.
        if self.bulk_configuration.has('masses'):
            final_structure.set_masses(self.bulk_configuration.get_masses())

        self.bulk_configuration = final_structure
        self.config.bulk_configuration = final_structure

        parprint(
            "\033[93mWARNING:\033[0m "
            "Ground_calc = False and an existing final structure "
            "was found. Subsequent calculations will use the "
            "geometry from: "
            + str(final_structure_file)
        )

        return True

    def structurecalc(self):
        """Write the structure's atom count, space group and special k-points."""

        # -------------------------------------------------------------
        # STRUCTURE
        # -------------------------------------------------------------

        with paropen(self.struct+'-STRUCTURE-ASE-Result-Spacegroup-and-SpecialPoints.txt', "w") as fd:
            print("Number of atoms imported from CIF file:"+str(self.bulk_configuration.get_global_number_of_atoms()), file=fd)
            print("Spacegroup of CIF file:",_spacegroup_label(self.bulk_configuration, symprec=1e-2), file=fd)
            print("Special Points usable for this spacegroup:",get_special_points(self.bulk_configuration.get_cell()), file=fd)

    def groundcalc(self):
        """Run the ground-state workflow using the selected DFT engine."""
        time11 = time.time()

        if self.Engine == 'GPAW':
            self._groundcalc_gpaw()

        elif self.Engine == 'QE':
            self._groundcalc_qe()

        else:
            raise ValueError(
                f"Unsupported DFT engine: {self.Engine}"
            )

        time12 = time.time()

        with paropen(
            self.struct
            + f'-TIMINGS-{self.Engine}-Log-Timings.txt',
            'a',
        ) as f1:
            print(
                'Ground state: ',
                round(
                    time12 - time11,
                    2,
                ),
                end="\n",
                file=f1,
            )

    def _groundcalc_qe(self):
        """Run the Quantum ESPRESSO PW ground-state workflow."""

        # -------------------------------------------------------------
        # GROUND STATE - QE
        # -------------------------------------------------------------

        if self.Mode != 'PW':
            parprint(
                "\033[91mERROR:\033[0m "
                "Quantum ESPRESSO backend currently supports "
                "PW mode only."
            )
            sys.exit(1)

        try:
            self.engine.validate_qe_xc(
                self.XC_calc,
                pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                allow_hybrid=True,
            )
        except ValueError as exc:
            parprint(
                f"\033[91mERROR:\033[0m {exc}"
            )
            sys.exit(1)

        state_dir = Path(
            self.struct
            + '-GROUND-QE-Result-State'
        )

        final_structure_file = Path(
            self.struct
            + f'-GROUND-{self.Engine}-Result-Final.cif'
        )

        if not self.Ground_calc:
            parprint(
                "Passing QE PW ground state calculation..."
            )

            elastic_only = getattr(self, 'Elastic_calc', False) and not any(
                getattr(self, flag, False)
                for flag in ('DOS_calc', 'Band_calc', 'Density_calc',
                             'Phonon_calc', 'Optical_calc')
            )
            # thermo_pw creates its own SCFs; other QE stages consume the
            # saved ground state and still require its spin-mode validation.
            if not elastic_only:
                if not self.engine.has_qe_state(
                    state_dir,
                    prefix='nanoworks',
                ):
                    parprint(
                        "\033[91mERROR:\033[0m "
                        + str(state_dir)
                        + " does not contain a valid QE ground-state result. "
                        "It is needed by subsequent QE calculations. "
                        "First complete the ground-state calculation with "
                        "Ground_calc = True. Exiting."
                    )
                    sys.exit(1)

                try:
                    self.engine.validate_qe_state_spin_orbit(
                        state_dir,
                        expected=getattr(self, 'SOC_calc', False),
                        prefix='nanoworks',
                    )
                except (FileNotFoundError, ValueError, RuntimeError) as exc:
                    parprint(
                        f"\033[91mERROR:\033[0m {exc}"
                    )
                    sys.exit(1)

            final_structure_loaded = (
                self._load_existing_final_structure()
            )

            if (
                self.Geo_optim
                and not final_structure_loaded
            ):
                parprint(
                    "\033[91mERROR:\033[0m "
                    "The optimized QE structure could not be found: "
                    + str(final_structure_file)
                )
                parprint(
                    "Run the ground-state calculation once with "
                    "Ground_calc = True and Geo_optim = True."
                )
                sys.exit(1)

            return

        try:
            pseudo_dir, pseudopotentials = (
                self._qe_pseudo_configuration()
            )
        except (FileNotFoundError, RuntimeError, ValueError) as exc:
            parprint(
                f"\033[91mERROR:\033[0m {exc}"
            )
            sys.exit(1)

        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )

        magnetic_moments = None

        if self.Spin_calc:
            magnetic_moments = (
                resolve_initial_magnetic_moments(
                    atoms=self.bulk_configuration,
                    magmom_per_atom=self.Magmom_per_atom,
                    magmom_single_atom=(
                        self.Magmom_single_atom
                    ),
                )
            )

        if self.Geo_optim:
            variable_cell = (
                True in self.Relax_cell
            )

            relaxation_label = (
                'VC-RELAX'
                if variable_cell
                else 'RELAX'
            )

            if variable_cell:
                parprint(
                    "Starting QE PW variable-cell "
                    "geometry optimization..."
                )
            else:
                parprint(
                    "Starting QE PW atomic "
                    "geometry optimization..."
                )

            input_file = Path(
                self.struct
                + f'-GROUND-QE-Input-{relaxation_label}.in'
            )

            output_file = Path(
                self.struct
                + f'-GROUND-{self.Engine}-Log-'
                + f'{relaxation_label}.txt'
            )

            try:
                workflow = self.engine.run_relax(
                    atoms=self.bulk_configuration,
                    input_file=input_file,
                    output_file=output_file,
                    state_dir=state_dir,
                    pseudopotentials=pseudopotentials,
                    pseudo_dir=pseudo_dir,
                    cutoff_ev=self.Wavefunction_cutoff,
                    density_cutoff_ratio=self.Density_cutoff_ratio,
                    exx_kpoint_density=self.EXX_kpoint_density,
                    exx_cutoff_ev=self.EXX_cutoff,
                    optimizer=self.Geometry_optimizer,
                    max_force=self.Geometry_force_tolerance,
                    max_step=self.Geometry_max_step,
                    max_steps=self.Geometry_max_steps,
                    relax_cell=self.Relax_cell,
                    hydrostatic_pressure=(
                        self.Hydrostatic_pressure
                    ),
                    fix_symmetry=self.Fix_symmetry,
                    kpoint_density=self.Ground_kpts_density,
                    kpoint_size=(
                        self.Ground_kpts_x,
                        self.Ground_kpts_y,
                        self.Ground_kpts_z,
                    ),
                    gamma=ground_gamma,
                    total_charge=self.Total_charge,
                    nbands=self.Ground_num_of_bands,
                    spinpol=self.Spin_calc,
                    spin_orbit=getattr(self, 'SOC_calc', False),
                    magnetic_moments=magnetic_moments,
                    hubbard_u=self.Hubbard_U,
                    xc_calc=self.XC_calc,
                    pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                    exx_fraction=self.XC_exx_fraction,
                    omega=self.XC_omega,
                    occupation=self.Occupation,
                    **self._qe_scf_settings(),
                    **self._qe_electrostatic_settings(),
                    **self._qe_dispersion_settings(),
                    parallel_cores=self.parallel_cores,
                    executable='pw.x',
                    prefix='nanoworks',
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    f"QE geometry optimization failed: {exc}"
                )
                raise

            self.bulk_configuration = workflow[
                'atoms'
            ]

            self.config.bulk_configuration = (
                self.bulk_configuration
            )

            result = workflow[
                'result'
            ]

            if variable_cell:
                parprint(
                    "QE variable-cell geometry "
                    "optimization finished."
                )
            else:
                parprint(
                    "QE atomic geometry optimization finished."
                )

        else:
            parprint(
                "Starting QE PW ground state calculation..."
            )

            input_file = Path(
                self.struct
                + '-GROUND-QE-Input-SCF.in'
            )

            output_file = Path(
                self.struct
                + f'-GROUND-{self.Engine}-Log-SCF.txt'
            )

            try:
                workflow = self.engine.run_scf(
                    atoms=self.bulk_configuration,
                    input_file=input_file,
                    output_file=output_file,
                    state_dir=state_dir,
                    pseudopotentials=pseudopotentials,
                    pseudo_dir=pseudo_dir,
                    cutoff_ev=self.Wavefunction_cutoff,
                    density_cutoff_ratio=self.Density_cutoff_ratio,
                    exx_kpoint_density=self.EXX_kpoint_density,
                    exx_cutoff_ev=self.EXX_cutoff,
                    kpoint_density=self.Ground_kpts_density,
                    kpoint_size=(
                        self.Ground_kpts_x,
                        self.Ground_kpts_y,
                        self.Ground_kpts_z,
                    ),
                    gamma=ground_gamma,
                    total_charge=self.Total_charge,
                    nbands=self.Ground_num_of_bands,
                    spinpol=self.Spin_calc,
                    spin_orbit=getattr(self, 'SOC_calc', False),
                    magnetic_moments=magnetic_moments,
                    hubbard_u=self.Hubbard_U,
                    xc_calc=self.XC_calc,
                    pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                    exx_fraction=self.XC_exx_fraction,
                    omega=self.XC_omega,
                    occupation=self.Occupation,
                    **self._qe_scf_settings(),
                    **self._qe_electrostatic_settings(),
                    **self._qe_dispersion_settings(),
                    parallel_cores=self.parallel_cores,
                    executable='pw.x',
                    prefix='nanoworks',
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    f"QE ground-state calculation failed: {exc}"
                )
                raise

            result = workflow[
                'result'
            ]

            parprint(
                "QE ground state calculation finished."
            )

        # Keep the actual SCF/relax result for downstream energy references.
        self._qe_ground_result = result

        parprint(
            "Total energy: "
            f"{result['total_energy_ev']:.8f} eV "
            f"({result['total_energy_ry']:.8f} Ry)"
        )

        write_cif(
            final_structure_file,
            self.bulk_configuration,
        )

    def _groundcalc_gpaw(self):
        """Run or reuse the GPAW ground state, including optional geometry optimization."""

        # -------------------------------------------------------------
        # GROUND STATE - GPAW
        # -------------------------------------------------------------
        
        # Resolve XC functional string and PAW setups
        actual_xc, resolved_setups, is_libxc = self.engine.resolve_xc_and_setups(self.XC_calc, self.Hubbard_U)
        
        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )

        gpaw_state_file = Path(
            self.struct
            + '-GROUND-GPAW-Result-State.gpw'
        )

        if (
            not self.Ground_calc
            and gpaw_state_file.is_file()
        ):
            self._load_existing_final_structure()
        
        if self.Spin_calc:
            initial_moments = (
                resolve_initial_magnetic_moments(
                    atoms=self.bulk_configuration,
                    magmom_per_atom=self.Magmom_per_atom,
                    magmom_single_atom=(
                        self.Magmom_single_atom
                    ),
                )
            )

            self.bulk_configuration.set_initial_magnetic_moments(
                initial_moments
            )

        if self.Mode == 'PW':
            if self.config.Ground_calc == True:
                # PW Ground State Calculations
                parprint("Starting PW ground state calculation...")
                if self.Geo_optim and True in self.Relax_cell:
                    # Cell relaxation needs the stress tensor, which is not
                    # available for GLLBSC(M) nor for plane-wave hybrids.
                    if self.XC_calc in ['GLLBSC', 'GLLBSCM'] or self.engine.is_hybrid(self.XC_calc):
                        parprint(
                            "\033[91mERROR:\033[0m Cell relaxation can not be used "
                            "with "+self.XC_calc+" xc."
                        )
                        parprint(
                            "Disable Relax_cell, or optimize the structure with PBE "
                            "and use the resulting CIF for this calculation."
                        )
                        parprint("Exiting...")
                        sys.exit(1)
                if self.engine.is_hybrid(actual_xc):
                    parprint('Starting Hybrid XC calculations...')
                    calc = self.engine.create_hybrid_pw_ground_calc(
                        cutoff=self.Wavefunction_cutoff,
                        xc_calc=self.XC_calc,
                        exx_fraction=self.XC_exx_fraction,
                        omega=self.XC_omega,
                        backend=self.XC_backend,
                        mixer=self.scf_mixer,
                        charge=self.Total_charge,
                        spinpol=self.Spin_calc,
                        txt=self.struct+f'-GROUND-{self.Engine}-Log-SCF.txt',
                        convergence=self.scf_settings['convergence'],
                        maxiter=self.scf_settings['maxiter'],
                        eigensolver=self.scf_settings['eigensolver'],
                        occupations=self.Occupation,
                        kpoint_density=self.Ground_kpts_density,
                        kpoint_size=(
                            self.Ground_kpts_x,
                            self.Ground_kpts_y,
                            self.Ground_kpts_z,
                        ),
                        gamma=ground_gamma,
                        nbands=self.Ground_num_of_bands,
                    )
                else:
                    parprint(f'Starting calculations with {actual_xc}...')
                    # Preserve symmetry if requested.
                    if self.Geo_optim and self.Fix_symmetry:
                        self.bulk_configuration.set_constraint(
                            FixSymmetry(self.bulk_configuration)
                        )

                    calc = self.engine.create_regular_pw_ground_calc(
                        cutoff=self.Wavefunction_cutoff,
                        xc=actual_xc,
                        setups=resolved_setups,
                        parallel={'domain': world.size},
                        mixer=self.scf_mixer,
                        charge=self.Total_charge,
                        spinpol=self.Spin_calc,
                        txt=self.struct+f'-GROUND-{self.Engine}-Log-SCF.txt',
                        convergence=self.scf_settings['convergence'],
                        maxiter=self.scf_settings['maxiter'],
                        eigensolver=self.scf_settings['eigensolver'],
                        occupations=self.Occupation,
                        kpoint_density=self.Ground_kpts_density,
                        kpoint_size=(
                            self.Ground_kpts_x,
                            self.Ground_kpts_y,
                            self.Ground_kpts_z,
                        ),
                        gamma=ground_gamma,
                        nbands=self.Ground_num_of_bands,
                    )
                # Optional D3 correction.
                if hasattr(self.config, 'vdW_calc') and self.config.vdW_calc.upper() == 'D3':
                    from ase.calculators.dftd3 import DFTD3
                    gpaw_calc = calc
                    calc = DFTD3(dft=gpaw_calc, xc=self.config.XC_calc)
                    calc.write = gpaw_calc.write

                    if hasattr(gpaw_calc, 'get_fermi_level'): calc.get_fermi_level = gpaw_calc.get_fermi_level
                    parprint("Applying Grimme DFT-D3 via native ASE Wrapper on legacy GPAW...")
                self.bulk_configuration.calc = calc
                if self.Geo_optim == True:
                    if True in self.Relax_cell:
                        if self.Hydrostatic_pressure != 0.0:
                            uf = FrechetCellFilter(
                                self.bulk_configuration,
                                mask=self.Relax_cell,
                                hydrostatic_strain=True,
                                scalar_pressure=(
                                    ase_scalar_pressure_from_gpa(
                                        self.Hydrostatic_pressure
                                    )
                                ),
                            )
                        else:
                            uf = FrechetCellFilter(
                                self.bulk_configuration,
                                mask=self.Relax_cell,
                            )
                        relax = self._create_gpaw_geometry_optimizer(uf)
                    else:
                        relax = self._create_gpaw_geometry_optimizer(
                            self.bulk_configuration
                        )
                    _run_gpaw_geometry_optimizer(
                        relax, self.Geometry_force_tolerance, self.Geometry_max_steps,
                    )

                else:
                    self.bulk_configuration.calc = calc
                    self.bulk_configuration.get_potential_energy()

                # Store the ground-state Fermi level so that DOS/band methods
                # have a valid energy reference, including for hybrids where
                # get_fermi_level() can not be read back from the NSCF runs.
                try:
                    self.Ground_fermi_level = calc.get_fermi_level()
                except Exception:
                    self.Ground_fermi_level = None

                calc.write(self.struct+'-GROUND-GPAW-Result-State.gpw', mode="all")

                # Save the final structure.
                write_cif(self.struct+f'-GROUND-{self.Engine}-Result-Final.cif', self.bulk_configuration)
            else:
                parprint("Passing PW ground state calculation...")
                # Require a saved ground-state GPW file.
                if not os.path.exists(self.struct+'-GROUND-GPAW-Result-State.gpw'):
                    parprint('\033[91mERROR:\033[0m'+self.struct+'-GROUND-GPAW-Result-State.gpw file can not be found. It is needed in other calculations. Firstly, finish the ground state calculation. You must have \033[95mGround_calc = True\033[0m line in your input file. Exiting.')
                    sys.exit(1)

            # Remove temporary D3 files.
            if hasattr(self.config, 'vdW_calc') and self.config.vdW_calc.upper() == 'D3':
                clean_path = os.path.join(self.struct, "../..")
                clean_path = os.path.normpath(clean_path)
                # Erase the dftd3 temp files from input_dir
                temp_files = (glob.glob(os.path.join(clean_path, "dftd3_*")) +
                            glob.glob(os.path.join(clean_path, "ase_dftd3*")) +
                            [os.path.join(clean_path, ".dftd3_info")])

                for f in temp_files:
                    try:
                        if os.path.exists(f):
                            os.remove(f)
                    except Exception:
                        pass

        elif self.Mode == 'LCAO':
            if self.Ground_calc == True:
                parprint("Starting LCAO ground state calculation...")
                # Preserve symmetry if requested.
                if self.Geo_optim and self.Fix_symmetry:
                    self.bulk_configuration.set_constraint(
                        FixSymmetry(self.bulk_configuration)
                    )

                calc = self.engine.create_lcao_ground_calc(
                    xc=actual_xc,
                    setups=resolved_setups,
                    parallel={'domain': world.size},
                    mixer=self.scf_mixer,
                    charge=self.Total_charge,
                    spinpol=self.Spin_calc,
                    txt=self.struct+f'-GROUND-{self.Engine}-Log-SCF.txt',
                    convergence=self.scf_settings['convergence'],
                    maxiter=self.scf_settings['maxiter'],
                    eigensolver=self.scf_settings['eigensolver'],
                    occupations=self.Occupation,
                    kpoint_density=self.Ground_kpts_density,
                    kpoint_size=(
                        self.Ground_kpts_x,
                        self.Ground_kpts_y,
                        self.Ground_kpts_z,
                    ),
                    gamma=ground_gamma,
                    nbands=self.Ground_num_of_bands,
                    grid_spacing=self.Ground_gpts_density,
                    grid_size=(
                        self.Ground_gpts_x,
                        self.Ground_gpts_y,
                        self.Ground_gpts_z,
                    ),
                )

                # Optional D3 correction.
                if hasattr(self.config, 'vdW_calc') and self.config.vdW_calc.upper() == 'D3':
                    from ase.calculators.dftd3 import DFTD3
                    gpaw_calc = calc
                    
                    calc = DFTD3(dft=gpaw_calc, xc=self.config.XC_calc)
                    calc.write = gpaw_calc.write 
                    if hasattr(gpaw_calc, 'get_fermi_level'): calc.get_fermi_level = gpaw_calc.get_fermi_level
                    parprint("Applying Grimme DFT-D3 via native ASE Wrapper on legacy GPAW...")
                self.bulk_configuration.calc = calc
                if self.Geo_optim == True:
                    if True in self.Relax_cell:
                        parprint('\033[91mERROR:\033[0mModifying supercell and atom positions with a filter (Relax_cell keyword) is not implemented in LCAO mode.')
                        sys.exit(1)
                    else:
                        relax = self._create_gpaw_geometry_optimizer(
                            self.bulk_configuration
                        )
                    _run_gpaw_geometry_optimizer(
                        relax, self.Geometry_force_tolerance, self.Geometry_max_steps,
                    )
                else:
                    self.bulk_configuration.calc = calc
                    self.bulk_configuration.get_potential_energy()
                calc.write(self.struct+'-GROUND-GPAW-Result-State.gpw', mode="all")

                # Save the final structure.
                write_cif(self.struct+f'-GROUND-{self.Engine}-Result-Final.cif', self.bulk_configuration)
                parprint("Final Spacegroup:",_spacegroup_label(self.bulk_configuration, symprec=1e-2))
            else:
                parprint("Passing LCAO ground state calculation...")
                # Require a saved ground-state GPW file.
                if not os.path.exists(self.struct+'-GROUND-GPAW-Result-State.gpw'):
                    parprint('\033[91mERROR:\033[0m'+self.struct+'-GROUND-GPAW-Result-State.gpw file can not be found. It is needed in other calculations. Firstly, finish the ground state calculation. You must have \033[95mGround_calc = True\033[0m line in your input file. Exiting.')
                    sys.exit(1)

        elif self.Mode == 'FD':
            parprint("\033[91mERROR:\033[0mFD mode is not implemented in Nanoworks yet...")
            sys.exit(1)
        else:
            parprint("\033[91mERROR:\033[0mPlease enter correct mode information.")
            sys.exit(1)

    def elasticcalc(self, drawfigs=False, strain_n=5, strain_mag=0.01, thickness=None):
        """Run elasticity with the native workflow for the selected engine."""
        if self.Engine == 'QE':
            return self._elasticcalc_qe()

        if self.Engine == 'GPAW':
            return self._elasticcalc_gpaw(
                drawfigs=drawfigs,
                strain_n=strain_n,
                strain_mag=strain_mag,
                thickness=thickness,
            )

        raise ValueError(f"Unsupported DFT engine: {self.Engine}")

    def _elasticcalc_qe(self):
        """Run QE elasticity through thermo_pw."""
        time_start = time.time()
        parprint(
            "Starting QE elastic calculation with thermo_pw..."
        )
        pseudo_dir, pseudopotentials = self._qe_pseudo_configuration()
        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )
        (
            elastic_density,
            elastic_size,
            elastic_gamma,
        ) = resolve_stage_kpoint_settings(
            stage_density=self.Elastic_kpts_density,
            stage_size=(
                self.Elastic_kpts_x,
                self.Elastic_kpts_y,
                self.Elastic_kpts_z,
            ),
            stage_gamma=self.Elastic_gamma,
            ground_density=self.Ground_kpts_density,
            ground_size=(
                self.Ground_kpts_x,
                self.Ground_kpts_y,
                self.Ground_kpts_z,
            ),
            ground_gamma=ground_gamma,
            atoms=self.bulk_configuration,
        )
        magnetic_moments = None

        if self.Spin_calc:
            magnetic_moments = resolve_initial_magnetic_moments(
                atoms=self.bulk_configuration,
                magmom_per_atom=self.Magmom_per_atom,
                magmom_single_atom=self.Magmom_single_atom,
            )

        work_dir = Path(
            self.struct + '-ELASTIC-QE-Result-thermo_pw'
        )
        workflow = self.engine.run_thermo_pw_elastic(
            atoms=self.bulk_configuration,
            input_file=work_dir / 'elastic.in',
            output_file=Path(
                self.struct + '-ELASTIC-QE-Log-thermo_pw.txt'
            ),
            work_dir=work_dir,
            state_dir=work_dir / 'state',
            pseudopotentials=pseudopotentials,
            pseudo_dir=pseudo_dir,
            cutoff_ev=self.Wavefunction_cutoff,
            density_cutoff_ratio=self.Density_cutoff_ratio,
            exx_kpoint_density=self.EXX_kpoint_density,
            exx_cutoff_ev=self.EXX_cutoff,
            kpoint_density=elastic_density,
            kpoint_size=elastic_size,
            gamma=elastic_gamma,
            total_charge=self.Total_charge,
            nbands=self.Ground_num_of_bands,
            spinpol=self.Spin_calc,
            magnetic_moments=magnetic_moments,
            hubbard_u=self.Hubbard_U,
            xc_calc=self.XC_calc,
            pseudo_xc=self.Pseudo_xc,
            exx_fraction=self.XC_exx_fraction,
            omega=self.XC_omega,
            occupation=self.Occupation,
            **self._qe_scf_settings(),
            **self._qe_electrostatic_settings(),
            **self._qe_dispersion_settings(),
            parallel_cores=self.parallel_cores,
            executable='thermo_pw.x',
            prefix='nanoworks',
            elastic_dimensionality=self.Elastic_dimensionality,
            elastic_normal_axis=self.Elastic_normal_axis,
        )
        tensor = workflow['result']['elastic_tensor_gpa']
        moduli = workflow['result']['elastic_moduli']
        dimensionality = workflow['elastic_dimensionality']
        two_dimensional = workflow['two_dimensional_properties']
        stability = workflow['elastic_stability']
        elastic_data_files = workflow['elastic_data_files']
        result_file = Path(
            self.struct + '-ELASTIC-QE-Result-Elastic-AllResults.txt'
        )
        qe_version = workflow['result'].get('qe_version')
        thermo_version = workflow['result'].get('thermo_pw_version')
        result_lines = [
            'Quantum ESPRESSO version (thermo_pw banner): '
            + ('.'.join(map(str, qe_version)) if qe_version else 'unknown'),
            'thermo_pw release: '
            + ('.'.join(map(str, thermo_version)) if thermo_version else
               'unknown (not identified by the QE banner)'),
            'Tensor axes: input Cartesian coordinates (xx, yy, zz, yz, xz, xy).',
            "Elastic tensor Cij (GPa):",
            np.array2string(
                tensor,
                precision=6,
                floatmode='fixed',
            ),
            '',
            'Canonical thermo_pw elastic data file(s):',
            *(
                str(path)
                for path in elastic_data_files
            ),
        ]

        if not workflow['result']['moduli_complete']:
            result_lines.extend([
                '',
                (
                    'WARNING: thermo_pw did not provide complete derived '
                    'moduli for: '
                    + ', '.join(
                        workflow['result']['incomplete_moduli']
                    )
                    + '. The tensor and available properties were retained.'
                ),
            ])

        if two_dimensional is not None:
            first_axis, second_axis = {
                'x': ('y', 'z'),
                'y': ('x', 'z'),
                'z': ('x', 'y'),
            }[two_dimensional['normal_axis']]
            result_lines.extend([
                '',
                'Two-dimensional in-plane elastic properties:',
                (
                    'Normal axis: '
                    + two_dimensional['normal_axis']
                ),
                (
                    'Normal cell length used for the vacuum correction: '
                    f"{two_dimensional['normal_cell_length_angstrom']:.6f} A"
                ),
                'In-plane stiffness matrix (N/m):',
                np.array2string(
                    two_dimensional['stiffness_n_per_m'],
                    precision=6,
                    floatmode='fixed',
                ),
                (
                    f'Young modulus ({first_axis}): '
                    f"{two_dimensional['young_modulus_first_n_per_m']:.6f} N/m"
                ),
                (
                    f'Young modulus ({second_axis}): '
                    f"{two_dimensional['young_modulus_second_n_per_m']:.6f} N/m"
                ),
                (
                    'In-plane shear modulus: '
                    f"{two_dimensional['shear_modulus_n_per_m']:.6f} N/m"
                ),
                (
                    f'Poisson ratio ({first_axis}->{second_axis}): '
                    f"{two_dimensional['poisson_ratio_first_second']:.6f}"
                ),
                (
                    f'Poisson ratio ({second_axis}->{first_axis}): '
                    f"{two_dimensional['poisson_ratio_second_first']:.6f}"
                ),
            ])
            result_lines.extend([
                '',
                (
                    'The thermo_pw Voigt/Reuss/Hill values below are '
                    'volume-normalized 3D supercell values and therefore '
                    'depend on the vacuum length.'
                ),
            ])

        result_lines.extend([
            '',
            'Elastic tensor consistency and mechanical stability:',
            (
                'Tensor symmetric within tolerance: '
                + ('yes' if stability['tensor_symmetric'] else 'no')
            ),
            (
                'Maximum |Cij-Cji|: '
                f"{stability['maximum_tensor_asymmetry_gpa']:.8g} GPa"
            ),
            (
                'Symmetry tolerance: '
                f"{stability['tensor_symmetry_tolerance_gpa']:.8g} GPa"
            ),
            'Stability criterion: ' + stability['criterion'],
            (
                f"Stiffness eigenvalues ({stability['units']}): "
                + ' '.join(
                    f'{value:.8g}'
                    for value in stability['eigenvalues']
                )
            ),
            (
                'Minimum stiffness eigenvalue: '
                f"{stability['minimum_eigenvalue']:.8g} "
                f"{stability['units']}"
            ),
            (
                'Positive-eigenvalue tolerance: '
                f"{stability['eigenvalue_tolerance']:.8g} "
                f"{stability['units']}"
            ),
            (
                'Stiffness condition number: '
                f"{stability['condition_number']:.8g}"
            ),
            (
                'Mechanically stable (symmetrized stiffness only): '
                + ('yes' if stability['mechanically_stable'] else 'no')
            ),
            (
                'Physical stability assessment: '
                + stability['interpretation_status']
            ),
            (
                'Stability eigenvalues use the symmetric part '
                '(Cij + Cji)/2; raw tensor asymmetry beyond tolerance '
                'makes the physical assessment inconclusive.'
            ),
        ])

        for name in ('voigt', 'reuss', 'hill'):
            values = moduli.get(name)
            if values is None:
                continue

            result_lines.extend([
                '',
                name.capitalize() + ' approximation:',
            ])
            for label, key, unit in (
                ('Bulk modulus', 'bulk_modulus_gpa', ' GPa'),
                ('Young modulus', 'young_modulus_gpa', ' GPa'),
                ('Shear modulus', 'shear_modulus_gpa', ' GPa'),
                ('Poisson ratio', 'poisson_ratio', ''),
            ):
                value = values.get(key)
                if value is not None:
                    result_lines.append(
                        f'{label}: {value:.6f}{unit}'
                    )

        result_file.write_text(
            '\n'.join(result_lines) + '\n',
            encoding='utf-8',
        )
        parprint("Elastic tensor Cij (GPa):")
        parprint(tensor)

        if not stability['tensor_symmetric']:
            parprint(
                'WARNING: The thermo_pw elastic tensor is not symmetric '
                'within the reporting tolerance. Positive stiffness '
                'eigenvalues are only diagnostic; physical mechanical '
                'stability is inconclusive until the tensor is converged.'
            )

        parprint(
            'Mechanical stability ('
            + stability['dimensionality']
            + '): '
            + stability['interpretation_status']
            + f"; symmetrized minimum eigenvalue = {stability['minimum_eigenvalue']:.6f} "
            + stability['units']
        )

        if two_dimensional is not None:
            parprint(
                'Two-dimensional elastic properties were resolved '
                f"from the {dimensionality['normal_axis']}-normal "
                'supercell and written in N/m.'
            )

        if 'hill' in moduli:
            if two_dimensional is None:
                parprint("Voigt-Reuss-Hill elastic moduli:")
            else:
                parprint(
                    'Volume-normalized thermo_pw Voigt-Reuss-Hill '
                    'moduli (vacuum-dependent for this 2D structure):'
                )
            for key, value in moduli['hill'].items():
                if value is not None:
                    parprint(f"  {key}: {value:.6f}")

        with paropen(
            self.struct + '-TIMINGS-QE-Log-Timings.txt',
            'a',
        ) as timing_file:
            print(
                'Elastic Calculation: ',
                round(time.time() - time_start, 2),
                file=timing_file,
            )

        return workflow

    def _elasticcalc_gpaw(self, drawfigs=False, strain_n=5, strain_mag=0.01, thickness=None):
        """
        Calculate the full elastic constant tensor and derived moduli.
        - strain_n: Number of strain points (including zero) for each independent strain mode.
        - strain_mag: Maximum strain magnitude (fractional, e.g., 0.01 for 1% strain).
        - thickness: Effective thickness for 2D materials (Angstrom).
        """
        
        # -------------------------------------------------------------
        # ELASTIC CALCULATION
        # -------------------------------------------------------------
        
        time151 = time.time()

        elastic_xc, resolved_setups, elastic_parallel, hybrid = (
            self.engine.resolve_elastic_settings(
                xc_calc=self.XC_calc,
                hubbard_u=self.Hubbard_U,
                world_size=world.size,
                exx_fraction=self.XC_exx_fraction,
                omega=self.XC_omega,
                backend=self.XC_backend,
            )
        )
        
        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )

        elastic_kpoint_density, elastic_kpoint_size, elastic_gamma = (
            resolve_stage_kpoint_settings(
                stage_density=self.Elastic_kpts_density,
                stage_size=(
                    self.Elastic_kpts_x,
                    self.Elastic_kpts_y,
                    self.Elastic_kpts_z,
                ),
                stage_gamma=self.Elastic_gamma,
                ground_density=self.Ground_kpts_density,
                ground_size=(
                    self.Ground_kpts_x,
                    self.Ground_kpts_y,
                    self.Ground_kpts_z,
                ),
                ground_gamma=ground_gamma,
                atoms=self.bulk_configuration,
            )
        )

        # Elastic constants rely on the stress tensor. Plane-wave hybrid
        # stress is not reliably available in GPAW, so retain the existing
        # warning when a hybrid functional is requested.
        if hybrid:
            parprint(
                "\033[93mWARNING:\033[0m Elastic constants with hybrid ("
                + self.XC_calc
                + ") XC rely on stress/forces that are not reliable "
                  "in plane-wave GPAW."
            )
            parprint(
                "It is recommended to compute elastic properties with PBE "
                "and use hybrids only for the electronic structure."
            )

        def make_elastic_calc():
            calculator = self.engine.create_elastic_calc(
                cutoff=self.config.Wavefunction_cutoff,
                xc=elastic_xc,
                setups=resolved_setups,
                parallel=elastic_parallel,
                spinpol=self.config.Spin_calc,
                kpoint_density=elastic_kpoint_density,
                kpoint_size=elastic_kpoint_size,
                gamma=elastic_gamma,
                mixer=self.scf_mixer,
                txt=self.struct
                    + '-ELASTIC-GPAW-Log-Elastic-deformations.txt',
                charge=self.config.Total_charge,
                convergence=self.scf_settings['convergence'],
                maxiter=self.scf_settings['maxiter'],
                eigensolver=self.scf_settings['eigensolver'],
                occupations=self.Occupation,
                hybrid=hybrid,
            )
            return _wrap_gpaw_dispersion(
                calculator, self.config.vdW_calc, self.config.XC_calc,
            )
        
        # Load the optimized (reference) structure
        ref_calc = self.engine.load_gpaw_calc(
            self.struct + '-GROUND-GPAW-Result-State.gpw',
            hybrid=hybrid,
        )
        bulk_atoms = _gpaw_saved_reference_atoms(
            ref_calc, self.config.Spin_calc, self.bulk_configuration,
        )
        self.bulk_configuration = bulk_atoms
        self.config.bulk_configuration = bulk_atoms
        bulk_atoms.calc = _wrap_gpaw_dispersion(
            ref_calc, self.config.vdW_calc, self.config.XC_calc,
        )
        parprint('Optimized (reference) structure is loaded.')
        try:
            ref_stress = bulk_atoms.get_stress(voigt=False)
        except Exception as e:
            raise RuntimeError(f"ERROR: Could not compute reference stress: {e}")
        if not np.all(np.isfinite(ref_stress)):
            raise RuntimeError('GPAW elastic reference stress is non-finite.')
        parprint(f"Reference Stress Tensor (GPa):\n{ref_stress / GPa}")

        # --- Define the six independent strain matrices (Voigt components) ---
        strain_matrices = [
            np.array([[1, 0, 0],
                      [0, 0, 0],
                      [0, 0, 0]]),  # ε_xx
            np.array([[0, 0, 0],
                      [0, 1, 0],
                      [0, 0, 0]]),  # ε_yy
            np.array([[0, 0, 0],
                      [0, 0, 0],
                      [0, 0, 1]]),  # ε_zz
            np.array([[0, 1, 0],
                      [1, 0, 0],
                      [0, 0, 0]]),  # ε_xy
            np.array([[0, 0, 1],
                      [0, 0, 0],
                      [1, 0, 0]]),  # ε_xz
            np.array([[0, 0, 0],
                      [0, 0, 1],
                      [0, 1, 0]])   # ε_yz
        ]

        # Define names for each strain mode (following Voigt notation)
        strain_names = ['ε_xx', 'ε_yy', 'ε_zz', 'ε_xy', 'ε_xz', 'ε_yz']
        # --- Cache file for deformed systems ---
        cache_file = self.struct + '-ELASTIC-GPAW-Result-Elastic-deformations.traj'
        if str(self.config.vdW_calc).strip().upper() == 'D3':
            # Older D3 caches contain uncorrected stresses; do not reuse them.
            cache_file = self.struct + '-ELASTIC-GPAW-Result-Elastic-deformations-D3.traj'
        ground_stat = Path(self.struct + '-GROUND-GPAW-Result-State.gpw').stat()
        cache_signature = _elastic_cache_signature({
            # Earlier caches may have ignored the selected SCF solver/limit.
            'schema': 2,
            'ground_state': [ground_stat.st_size, ground_stat.st_mtime_ns],
            'gpaw_version': getattr(sys.modules.get('gpaw'), '__version__', None),
            'strain_points': strain_n,
            'strain_magnitude': strain_mag,
            'cutoff': self.config.Wavefunction_cutoff,
            'xc': elastic_xc,
            'setups': resolved_setups,
            'spin': self.config.Spin_calc,
            'charge': self.config.Total_charge,
            'dispersion': str(self.config.vdW_calc).strip().upper(),
            'kpoint_density': elastic_kpoint_density,
            'kpoint_size': elastic_kpoint_size,
            'gamma': elastic_gamma,
            'scf': self.scf_settings,
            'occupation': self.config.Occupation_scheme,
            'smearing': self.config.Smearing_width,
            'symbols': bulk_atoms.get_chemical_symbols(),
            'cell': bulk_atoms.cell.tolist(),
            'positions': bulk_atoms.positions.tolist(),
            'magmoms': bulk_atoms.get_initial_magnetic_moments().tolist(),
        })
        systems = None
        if os.path.exists(cache_file):
            try:
                cached = read(cache_file, index=':')
                if _elastic_cache_matches(cached, cache_signature):
                    _validate_elastic_strain_coverage(bulk_atoms, cached, strain_matrices, strain_names)
                    systems = cached
                    parprint("Loading verified deformed systems from cache.")
                else:
                    parprint("Elastic deformation cache is stale or unverified; recalculating.")
            except (OSError, ValueError, RuntimeError, KeyError, EOFError):
                parprint("Elastic deformation cache is unreadable; recalculating.")
        if systems is None:
            systems = []
            # For each strain mode, sample strain_n values linearly from -strain_mag to +strain_mag.
            for mode, strain in enumerate(strain_matrices):
                mode_label = strain_names[mode]
                strain_values = np.linspace(-strain_mag, strain_mag, strain_n)
                for eps in strain_values:
                    # If eps is effectively zero, use the reference ground state.
                    if abs(eps) < 1e-6:
                        parprint(f"Mode {mode_label}: Using ground-state stress for strain {eps:.4f}")
                        ref_atoms = bulk_atoms.copy()
                        # Use the previously computed reference values:
                        ref_atoms.calc = bulk_atoms.calc
                        _freeze_elastic_calculator(ref_atoms, ref_stress)
                        systems.append(ref_atoms)
                        continue
                    success = False
                    # Try a series of fallback factors to help convergence.
                    for factor in [1.0, 0.5, 0.1]:
                        current_eps = eps * factor
                        deformed_atoms = bulk_atoms.copy()
                        strain_tensor = np.eye(3) + current_eps * strain
                        deformed_atoms.set_cell(deformed_atoms.cell @ strain_tensor, scale_atoms=True)
            
                        # Use the resolved electronic model, including D3.
                        deformed_atoms.calc = make_elastic_calc()
                        
                        try:
                            deformed_atoms.get_potential_energy()
                            # Force stress calculation.
                            deformed_atoms.calc.calculate(deformed_atoms, properties=['stress'])
                            stress_tensor = deformed_atoms.get_stress(voigt=False)
                            parprint(f"Mode {mode_label}: Computed stress for strain {eps:.4f} (factor {factor}):\n{stress_tensor}")
                            _freeze_elastic_calculator(deformed_atoms, stress_tensor)
                            systems.append(deformed_atoms)
                            success = True
                            break
                        except Exception as e:
                            parprint(f"ERROR: Mode {mode_label}: Failed to compute stress for strain {eps:.4f} (factor {factor}): {e}")
                    if not success:
                        parprint(f"WARNING: Mode {mode_label}: Skipping strain {eps:.4f} for current mode.")
            # Write deformed systems to cache file so that next time they can be loaded
            _validate_elastic_strain_coverage(bulk_atoms, systems, strain_matrices, strain_names)
            for atoms in systems:
                atoms.info['nanoworks_elastic_signature'] = cache_signature
            collective_cache_call(_write_elastic_cache, cache_file, systems)
            parprint(f"Deformed systems saved to cache file: {cache_file}")

        expected = len(strain_matrices) * strain_n
        if len(systems) < 0.5 * expected:
            raise RuntimeError(f"ERROR: Not enough valid deformations (only {len(systems)} out of {expected}) to compute the elastic tensor.")

        # --- Compute the elastic tensor using the deformed systems ---
        _validate_elastic_strain_coverage(bulk_atoms, systems, strain_matrices, strain_names)
        Cij, fit_info = fit_cartesian_elastic_tensor(bulk_atoms, systems)
        parprint('Elastic tensor fitted in input Cartesian axes; Voigt order xx yy zz yz xz xy.')
        parprint(f"Cartesian stress-strain fit rank: {fit_info['rank']} of 6")
        Cij_GPa = Cij / GPa

        # Convert the elastic tensor for two-dimensional systems when applicable.
        cell_lengths = bulk_atoms.cell.lengths()  # [a, b, c]
        is2D = False
        if thickness or (cell_lengths[2] > 3 * max(cell_lengths[0], cell_lengths[1]) and abs(Cij_GPa[2,2]) < 1e-2):
            is2D = True
            parprint("2D system is detected.")
            t_eff = thickness if thickness else cell_lengths[2]
            t_eff_m = t_eff * 1e-10  # convert Angstrom to meter
            C2D = Cij_GPa * (t_eff_m * 1e9)  # Convert GPa to N/m
            C11 = C2D[0, 0]; C22 = C2D[1, 1]; C12 = C2D[0, 1]
            E2D_x = (C11**2 - C12**2) / C11 if C11 > 0 else 0.0
            E2D = (E2D_x + ((C22**2 - C12**2) / C22 if C22 > 0 else 0.0)) / 2
            nu2D = C12 / C11 if C11 != 0 else 0.0
        else:
            parprint("2D system is not detected.")
            Bv = (Cij_GPa[0,0] + Cij_GPa[1,1] + Cij_GPa[2,2] +
                  2*(Cij_GPa[0,1] + Cij_GPa[0,2] + Cij_GPa[1,2])) / 9.0
            Gv = ((Cij_GPa[0,0] + Cij_GPa[1,1] + Cij_GPa[2,2]) -
                  (Cij_GPa[0,1] + Cij_GPa[0,2] + Cij_GPa[1,2]) +
                  3*(Cij_GPa[3,3] + Cij_GPa[4,4] + Cij_GPa[5,5])) / 15.0
            try:
                Sij = np.linalg.inv(Cij_GPa)
            except np.linalg.LinAlgError:
                Sij = np.linalg.pinv(Cij_GPa)
            Br = 1.0 / (Sij[0,0] + Sij[1,1] + Sij[2,2] +
                        2*(Sij[0,1] + Sij[0,2] + Sij[1,2]))
            Gr = 15.0 / (4*(Sij[0,0] + Sij[1,1] + Sij[2,2]) -
                         4*(Sij[0,1] + Sij[0,2] + Sij[1,2]) +
                         3*(Sij[3,3] + Sij[4,4] + Sij[5,5]))
            B_hill = 0.5 * (Bv + Br)
            G_hill = 0.5 * (Gv + Gr)
            E_hill = (9 * B_hill * G_hill) / (3 * B_hill + G_hill)
            nu_hill = (3 * B_hill - 2 * G_hill) / (2 * (3 * B_hill + G_hill))
        
        with paropen(self.struct + '-ELASTIC-GPAW-Result-Elastic-AllResults.txt', 'w') as fd:
            print("Elastic tensor Cij (GPa):", file=fd)
            print(np.array2string(Cij_GPa, precision=2, floatmode='fixed', suppress_small=True), file=fd)
            print('Tensor axes: input Cartesian; Voigt order xx yy zz yz xz xy.', file=fd)
            print('Fit: full stress tangent, then major symmetrization; engineering shear strain.', file=fd)
            print(f"Cartesian strain rank: {fit_info['rank']} of 6", file=fd)
            print(f"Raw stress-fit RMS residual (GPa): {fit_info['rms_residual'] / GPa:.6g}", file=fd)
            print(f"Symmetrized stress-fit RMS residual (GPa): {fit_info['symmetric_rms_residual'] / GPa:.6g}", file=fd)
            print(f"Raw response maximum asymmetry (GPa): {fit_info['maximum_asymmetry'] / GPa:.6g}", file=fd)
            print(f"Reference stress (GPa): {fit_info['reference_stress'] / GPa}", file=fd)
            print(f"Hydrostatic pressure correction (GPa): {fit_info['pressure'] / GPa:.6g}; assumes hydrostatic reference.", file=fd)
            if is2D:
                print(f"Detected 2D material. Effective thickness = {t_eff:.2f} Å.", file=fd)
                print("In-plane elastic stiffness (N/m):", file=fd)
                print(np.array2string(C2D, precision=2, floatmode='fixed'), file=fd)
                print(f"2D (in-plane) Young's modulus: {E2D:.2f} N/m", file=fd)
                print(f"2D Poisson's ratio (in-plane): {nu2D:.3f}", file=fd)
            else:
                print(f"Bulk modulus (Hill avg): {B_hill:.2f} GPa", file=fd)
                print(f"Shear modulus (Hill avg): {G_hill:.2f} GPa", file=fd)
                print(f"Young's modulus (Hill avg): {E_hill:.2f} GPa", file=fd)
                print(f"Poisson's ratio (Hill avg): {nu_hill:.3f}", file=fd)
        
        time152 = time.time()

        with paropen(self.struct+f'-TIMINGS-{self.Engine}-Log-Timings.txt', 'a') as f1:
            print('Elastic Calculation: ', round((time152-time151),2), end="\n", file=f1)


    def hybrid_fermi_level(self, calc=None):
        """
        Return a sensible Fermi-level reference (eV) for hybrid calculations.

        Tries, in order: the value stored from the ground-state run, then the
        Fermi level of a freshly read ground-state .gpw, then the Fermi level
        of the calculator passed in. Raises if no finite reference is available; a genuine 0.0 eV is valid.
        """
        if self.Ground_fermi_level is not None and np.isfinite(self.Ground_fermi_level):
            return self.Ground_fermi_level
        # Try reading the converged ground-state .gpw written by groundcalc().
        try:
            ref_calc = self.engine.load_gpaw_calc(
                self.struct+'-GROUND-GPAW-Result-State.gpw',
                hybrid=True,
            )
            ef = ref_calc.get_fermi_level()
            if ef is not None and np.isfinite(ef):
                self.Ground_fermi_level = ef
                return ef
        except Exception as e:
            parprint(f"\033[93mWARNING:\033[0m Could not read Fermi level from ground-state file: {e}")
        if calc is not None:
            try:
                ef = calc.get_fermi_level()
                if ef is not None and np.isfinite(ef):
                    return ef
            except Exception as e:
                parprint("\033[93mWARNING:\033[0m Failed to read Fermi level from provided calculator:", e)
        raise ValueError('No finite GPAW hybrid Fermi-level reference is available.')

    def doscalc(self):
        """Run the DOS workflow using the selected DFT engine."""
        if self.Engine == 'GPAW':
            return self._doscalc_gpaw()

        if self.Engine == 'QE':
            return self._doscalc_qe()

        raise ValueError(
            f"Unsupported DFT engine: {self.Engine}"
        )
        
    def _doscalc_gpaw(self):
        """Prepare GPAW eigenvalues and export DOS and orbital projections."""

        # -------------------------------------------------------------
        # DOS CALCULATION
        # -------------------------------------------------------------

        time21 = time.time()
        parprint("Starting DOS calculation...")

        hybrid = self.engine.is_hybrid(self.XC_calc)
        
        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )

        if hybrid:
            # Hybrids can NOT use fixed_density(): the exchange operator
            # depends on the occupied orbitals, not only on the density. We
            # therefore read the eigenvalues stored in the converged ground
            # state and reference them to the ground-state Fermi level.
            parprint(
                'Passing DOS NSCF calculations '
                '(using ground-state eigenvalues for hybrid)...'
            )

        dos_kpoint_density, dos_kpoint_size, dos_gamma = (
            resolve_stage_kpoint_settings(
                stage_density=self.DOS_kpts_density,
                stage_size=(
                    self.DOS_kpts_x,
                    self.DOS_kpts_y,
                    self.DOS_kpts_z,
                ),
                stage_gamma=self.DOS_gamma,
                ground_density=self.Ground_kpts_density,
                ground_size=(
                    self.Ground_kpts_x,
                    self.Ground_kpts_y,
                    self.Ground_kpts_z,
                ),
                ground_gamma=ground_gamma,
                atoms=self.bulk_configuration,
            )
        )

        dos_settings = resolve_dos_settings(
            self.Engine,
            self.DOS_integration,
            self.DOS_width,
            self.Occupation,
        )
        dos_occupation = dos_settings['electronic_occupation']

        calc = self.engine.prepare_dos_calc(
            filename=self.struct+'-GROUND-GPAW-Result-State.gpw',
            hybrid=hybrid,
            txt=self.struct+f'-DOS-{self.Engine}-Log-DOS.txt',
            convergence=self.scf_settings['convergence'],
            occupations=dos_occupation,
            kpoint_density=dos_kpoint_density,
            kpoint_size=dos_kpoint_size,
            gamma=dos_gamma,
            nbands=self.DOS_num_of_bands,
        )

        self.bulk_configuration = _gpaw_saved_reference_atoms(
            calc, self.Spin_calc, self.bulk_configuration,
        )
        self.config.bulk_configuration = self.bulk_configuration

        if hybrid:
            ef = self.hybrid_fermi_level(calc)
        else:
            ef = calc.get_fermi_level()

        # Keep GPAW DAT energies on the same E - Ef axis as the DOS graph and QE exports.
        chem_sym = self.bulk_configuration.get_chemical_symbols()

        if ef is None or not np.isfinite(ef):
            raise ValueError('GPAW DOS requires a finite Fermi-level reference.')

        # Use the DOS-stage eigenvalues, k-point grid and projector weights.
        # Hybrid preparation deliberately returns the converged ground state.
        rawdos = create_gpaw_dos_calculator(calc, soc=self.SOC_calc)

        if self.SOC_calc:
            parprint("Calculating Total DOS with Spin-Orbit Coupling...")
            if ensure_gpaw_soc_dos_weights(rawdos, len(calc.get_bz_k_points())):
                parprint('Restored full-BZ SOC DOS weights after MPI eigenvalue collection.')
            shifted_energies = np.linspace(self.Energy_min, self.Energy_max, self.DOS_npoints)
            energies = shifted_energies + ef
            dos = np.asarray(rawdos.raw_dos(
                energies, spin=None, width=dos_settings['width_ev']), dtype=float)
            if dos.shape != energies.shape or not np.isfinite(dos).all():
                raise ValueError('GPAW SOC DOS returned an invalid spectrum.')

            with paropen(self.struct+'-DOS-GPAW-Result-DOS-SOC.dat', "w") as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for en, d in zip(shifted_energies, dos):
                    print(en, d, file=fd)

            # Use explicit figure creation to avoid memory overlap
            if world.rank == 0:
                fig_soc, ax_soc = plt.subplots(figsize=(8, 6))
                ax_soc.plot(shifted_energies, dos, 'purple', label='DOS (SOC)')
                ax_soc.set_xlabel(self._t("fig_dos_xlabel"))
                ax_soc.set_ylabel(self._t("fig_dos_ylabel"))
                ax_soc.set_xlim(self.Energy_min, self.Energy_max)
                ax_soc.legend()

                if np.max(dos) > 0.0:
                    autoscale_y(ax_soc)
                else:
                    ax_soc.set_ylim(0, 1)

                plt.tight_layout()
                plt.savefig(self.struct+'-DOS-GPAW-Graph-DOS-SOC.png', dpi=300)
                plt.close(fig_soc)

            parprint("Spin-Orbit Total DOS is computed. PDOS is not computed for SOC.")
            return

        if self.Spin_calc == True:
            # ==========================================
            # SPIN DOWN CALCULATIONS
            # ==========================================
            parprint("Calculating and saving Raw PDOS for spin down...")

            energies = rawdos.get_energies(npoints=self.DOS_npoints)
            shifted_energies = energies - ef

            pdossweightsdown = [0.0] * self.DOS_npoints
            pdospweightsdown = [0.0] * self.DOS_npoints
            pdospxweightsdown = [0.0] * self.DOS_npoints
            pdospyweightsdown = [0.0] * self.DOS_npoints
            pdospzweightsdown = [0.0] * self.DOS_npoints
            pdosdweightsdown = [0.0] * self.DOS_npoints
            pdosdxyweightsdown = [0.0] * self.DOS_npoints
            pdosdyzweightsdown = [0.0] * self.DOS_npoints
            pdosd3z2_r2weightsdown = [0.0] * self.DOS_npoints
            pdosdzxweightsdown = [0.0] * self.DOS_npoints
            pdosdx2_y2weightsdown = [0.0] * self.DOS_npoints
            pdosfweightsdown = [0.0] * self.DOS_npoints
            totaldosweightsdown = [0.0] * self.DOS_npoints

            with paropen(self.struct+'-DOS-GPAW-Result-Raw-PDOS-Each-Atom-Down.dat', "w") as fd:
                print("AtomIndex(1) Element(1) " + table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dzx, dyz, dx2_y2, dxy, f-total, TOTAL'), file=fd)
                for j in range(0, self.bulk_configuration.get_global_number_of_atoms()):
                    pdoss = rawdos.raw_pdos(energies, a=j, l=0, m=None, spin=1, width=dos_settings['width_ev'])
                    pdosp = rawdos.raw_pdos(energies, a=j, l=1, m=None, spin=1, width=dos_settings['width_ev'])
                    pdospx = rawdos.raw_pdos(energies, a=j, l=1, m=2, spin=1, width=dos_settings['width_ev'])
                    pdospy = rawdos.raw_pdos(energies, a=j, l=1, m=0, spin=1, width=dos_settings['width_ev'])
                    pdospz = rawdos.raw_pdos(energies, a=j, l=1, m=1, spin=1, width=dos_settings['width_ev'])
                    pdosd = rawdos.raw_pdos(energies, a=j, l=2, m=None, spin=1, width=dos_settings['width_ev'])
                    pdosdxy = rawdos.raw_pdos(energies, a=j, l=2, m=0, spin=1, width=dos_settings['width_ev'])
                    pdosdyz = rawdos.raw_pdos(energies, a=j, l=2, m=1, spin=1, width=dos_settings['width_ev'])
                    pdosd3z2_r2 = rawdos.raw_pdos(energies, a=j, l=2, m=2, spin=1, width=dos_settings['width_ev'])
                    pdosdzx = rawdos.raw_pdos(energies, a=j, l=2, m=3, spin=1, width=dos_settings['width_ev'])
                    pdosdx2_y2 = rawdos.raw_pdos(energies, a=j, l=2, m=4, spin=1, width=dos_settings['width_ev'])
                    pdosf = rawdos.raw_pdos(energies, a=j, l=3, m=None, spin=1, width=dos_settings['width_ev'])
                    dosspdf = pdoss + pdosp + pdosd + pdosf
                    pdossweightsdown = pdossweightsdown + pdoss
                    pdospweightsdown = pdospweightsdown + pdosp
                    pdospxweightsdown = pdospxweightsdown + pdospx
                    pdospyweightsdown = pdospyweightsdown + pdospy
                    pdospzweightsdown = pdospzweightsdown + pdospz
                    pdosdweightsdown = pdosdweightsdown + pdosd
                    pdosdxyweightsdown = pdosdxyweightsdown + pdosdxy
                    pdosdyzweightsdown = pdosdyzweightsdown + pdosdyz
                    pdosd3z2_r2weightsdown = pdosd3z2_r2weightsdown + pdosd3z2_r2
                    pdosdzxweightsdown = pdosdzxweightsdown + pdosdzx
                    pdosdx2_y2weightsdown = pdosdx2_y2weightsdown + pdosdx2_y2
                    pdosfweightsdown = pdosfweightsdown + pdosf
                    totaldosweightsdown = totaldosweightsdown + dosspdf

                    for x in zip(shifted_energies, pdoss, pdosp, pdospz, pdospx, pdospy, pdosd, pdosd3z2_r2, pdosdzx, pdosdyz, pdosdx2_y2, pdosdxy, pdosf, dosspdf):
                        print(j + 1, chem_sym[j], *x, sep=" ", file=fd)

            parprint("Saving DOS for spin down...")
            dosweightsdown = rawdos.raw_dos(energies, spin=1, width=dos_settings['width_ev'])
            with paropen(self.struct+f'-DOS-{self.Engine}-Result-DOS-Down.dat', "w") as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for x in zip(shifted_energies, dosweightsdown):
                    print(*x, sep=" ", file=fd)

            parprint("Saving PDOS for spin down...")
            with paropen(self.struct+f'-DOS-{self.Engine}-Result-PDOS-Down.dat', "w") as fd:
                print(table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dzx, dyz, dx2_y2, dxy, f-total, TOTAL'), file=fd)
                for x in zip(shifted_energies, pdossweightsdown, pdospweightsdown, pdospzweightsdown, pdospxweightsdown, pdospyweightsdown, pdosdweightsdown, pdosd3z2_r2weightsdown, pdosdzxweightsdown, pdosdyzweightsdown, pdosdx2_y2weightsdown, pdosdxyweightsdown, pdosfweightsdown, totaldosweightsdown):
                    print(*x, sep=" ", file=fd)

            # ==========================================
            # SPIN UP CALCULATIONS
            # ==========================================
            parprint("Calculating and saving Raw PDOS for spin up...")
            energies = rawdos.get_energies(npoints=self.DOS_npoints)
            shifted_energies = energies - ef

            pdossweightsup = [0.0] * self.DOS_npoints
            pdospweightsup = [0.0] * self.DOS_npoints
            pdospxweightsup = [0.0] * self.DOS_npoints
            pdospyweightsup = [0.0] * self.DOS_npoints
            pdospzweightsup = [0.0] * self.DOS_npoints
            pdosdweightsup = [0.0] * self.DOS_npoints
            pdosdxyweightsup = [0.0] * self.DOS_npoints
            pdosdyzweightsup = [0.0] * self.DOS_npoints
            pdosd3z2_r2weightsup = [0.0] * self.DOS_npoints
            pdosdzxweightsup = [0.0] * self.DOS_npoints
            pdosdx2_y2weightsup = [0.0] * self.DOS_npoints
            pdosfweightsup = [0.0] * self.DOS_npoints
            totaldosweightsup = [0.0] * self.DOS_npoints

            with paropen(self.struct+'-DOS-GPAW-Result-Raw-PDOS-Each-Atom-Up.dat', "w") as fd:
                print("AtomIndex(1) Element(1) " + table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dzx, dyz, dx2_y2, dxy, f-total, TOTAL'), file=fd)
                for j in range(0, self.bulk_configuration.get_global_number_of_atoms()):
                    pdoss = rawdos.raw_pdos(energies, a=j, l=0, m=None, spin=0, width=dos_settings['width_ev'])
                    pdosp = rawdos.raw_pdos(energies, a=j, l=1, m=None, spin=0, width=dos_settings['width_ev'])
                    pdospx = rawdos.raw_pdos(energies, a=j, l=1, m=2, spin=0, width=dos_settings['width_ev'])
                    pdospy = rawdos.raw_pdos(energies, a=j, l=1, m=0, spin=0, width=dos_settings['width_ev'])
                    pdospz = rawdos.raw_pdos(energies, a=j, l=1, m=1, spin=0, width=dos_settings['width_ev'])
                    pdosd = rawdos.raw_pdos(energies, a=j, l=2, m=None, spin=0, width=dos_settings['width_ev'])
                    pdosdxy = rawdos.raw_pdos(energies, a=j, l=2, m=0, spin=0, width=dos_settings['width_ev'])
                    pdosdyz = rawdos.raw_pdos(energies, a=j, l=2, m=1, spin=0, width=dos_settings['width_ev'])
                    pdosd3z2_r2 = rawdos.raw_pdos(energies, a=j, l=2, m=2, spin=0, width=dos_settings['width_ev'])
                    pdosdzx = rawdos.raw_pdos(energies, a=j, l=2, m=3, spin=0, width=dos_settings['width_ev'])
                    pdosdx2_y2 = rawdos.raw_pdos(energies, a=j, l=2, m=4, spin=0, width=dos_settings['width_ev'])
                    pdosf = rawdos.raw_pdos(energies, a=j, l=3, m=None, spin=0, width=dos_settings['width_ev'])
                    dosspdf = pdoss + pdosp + pdosd + pdosf
                    pdossweightsup = pdossweightsup + pdoss
                    pdospweightsup = pdospweightsup + pdosp
                    pdospxweightsup = pdospxweightsup + pdospx
                    pdospyweightsup = pdospyweightsup + pdospy
                    pdospzweightsup = pdospzweightsup + pdospz
                    pdosdweightsup = pdosdweightsup + pdosd
                    pdosdxyweightsup = pdosdxyweightsup + pdosdxy
                    pdosdyzweightsup = pdosdyzweightsup + pdosdyz
                    pdosd3z2_r2weightsup = pdosd3z2_r2weightsup + pdosd3z2_r2
                    pdosdzxweightsup = pdosdzxweightsup + pdosdzx
                    pdosdx2_y2weightsup = pdosdx2_y2weightsup + pdosdx2_y2
                    pdosfweightsup = pdosfweightsup + pdosf
                    totaldosweightsup = totaldosweightsup + dosspdf

                    for x in zip(shifted_energies, pdoss, pdosp, pdospz, pdospx, pdospy, pdosd, pdosd3z2_r2, pdosdzx, pdosdyz, pdosdx2_y2, pdosdxy, pdosf, dosspdf):
                        print(j + 1, chem_sym[j], *x, sep=" ", file=fd)

            parprint("Saving DOS for spin up...")
            dosweightsup = rawdos.raw_dos(energies, spin=0, width=dos_settings['width_ev'])
            with paropen(self.struct+f'-DOS-{self.Engine}-Result-DOS-Up.dat', "w") as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for x in zip(shifted_energies, dosweightsup):
                    print(*x, sep=" ", file=fd)

            parprint("Saving PDOS for spin up...")
            with paropen(self.struct+f'-DOS-{self.Engine}-Result-PDOS-Up.dat', "w") as fd:
                print(table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dzx, dyz, dx2_y2, dxy, f-total, TOTAL'), file=fd)
                for x in zip(shifted_energies, pdossweightsup, pdospweightsup, pdospzweightsup, pdospxweightsup, pdospyweightsup, pdosdweightsup, pdosd3z2_r2weightsup, pdosdzxweightsup, pdosdyzweightsup, pdosdx2_y2weightsup, pdosdxyweightsup, pdosfweightsup, totaldosweightsup):
                    print(*x, sep=" ", file=fd)

        else:
            # ==========================================
            # NON-SPIN CALCULATIONS
            # ==========================================
            parprint("Calculating and saving Raw PDOS...")

            energies = rawdos.get_energies(npoints=self.DOS_npoints)
            shifted_energies = energies - ef

            totaldosweights = [0.0] * self.DOS_npoints
            pdossweights = [0.0] * self.DOS_npoints
            pdospweights = [0.0] * self.DOS_npoints
            pdospxweights = [0.0] * self.DOS_npoints
            pdospyweights = [0.0] * self.DOS_npoints
            pdospzweights = [0.0] * self.DOS_npoints
            pdosdweights = [0.0] * self.DOS_npoints
            pdosdxyweights = [0.0] * self.DOS_npoints
            pdosdyzweights = [0.0] * self.DOS_npoints
            pdosd3z2_r2weights = [0.0] * self.DOS_npoints
            pdosdzxweights = [0.0] * self.DOS_npoints
            pdosdx2_y2weights = [0.0] * self.DOS_npoints
            pdosfweights = [0.0] * self.DOS_npoints

            with paropen(self.struct+'-DOS-GPAW-Result-Raw-PDOS-Each-Atom.dat', "w") as fd:
                print("AtomIndex(1) Element(1) " + table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dzx, dyz, dx2_y2, dxy, f-total, TOTAL'), file=fd)
                for j in range(0, self.bulk_configuration.get_global_number_of_atoms()):
                    pdoss = rawdos.raw_pdos(energies, a=j, l=0, m=None, spin=None, width=dos_settings['width_ev'])
                    pdosp = rawdos.raw_pdos(energies, a=j, l=1, m=None, spin=None, width=dos_settings['width_ev'])
                    pdospx = rawdos.raw_pdos(energies, a=j, l=1, m=2, spin=None, width=dos_settings['width_ev'])
                    pdospy = rawdos.raw_pdos(energies, a=j, l=1, m=0, spin=None, width=dos_settings['width_ev'])
                    pdospz = rawdos.raw_pdos(energies, a=j, l=1, m=1, spin=None, width=dos_settings['width_ev'])
                    pdosd = rawdos.raw_pdos(energies, a=j, l=2, m=None, spin=None, width=dos_settings['width_ev'])
                    pdosdxy = rawdos.raw_pdos(energies, a=j, l=2, m=0, spin=None, width=dos_settings['width_ev'])
                    pdosdyz = rawdos.raw_pdos(energies, a=j, l=2, m=1, spin=None, width=dos_settings['width_ev'])
                    pdosd3z2_r2 = rawdos.raw_pdos(energies, a=j, l=2, m=2, spin=None, width=dos_settings['width_ev'])
                    pdosdzx = rawdos.raw_pdos(energies, a=j, l=2, m=3, spin=None, width=dos_settings['width_ev'])
                    pdosdx2_y2 = rawdos.raw_pdos(energies, a=j, l=2, m=4, spin=None, width=dos_settings['width_ev'])
                    pdosf = rawdos.raw_pdos(energies, a=j, l=3, m=None, spin=None, width=dos_settings['width_ev'])

                    dosspdf = pdoss + pdosp + pdosd + pdosf

                    # Accumulate orbital-resolved PDOS over atoms.
                    pdossweights = pdossweights + pdoss
                    pdospweights = pdospweights + pdosp
                    pdospxweights = pdospxweights + pdospx
                    pdospyweights = pdospyweights + pdospy
                    pdospzweights = pdospzweights + pdospz
                    pdosdweights = pdosdweights + pdosd
                    pdosdxyweights = pdosdxyweights + pdosdxy
                    pdosdyzweights = pdosdyzweights + pdosdyz
                    pdosd3z2_r2weights = pdosd3z2_r2weights + pdosd3z2_r2
                    pdosdzxweights = pdosdzxweights + pdosdzx
                    pdosdx2_y2weights = pdosdx2_y2weights + pdosdx2_y2
                    pdosfweights = pdosfweights + pdosf
                    totaldosweights = totaldosweights + dosspdf

                    for x in zip(shifted_energies, pdoss, pdosp, pdospz, pdospx, pdospy, pdosd, pdosd3z2_r2, pdosdzx, pdosdyz, pdosdx2_y2, pdosdxy, pdosf, dosspdf):
                        print(j + 1, chem_sym[j], *x, sep=" ", file=fd)

            parprint("Saving DOS...")
            dosweights = rawdos.raw_dos(energies, spin=None, width=dos_settings['width_ev'])
            with paropen(self.struct+f'-DOS-{self.Engine}-Result-DOS.dat', "w") as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for x in zip(shifted_energies, dosweights):
                    print(*x, sep=" ", file=fd)

            parprint("Saving PDOS...")
            with paropen(self.struct+f'-DOS-{self.Engine}-Result-PDOS.dat', "w") as fd:
                print(table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dzx, dyz, dx2_y2, dxy, f-total, TOTAL'), file=fd)
                for x in zip(shifted_energies, pdossweights, pdospweights, pdospzweights, pdospxweights, pdospyweights, pdosdweights, pdosd3z2_r2weights, pdosdzxweights, pdosdyzweights, pdosdx2_y2weights, pdosdxyweights, pdosfweights, totaldosweights):
                    print(*x, sep=" ", file=fd)

        time22 = time.time()

        with paropen(self.struct+f'-TIMINGS-{self.Engine}-Log-Timings.txt', 'a') as f1:
            print(f'DOS calculation: {round((time22-time21),2)}', file=f1)

        if world.rank == 0:
            import pandas as pd
            fig, ax = plt.subplots(figsize=(8, 6))

            if self.Spin_calc == True:
                downf = pd.read_csv(self.struct+f'-DOS-{self.Engine}-Result-DOS-Down.dat', header=None, sep=r'\s+', skiprows=1)
                upf = pd.read_csv(self.struct+f'-DOS-{self.Engine}-Result-DOS-Up.dat', header=None, sep=r'\s+', skiprows=1)

                ax.plot(downf[0], -1.0*downf[1], 'r', linewidth=1.5, label='Spin Down')
                ax.plot(upf[0], upf[1], 'b', linewidth=1.5, label='Spin Up')

                ax.fill_between(downf[0], 0, -1.0*downf[1], facecolor='red', alpha=0.2)
                ax.fill_between(upf[0], 0, upf[1], facecolor='blue', alpha=0.2)

            else:
                dosf = pd.read_csv(self.struct+f'-DOS-{self.Engine}-Result-DOS.dat', header=None, sep=r'\s+', skiprows=1)

                ax.plot(dosf[0], dosf[1], 'b', linewidth=1.5)
                ax.fill_between(dosf[0], 0, dosf[1], facecolor='blue', alpha=0.2)

            # Localized axis labels.
            ax.set_xlabel(self._t("fig_dos_xlabel"))
            ax.set_ylabel(self._t("fig_dos_ylabel"))

            # Mark the Fermi-level reference at zero.
            ax.axvline(x=0, color='k', linestyle='--', linewidth=1)
            ax.axhline(y=0, color='k', linewidth=0.8)

            # The plotted energies are already relative to the Fermi level.
            ax.set_xlim(self.Energy_min, self.Energy_max)

            autoscale_y(ax)

            plt.tight_layout()
            plt.savefig(self.struct+f'-DOS-{self.Engine}-Graph-DOS.png', dpi=300)

            # Release the figure before subsequent calculations.
            plt.close(fig)

    def _doscalc_qe(self):
        """Run the DOS preparation workflow using Quantum ESPRESSO."""
        time21 = time.time()

        parprint(
            "Starting QE DOS calculation..."
        )

        if self.Mode != 'PW':
            parprint(
                "\033[91mERROR:\033[0m "
                "Quantum ESPRESSO DOS calculations "
                "support PW mode only."
            )
            sys.exit(1)

        try:
            validated_xc = self.engine.validate_qe_xc(
                self.XC_calc,
                pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                allow_hybrid=True,
            )
        except ValueError as exc:
            parprint(
                f"\033[91mERROR:\033[0m {exc}"
            )
            sys.exit(1)

        hybrid = str(
            validated_xc
        ).strip().lower() in {
            'hse06',
            'hse03',
            'pbe0',
        }

        ground_state_dir = Path(
            self.struct
            + '-GROUND-QE-Result-State'
        )

        if not self.engine.has_qe_state(
            ground_state_dir,
            prefix='nanoworks',
        ):
            parprint(
                "\033[91mERROR:\033[0m "
                + str(ground_state_dir)
                + " does not contain a valid QE ground-state result. "
                "Complete the ground-state calculation first."
            )
            sys.exit(1)

        from nanoworks.engine.qe import resolve_qe_stage_nbands
        stage_bands = resolve_qe_stage_nbands(
            self.DOS_num_of_bands, ground_state_dir,
            ground_nbands=getattr(self, 'Ground_num_of_bands', None),
        )

        state_dir = (
            Path(
                self.struct
                + '-DOS-QE-Result-State'
            )
            if hybrid
            else ground_state_dir
        )

        try:
            pseudo_dir, pseudopotentials = (
                self._qe_pseudo_configuration()
            )
        except (FileNotFoundError, RuntimeError, ValueError) as exc:
            parprint(
                f"\033[91mERROR:\033[0m {exc}"
            )
            sys.exit(1)

        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )

        (
            dos_kpoint_density,
            dos_kpoint_size,
            dos_gamma,
        ) = resolve_stage_kpoint_settings(
            stage_density=self.DOS_kpts_density,
            stage_size=(
                self.DOS_kpts_x,
                self.DOS_kpts_y,
                self.DOS_kpts_z,
            ),
            stage_gamma=self.DOS_gamma,
            ground_density=self.Ground_kpts_density,
            ground_size=(
                self.Ground_kpts_x,
                self.Ground_kpts_y,
                self.Ground_kpts_z,
            ),
            ground_gamma=ground_gamma,
            atoms=self.bulk_configuration,
        )

        dos_settings = resolve_dos_settings(
            self.Engine,
            self.DOS_integration,
            self.DOS_width,
            self.Occupation,
        )
        dos_occupation = dos_settings['electronic_occupation']

        magnetic_moments = None

        if self.Spin_calc:
            magnetic_moments = (
                resolve_initial_magnetic_moments(
                    atoms=self.bulk_configuration,
                    magmom_per_atom=self.Magmom_per_atom,
                    magmom_single_atom=(
                        self.Magmom_single_atom
                    ),
                )
            )

        if hybrid:
            scf_input_file = Path(
                self.struct
                + '-DOS-QE-Input-Hybrid-SCF.in'
            )

            scf_output_file = Path(
                self.struct
                + '-DOS-QE-Log-Hybrid-SCF.txt'
            )
        else:
            input_file = Path(
                self.struct
                + '-DOS-QE-Input-NSCF.in'
            )

            output_file = Path(
                self.struct
                + '-DOS-QE-Log-NSCF.txt'
            )

        workflow = None
        result = None

        if not hybrid:
            try:
                workflow = self.engine.run_nscf(
                    atoms=self.bulk_configuration,
                    input_file=input_file,
                    output_file=output_file,
                    state_dir=state_dir,
                    pseudopotentials=pseudopotentials,
                    pseudo_dir=pseudo_dir,
                    cutoff_ev=self.Wavefunction_cutoff,
                    density_cutoff_ratio=self.Density_cutoff_ratio,
                    exx_kpoint_density=self.EXX_kpoint_density,
                    exx_cutoff_ev=self.EXX_cutoff,
                    kpoint_density=dos_kpoint_density,
                    kpoint_size=dos_kpoint_size,
                    gamma=dos_gamma,
                    total_charge=self.Total_charge,
                    nbands=stage_bands,
                    spinpol=self.Spin_calc,
                    spin_orbit=getattr(self, 'SOC_calc', False),
                    magnetic_moments=magnetic_moments,
                    hubbard_u=self.Hubbard_U,
                    xc_calc=self.XC_calc,
                    pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                    exx_fraction=self.XC_exx_fraction,
                    omega=self.XC_omega,
                    occupation=dos_occupation,
                    **self._qe_scf_settings(),
                    **self._qe_electrostatic_settings(),
                    **self._qe_dispersion_settings(),
                    parallel_cores=self.parallel_cores,
                    executable='pw.x',
                    prefix='nanoworks',
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    f"QE DOS NSCF calculation failed: {exc}"
                )
                raise

            result = workflow['result']

            parprint(
                "QE DOS NSCF calculation finished."
            )

        if self.DOS_npoints is None or int(self.DOS_npoints) < 2:
            raise ValueError(
                "DOS_npoints must be at least 2 for QE DOS calculations."
            )

        energy_reference_ev = None
        energy_reference_source = None

        dos_emin_absolute = None
        dos_emax_absolute = None

        if not hybrid:
            ground_result = getattr(self, '_qe_ground_result', None)
            if ground_result is None:
                ground_result = _load_qe_ground_reference(
                    self.struct, self.engine
                )
            try:
                energy_reference = _resolve_qe_spectral_reference(
                    self.engine, ground_result, result
                )
            except ValueError as exc:
                raise RuntimeError(
                    'QE DOS requires a Fermi or band-edge energy '
                    'reference from the ground state or NSCF calculation.'
                ) from exc

            energy_reference_ev = energy_reference['energy_ev']
            energy_reference_source = energy_reference['source']

            parprint(
                'QE DOS energy reference: '
                f'{energy_reference_ev:.8f} eV '
                f'({energy_reference_source})'
            )

            dos_emin_absolute = (
                float(energy_reference_ev)
                + float(self.Energy_min)
            )

            dos_emax_absolute = (
                float(energy_reference_ev)
                + float(self.Energy_max)
            )

        delta_e = (
            float(self.Energy_max)
            - float(self.Energy_min)
        ) / (
            int(self.DOS_npoints) - 1
        )

        dos_input_file = Path(
            self.struct
            + '-DOS-QE-Input-DOS.in'
        )

        dos_output_file = Path(
            self.struct
            + f'-DOS-{self.Engine}-Log-DOS.txt'
        )

        dos_data_file = Path(
            self.struct
            + '-DOS-QE-Result-Raw-DOS.dat'
        )

        pdos_input_file = Path(
            self.struct
            + '-DOS-QE-Input-PDOS.in'
        )

        pdos_output_file = Path(
            self.struct
            + '-DOS-QE-Log-PDOS.txt'
        )

        pdos_prefix = Path(
            self.struct
            + '-DOS-QE-Result-Raw-PDOS'
        )

        bz_sum = dos_settings['bz_sum']
        degauss = (
            self.engine.ev_to_rydberg(dos_settings['degauss_ev'])
            if dos_settings['degauss_ev'] is not None
            else None
        )
        ngauss = dos_settings['ngauss']

        if hybrid:
            parprint(
                "Starting QE hybrid SCF, DOS and PDOS workflow..."
            )

            try:
                hybrid_workflow = self.engine.run_hybrid_dos(
                    atoms=self.bulk_configuration,
                    scf_input_file=scf_input_file,
                    scf_output_file=scf_output_file,
                    dos_input_file=dos_input_file,
                    dos_output_file=dos_output_file,
                    dos_file=dos_data_file,
                    pdos_input_file=pdos_input_file,
                    pdos_output_file=pdos_output_file,
                    pdos_prefix=pdos_prefix,
                    state_dir=state_dir,
                    pseudopotentials=pseudopotentials,
                    pseudo_dir=pseudo_dir,
                    cutoff_ev=self.Wavefunction_cutoff,
                    density_cutoff_ratio=self.Density_cutoff_ratio,
                    exx_kpoint_density=self.EXX_kpoint_density,
                    exx_cutoff_ev=self.EXX_cutoff,
                    kpoint_density=dos_kpoint_density,
                    kpoint_size=dos_kpoint_size,
                    gamma=dos_gamma,
                    total_charge=self.Total_charge,
                    nbands=stage_bands,
                    spinpol=self.Spin_calc,
                    magnetic_moments=magnetic_moments,
                    hubbard_u=self.Hubbard_U,
                    xc_calc=self.XC_calc,
                    pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                    exx_fraction=self.XC_exx_fraction,
                    omega=self.XC_omega,
                    occupation=dos_occupation,
                    **self._qe_scf_settings(),
                    **self._qe_electrostatic_settings(),
                    **self._qe_dispersion_settings(),
                    emin=self.Energy_min,
                    emax=self.Energy_max,
                    delta_e=delta_e,
                    bz_sum=bz_sum,
                    degauss=degauss,
                    ngauss=ngauss,
                    parallel_cores=self.parallel_cores,
                    relative_to_fermi=True,
                    scf_executable='pw.x',
                    dos_executable='dos.x',
                    projwfc_executable='projwfc.x',
                    prefix='nanoworks',
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    f"QE hybrid DOS workflow failed: {exc}"
                )
                raise

            workflow = hybrid_workflow['scf']
            result = workflow['result']
            energy_reference_ev = hybrid_workflow.get(
                'energy_reference_ev',
                hybrid_workflow.get('fermi_energy_ev'),
            )
            energy_reference_source = (
                hybrid_workflow.get('energy_reference', {})
                .get('source')
            )

            if energy_reference_ev is None:
                raise RuntimeError(
                    "QE hybrid DOS requires an energy reference from "
                    "the hybrid SCF calculation."
                )

            dos_workflow = hybrid_workflow['dos']
            pdos_workflow = hybrid_workflow['pdos']

            parprint(
                "QE hybrid SCF, DOS and PDOS workflow finished."
            )

            reference_suffix = ''

            if energy_reference_source is not None:
                reference_suffix = (
                    f' ({energy_reference_source})'
                )

            parprint(
                'Hybrid DOS energy reference: '
                f'{energy_reference_ev:.8f} eV'
                f'{reference_suffix}'
            )
        else:
            parprint(
                "Starting QE total DOS calculation..."
            )

            try:
                dos_workflow = self.engine.run_dos(
                    input_file=dos_input_file,
                    output_file=dos_output_file,
                    state_dir=state_dir,
                    dos_file=dos_data_file,
                    emin=dos_emin_absolute,
                    emax=dos_emax_absolute,
                    delta_e=delta_e,
                    bz_sum=bz_sum,
                    degauss=degauss,
                    ngauss=ngauss,
                    parallel_cores=self.parallel_cores,
                    executable='dos.x',
                    prefix='nanoworks',
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    f"QE total DOS calculation failed: {exc}"
                )
                raise

            parprint(
                "QE total DOS calculation finished."
            )

        parprint(
            "QE DOS data saved to: "
            f"{dos_workflow['dos_file']}"
        )
        
        dos_result = self.engine.parse_dos_output(
            dos_workflow['dos_file']
        )

        if (
            dos_result['spin_polarized']
            != bool(self.Spin_calc)
        ):
            raise RuntimeError(
                "QE DOS spin channels do not match "
                "the requested Spin_calc setting."
            )

        shifted_energies = [
            energy - energy_reference_ev
            for energy in dos_result['energies_ev']
        ]

        if self.Spin_calc:
            dos_up_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-DOS-Up.dat'
            )

            dos_down_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-DOS-Down.dat'
            )

            with dos_up_file.open(
                'w',
                encoding='utf-8',
            ) as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for energy, dos_value in zip(
                    shifted_energies,
                    dos_result['dos_up'],
                ):
                    print(
                        energy,
                        dos_value,
                        sep=' ',
                        file=fd,
                    )

            with dos_down_file.open(
                'w',
                encoding='utf-8',
            ) as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for energy, dos_value in zip(
                    shifted_energies,
                    dos_result['dos_down'],
                ):
                    print(
                        energy,
                        dos_value,
                        sep=' ',
                        file=fd,
                    )

            parprint(
                "Saving spin-resolved DOS..."
            )

        else:
            csv_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-DOS.dat'
            )

            with csv_file.open(
                'w',
                encoding='utf-8',
            ) as fd:
                print("Energy(eV) DOS(states/eV)", file=fd)
                for energy, dos_value in zip(
                    shifted_energies,
                    dos_result['dos'],
                ):
                    print(
                        energy,
                        dos_value,
                        sep=' ',
                        file=fd,
                    )

            parprint(
                "Saving DOS..."
            )

        if world.rank == 0:
            fig, ax = plt.subplots(
                figsize=(8, 6)
            )

            energies = np.array(
                shifted_energies
            )

            if self.Spin_calc:
                dos_up = np.array(
                    dos_result['dos_up']
                )

                dos_down = np.array(
                    dos_result['dos_down']
                )

                ax.plot(
                    energies,
                    dos_up,
                    'b',
                    linewidth=1.5,
                    label='Spin Up',
                )

                ax.plot(
                    energies,
                    -dos_down,
                    'r',
                    linewidth=1.5,
                    label='Spin Down',
                )

                ax.fill_between(
                    energies,
                    0,
                    dos_up,
                    facecolor='blue',
                    alpha=0.2,
                )

                ax.fill_between(
                    energies,
                    0,
                    -dos_down,
                    facecolor='red',
                    alpha=0.2,
                )

                ax.legend()

            else:
                dos_values = np.array(
                    dos_result['dos']
                )

                ax.plot(
                    energies,
                    dos_values,
                    'b',
                    linewidth=1.5,
                )

                ax.fill_between(
                    energies,
                    0,
                    dos_values,
                    facecolor='blue',
                    alpha=0.2,
                )

            ax.set_xlabel(
                self._t("fig_dos_xlabel")
            )

            ax.set_ylabel(
                self._t("fig_dos_ylabel")
            )

            ax.axvline(
                x=0,
                color='k',
                linestyle='--',
                linewidth=1,
            )

            ax.axhline(
                y=0,
                color='k',
                linewidth=0.8,
            )

            ax.set_xlim(
                self.Energy_min,
                self.Energy_max,
            )

            autoscale_y(
                ax
            )

            plt.tight_layout()

            plt.savefig(
                self.struct
                + f'-DOS-{self.Engine}-Graph-DOS.png',
                dpi=300,
            )

            plt.close(
                fig
            )

        if not hybrid:
            parprint(
                "Starting QE projected DOS calculation..."
            )

            try:
                pdos_workflow = self.engine.run_projwfc(
                    input_file=pdos_input_file,
                    output_file=pdos_output_file,
                    state_dir=state_dir,
                    pdos_prefix=pdos_prefix,
                    emin=dos_emin_absolute,
                    emax=dos_emax_absolute,
                    delta_e=delta_e,
                    degauss=degauss,
                    ngauss=ngauss,
                    parallel_cores=self.parallel_cores,
                    executable='projwfc.x',
                    prefix='nanoworks',
                    spin_orbit=getattr(
                        self,
                        'SOC_calc',
                        False,
                    ),
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    f"QE projected DOS calculation failed: {exc}"
                )
                raise

        parprint(
            "QE projected DOS calculation finished."
        )

        parprint(
            "QE PDOS summary saved to: "
            f"{pdos_workflow['pdos_tot_file']}"
        )
        
        pdos_result = self.engine.aggregate_projwfc_pdos(
            pdos_workflow['pdos_prefix']
        )

        if (
            pdos_result['spin_polarized']
            != bool(self.Spin_calc)
        ):
            raise RuntimeError(
                "QE PDOS spin channels do not match "
                "the requested Spin_calc setting."
            )

        if (
            pdos_result['spin_orbit']
            != bool(self.SOC_calc)
        ):
            raise RuntimeError(
                'QE PDOS angular-momentum channels do not match '
                'the requested SOC_calc setting.'
            )

        pdos_shifted_energies = [
            energy - energy_reference_ev
            for energy in pdos_result['energies_ev']
        ]

        def write_pdos_csv(
            output_path,
            projection,
        ):
            with output_path.open(
                'w',
                encoding='utf-8',
            ) as fd:
                print(
                    table_header('Energy, s-total, p-total, pz, px, py, d-total, d3z2_r2, dxz, dyz, dx2_y2, dxy, f-total, TOTAL'),
                    file=fd,
                )

                for values in zip(
                    pdos_shifted_energies,
                    projection['s_total'],
                    projection['p_total'],
                    projection['pz'],
                    projection['px'],
                    projection['py'],
                    projection['d_total'],
                    projection['d3z2_r2'],
                    projection['dxz'],
                    projection['dyz'],
                    projection['dx2_y2'],
                    projection['dxy'],
                    projection['f_total'],
                    projection['total'],
                ):
                    print(
                        *values,
                        sep=' ',
                        file=fd,
                    )

        def write_soc_pdos_csv(
            output_path,
            projection,
        ):
            j_labels = sorted(
                projection['j_totals'],
                key=lambda label: (
                    'spdf'.index(label[0]),
                    float(label.split('_j', 1)[1]),
                ),
            )

            with output_path.open(
                'w',
                encoding='utf-8',
            ) as fd:
                print(
                    *(
                        'Energy(eV)',
                        's-total(states/eV)',
                        'p-total(states/eV)',
                        'd-total(states/eV)',
                        'f-total(states/eV)',
                        *(label + '(states/eV)' for label in j_labels),
                        'TOTAL(states/eV)',
                    ),
                    sep=' ',
                    file=fd,
                )

                for index, energy in enumerate(
                    pdos_shifted_energies
                ):
                    print(
                        *(
                            energy,
                            projection['s_total'][index],
                            projection['p_total'][index],
                            projection['d_total'][index],
                            projection['f_total'][index],
                            *(
                                projection['j_totals'][label][index]
                                for label in j_labels
                            ),
                            projection['total'][index],
                        ),
                        sep=' ',
                        file=fd,
                    )

        if self.SOC_calc:
            pdos_csv_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-PDOS.dat'
            )

            write_soc_pdos_csv(
                pdos_csv_file,
                pdos_result,
            )

            parprint(
                'Saving total-angular-momentum-resolved SOC PDOS...'
            )

            parprint(
                'Nanoworks SOC PDOS data saved to: '
                f'{pdos_csv_file}'
            )

        elif self.Spin_calc:
            pdos_up_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-PDOS-Up.dat'
            )

            pdos_down_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-PDOS-Down.dat'
            )

            write_pdos_csv(
                pdos_up_file,
                pdos_result['spin_up'],
            )

            write_pdos_csv(
                pdos_down_file,
                pdos_result['spin_down'],
            )

            parprint(
                "Saving spin-resolved PDOS..."
            )

            parprint(
                "Nanoworks spin-up PDOS data saved to: "
                f"{pdos_up_file}"
            )

            parprint(
                "Nanoworks spin-down PDOS data saved to: "
                f"{pdos_down_file}"
            )

        else:
            pdos_csv_file = Path(
                self.struct
                + f'-DOS-{self.Engine}-Result-PDOS.dat'
            )

            write_pdos_csv(
                pdos_csv_file,
                pdos_result,
            )

            parprint(
                "Saving PDOS..."
            )

            parprint(
                "Nanoworks PDOS data saved to: "
                f"{pdos_csv_file}"
            )
        
        time22 = time.time()

        with paropen(
            self.struct + f'-TIMINGS-{self.Engine}-Log-Timings.txt',
            'a',
        ) as f1:
            print(
                f'DOS calculation: '
                f'{round((time22-time21),2)}',
                file=f1,
            )
    
    def bandcalc(self):
        """Run the band-structure workflow using the selected DFT engine."""
        if self.Engine == 'GPAW':
            return self._bandcalc_gpaw()

        if self.Engine == 'QE':
            return self._bandcalc_qe()

        raise ValueError(
            f"Unsupported DFT engine: {self.Engine}"
        )

    def _bandcalc_qe(self):
        """Run the Quantum ESPRESSO band-structure workflow."""
        time31 = time.time()

        parprint(
            "Starting QE band structure calculation..."
        )

        if self.Mode != 'PW':
            parprint(
                "\033[91mERROR:\033[0m "
                "Quantum ESPRESSO band calculations "
                "support PW mode only."
            )
            sys.exit(1)

        try:
            validated_xc = self.engine.validate_qe_xc(
                self.XC_calc,
                pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                allow_hybrid=True,
            )
        except ValueError as exc:
            parprint(
                f"\033[91mERROR:\033[0m {exc}"
            )
            sys.exit(1)

        hybrid = str(
            validated_xc
        ).strip().lower() in {
            'hse06',
            'hse03',
            'pbe0',
        }

        ground_state_dir = Path(
            self.struct
            + '-GROUND-QE-Result-State'
        )

        if not self.engine.has_qe_state(
            ground_state_dir,
            prefix='nanoworks',
        ):
            parprint(
                "\033[91mERROR:\033[0m "
                + str(ground_state_dir)
                + " does not contain a valid QE ground-state result. "
                "Complete the ground-state calculation first."
            )
            sys.exit(1)

        from nanoworks.engine.qe import resolve_qe_stage_nbands
        stage_bands = resolve_qe_stage_nbands(
            self.Band_num_of_bands, ground_state_dir,
            ground_nbands=getattr(self, 'Ground_num_of_bands', None),
        )

        state_dir = (
            Path(
                self.struct
                + '-BAND-QE-Result-State'
            )
            if hybrid
            else ground_state_dir
        )

        try:
            pseudo_dir, pseudopotentials = (
                self._qe_pseudo_configuration()
            )
        except (FileNotFoundError, RuntimeError, ValueError) as exc:
            parprint(
                f"\033[91mERROR:\033[0m {exc}"
            )
            sys.exit(1)

        magnetic_moments = None

        if self.Spin_calc:
            magnetic_moments = (
                resolve_initial_magnetic_moments(
                    atoms=self.bulk_configuration,
                    magmom_per_atom=self.Magmom_per_atom,
                    magmom_single_atom=(
                        self.Magmom_single_atom
                    ),
                )
            )

        try:
            band_path = self.engine.build_band_path(
                self.bulk_configuration,
                path=self.Band_path,
                npoints=self.Band_npoints,
            )
        except (TypeError, ValueError) as exc:
            parprint(
                "\033[91mERROR:\033[0m "
                f"QE band path could not be prepared: {exc}"
            )
            raise

        if hybrid:
            input_file = Path(
                self.struct
                + '-BAND-QE-Input-Hybrid-SCF.in'
            )
            output_file = Path(
                self.struct
                + '-BAND-QE-Log-Hybrid-SCF.txt'
            )
            bands_input_file = Path(
                self.struct
                + '-BAND-QE-Input-Bands.x.in'
            )
            bands_output_file = Path(
                self.struct
                + '-BAND-QE-Log-Bands.x.txt'
            )
            band_data_file = Path(
                self.struct
                + '-BAND-QE-Result-Bands.x.dat'
            )
        else:
            input_file = Path(
                self.struct
                + '-BAND-QE-Input-Bands.in'
            )
            output_file = Path(
                self.struct
                + f'-BAND-{self.Engine}-Log-Bands.txt'
            )

        projection_input_file = Path(
            self.struct
            + '-BAND-QE-Input-Projections.in'
        )

        projection_output_file = Path(
            self.struct
            + '-BAND-QE-Log-Projections.txt'
        )

        projection_prefix = Path(
            self.struct
            + '-BAND-QE-Result-Projections'
        )

        try:
            if hybrid:
                hybrid_gamma = (
                    self.Gamma
                    if self.Ground_gamma is None
                    else self.Ground_gamma
                )

                band_mesh = (
                    self.engine.resolve_qe_kpoint_size(
                        self.bulk_configuration,
                        density=self.Ground_kpts_density,
                        size=(
                            self.Ground_kpts_x,
                            self.Ground_kpts_y,
                            self.Ground_kpts_z,
                        ),
                    )
                )

                hybrid_workflow = (
                    self.engine.run_hybrid_bands(
                        atoms=self.bulk_configuration,
                        scf_input_file=input_file,
                        scf_output_file=output_file,
                        bands_input_file=bands_input_file,
                        bands_output_file=bands_output_file,
                        state_dir=state_dir,
                        band_file=band_data_file,
                        pseudopotentials=pseudopotentials,
                        pseudo_dir=pseudo_dir,
                        cutoff_ev=self.Wavefunction_cutoff,
                        density_cutoff_ratio=self.Density_cutoff_ratio,
                        exx_kpoint_density=self.EXX_kpoint_density,
                        exx_cutoff_ev=self.EXX_cutoff,
                        band_path=band_path,
                        qpoint_grid=band_mesh,
                        kpoint_size=band_mesh,
                        gamma=hybrid_gamma,
                        total_charge=self.Total_charge,
                        nbands=stage_bands,
                        spinpol=self.Spin_calc,
                        magnetic_moments=magnetic_moments,
                        hubbard_u=self.Hubbard_U,
                        xc_calc=self.XC_calc,
                        pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                        exx_fraction=self.XC_exx_fraction,
                        omega=self.XC_omega,
                        occupation=self.Occupation,
                        **self._qe_scf_settings(),
                        **self._qe_electrostatic_settings(),
                        **self._qe_dispersion_settings(),
                        parallel_cores=self.parallel_cores,
                        scf_executable='pw.x',
                        bands_executable='bands.x',
                        prefix='nanoworks',
                        projected_band=(
                            self.Projected_band_plot
                        ),
                        projections=self.Projections,
                        projection_input_file=(
                            projection_input_file
                        ),
                        projection_output_file=(
                            projection_output_file
                        ),
                        projection_prefix=(
                            projection_prefix
                        ),
                        projection_executable='projwfc.x',
                    )
                )
                workflow = {
                    'result': hybrid_workflow[
                        'scf'
                    ][
                        'result'
                    ],
                    'bands': hybrid_workflow[
                        'band_data'
                    ],
                    'band_projections': hybrid_workflow[
                        'band_projections'
                    ],
                    'hybrid_workflow': hybrid_workflow,
                }
            else:
                workflow = self.engine.run_bands(
                    atoms=self.bulk_configuration,
                    input_file=input_file,
                    output_file=output_file,
                    state_dir=state_dir,
                    pseudopotentials=pseudopotentials,
                    pseudo_dir=pseudo_dir,
                    cutoff_ev=self.Wavefunction_cutoff,
                    density_cutoff_ratio=self.Density_cutoff_ratio,
                    exx_kpoint_density=self.EXX_kpoint_density,
                    exx_cutoff_ev=self.EXX_cutoff,
                    band_path=band_path,
                    total_charge=self.Total_charge,
                    nbands=stage_bands,
                    spinpol=self.Spin_calc,
                    spin_orbit=getattr(self, 'SOC_calc', False),
                    magnetic_moments=magnetic_moments,
                    hubbard_u=self.Hubbard_U,
                    xc_calc=self.XC_calc,
                    pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
                    exx_fraction=self.XC_exx_fraction,
                    omega=self.XC_omega,
                    occupation=self.Occupation,
                    **self._qe_scf_settings(),
                    **self._qe_electrostatic_settings(),
                    **self._qe_dispersion_settings(),
                    parallel_cores=self.parallel_cores,
                    executable='pw.x',
                    prefix='nanoworks',
                    projected_band=(
                        self.Projected_band_plot
                    ),
                    projections=self.Projections,
                    projection_input_file=(
                        projection_input_file
                    ),
                    projection_output_file=(
                        projection_output_file
                    ),
                    projection_prefix=(
                        projection_prefix
                    ),
                    projection_executable='projwfc.x',
                )
        except Exception as exc:
            parprint(
                "\033[91mERROR:\033[0m "
                f"QE band calculation failed: {exc}"
            )
            raise

        reference_candidates = []

        if hybrid:
            reference_candidates.append(
                workflow['result']
            )

        ground_result = getattr(self, '_qe_ground_result', None)
        if ground_result is None:
            ground_result = _load_qe_ground_reference(self.struct, self.engine)
        if ground_result is not None:
            reference_candidates.append(ground_result)

        if not hybrid:
            reference_candidates.append(
                workflow['result']
            )

        try:
            reference = _resolve_qe_spectral_reference(
                self.engine,
                reference_candidates[0] if reference_candidates else None,
                reference_candidates[1] if len(reference_candidates) > 1 else None,
            )
        except ValueError as exc:
            raise RuntimeError(
                "QE band reference energy could not be resolved "
                "from either the ground-state or band calculation."
            ) from exc

        bands = workflow[
            'bands'
        ]

        band_projections = workflow[
            'band_projections'
        ]

        if self.Projected_band_plot:
            if band_projections is None:
                raise RuntimeError(
                    "QE projected-band calculation "
                    "did not return projection data."
                )

            projection_count = len(
                band_projections[
                    'up'
                ][
                    'projections'
                ]
            )

            parprint(
                "QE band projections prepared: "
                f"{projection_count} selection(s)."
            )

            parprint(
                "QE band projection data prefix: "
                f"{projection_prefix}"
            )

        parprint(
            "QE band calculation finished."
        )

        parprint(
            "QE band k-points: "
            f"{bands['nkpoints']}"
        )

        parprint(
            "QE bands per k-point: "
            f"{bands['nbands']}"
        )

        parprint(
            "QE band reference energy: "
            f"{reference['energy_ev']:.8f} eV "
            f"({reference['source']})"
        )

        band_data = (
            self.engine.prepare_qe_band_data(
                bands=bands,
                band_path=band_path,
                reference_energy=reference[
                    'energy_ev'
                ],
            )
        )

        distances = band_data[
            'distances'
        ]

        run_optical_exports(lambda: write_band_path_table(
            self.struct + '-BAND-QE-Result-KPath.dat', distances,
            band_data['special_distances'], band_data['labels']))

        if band_data['spin_polarized']:
            band_channels = [
                (
                    'Up',
                    band_data[
                        'eigenvalues_up_ev'
                    ],
                ),
                (
                    'Down',
                    band_data[
                        'eigenvalues_down_ev'
                    ],
                ),
            ]
        else:
            band_channels = [
                (
                    None,
                    band_data[
                        'eigenvalues_ev'
                    ],
                ),
            ]

        for spin_label, eigenvalues in band_channels:
            suffix = (
                f'-{spin_label}'
                if spin_label is not None
                else ''
            )

            band_file = Path(
                self.struct
                + f'-BAND-{self.Engine}-Result-Band'
                + suffix
                + '.dat'
            )

            with paropen(
                band_file,
                'w',
            ) as fd:
                print('KPointIndex(1) Energy(eV)', file=fd)
                for band_index in range(
                    band_data['nbands']
                ):
                    for kpoint_index in range(
                        band_data['nkpoints']
                    ):
                        print(
                            kpoint_index,
                            eigenvalues[
                                kpoint_index
                            ][
                                band_index
                            ],
                            file=fd,
                        )

                    print(
                        file=fd,
                    )

            xyyy_file = Path(
                self.struct
                + f'-BAND-{self.Engine}-Result-Band'
                + suffix
                + '-XYYY.dat'
            )

            with paropen(
                xyyy_file,
                'w',
            ) as fd:
                print('KPointIndex(1) ' + ' '.join(f'Band_{i + 1}(eV)' for i in range(band_data['nbands'])), file=fd)
                for kpoint_index, values in enumerate(
                    eigenvalues
                ):
                    print(
                        kpoint_index,
                        *values,
                        file=fd,
                    )

            parprint(
                "QE band data saved to: "
                f"{band_file}"
            )

            parprint(
                "QE XYYY band data saved to: "
                f"{xyyy_file}"
            )

        time32 = time.time()

        with paropen(
            self.struct
            + f'-TIMINGS-{self.Engine}-Log-Timings.txt',
            'a',
        ) as f1:
            print(
                f'Band calculation: '
                f'{round((time32-time31), 2)}',
                file=f1,
            )

        if world.rank == 0:
            fig, ax = plt.subplots(
                figsize=(8, 6)
            )

            if band_data['spin_polarized']:
                plot_channels = [
                    (
                        band_data[
                            'eigenvalues_up_ev'
                        ],
                        'blue',
                        '-',
                        'Spin up',
                    ),
                    (
                        band_data[
                            'eigenvalues_down_ev'
                        ],
                        'red',
                        '--',
                        'Spin down',
                    ),
                ]
            else:
                plot_channels = [
                    (
                        band_data[
                            'eigenvalues_ev'
                        ],
                        'blue',
                        '-',
                        None,
                    ),
                ]

            for (
                channel_values,
                color,
                linestyle,
                channel_label,
            ) in plot_channels:
                energy_array = np.array(
                    channel_values
                )

                for band_index in range(
                    band_data['nbands']
                ):
                    ax.plot(
                        distances,
                        energy_array[
                            :,
                            band_index,
                        ],
                        color=color,
                        linestyle=linestyle,
                        linewidth=1.0,
                        label=(
                            channel_label
                            if band_index == 0
                            else None
                        ),
                    )

            if band_data['spin_polarized']:
                ax.legend()

            for special_distance in band_data[
                'special_distances'
            ]:
                ax.axvline(
                    x=special_distance,
                    color='black',
                    linewidth=0.6,
                    alpha=0.5,
                )

            ax.axhline(
                y=0.0,
                color='black',
                linestyle='--',
                linewidth=0.8,
            )

            labels = [
                (
                    r'$\Gamma$'
                    if label in {
                        'G',
                        'Gamma',
                        'Γ',
                    }
                    else label
                )
                for label in band_data[
                    'labels'
                ]
            ]

            ax.set_xticks(
                band_data[
                    'special_distances'
                ]
            )

            ax.set_xticklabels(
                labels
            )

            ax.set_ylabel(
                self._t(
                    "fig_band_ylabel"
                )
            )

            ax.set_xlim(
                distances[0],
                distances[-1],
            )

            ax.set_ylim(
                self.Energy_min,
                self.Energy_max,
            )

            plt.tight_layout()

            graph_file = Path(
                self.struct
                + f'-BAND-{self.Engine}-Graph-Band.png'
            )

            plt.savefig(
                graph_file,
                dpi=300,
            )

            plt.close(
                fig
            )

            parprint(
                "QE band graph saved to: "
                f"{graph_file}"
            )

        if self.Projected_band_plot:
            parprint(
                "Drawing QE projected bands..."
            )

            self._draw_projectedband_qe(
                band_data=band_data,
                band_projections=(
                    band_projections
                ),
            )

    def _draw_projectedband_qe(
        self,
        band_data,
        band_projections,
    ):
        """Draw QE projected-band graphs."""
        if world.rank != 0:
            return

        if band_projections is None:
            raise RuntimeError(
                "QE projected-band data is missing."
            )

        from matplotlib.lines import Line2D

        distances = np.asarray(
            band_data['distances'],
            dtype=float,
        )

        labels = [
            (
                r'$\Gamma$'
                if label in {
                    'G',
                    'Gamma',
                    'Γ',
                }
                else label
            )
            for label in band_data[
                'labels'
            ]
        ]

        if band_data['spin_polarized']:
            channels = [
                (
                    'Up',
                    band_data[
                        'eigenvalues_up_ev'
                    ],
                    band_projections[
                        'up'
                    ],
                ),
                (
                    'Down',
                    band_data[
                        'eigenvalues_down_ev'
                    ],
                    band_projections[
                        'down'
                    ],
                ),
            ]
        else:
            channels = [
                (
                    None,
                    band_data[
                        'eigenvalues_ev'
                    ],
                    band_projections[
                        'up'
                    ],
                ),
            ]

        for (
            spin_label,
            eigenvalues,
            projection_data,
        ) in channels:
            if projection_data is None:
                raise RuntimeError(
                    "QE projected-band data is missing "
                    f"for spin channel: {spin_label}"
                )

            energy_array = np.asarray(
                eigenvalues,
                dtype=float,
            )

            csv_suffix = '' if spin_label is None else f'-{spin_label}'
            projection_csv = self.engine.write_qe_band_projection_csv(
                self.struct + '-BAND-QE-Result-Projected-Band'
                + csv_suffix + '.dat',
                distances=distances,
                eigenvalues=eigenvalues,
                projection_data=projection_data,
            )
            parprint(f'QE projected-band DAT saved to: {projection_csv}')

            expected_shape = (
                band_data['nkpoints'],
                band_data['nbands'],
            )

            if energy_array.shape != expected_shape:
                raise RuntimeError(
                    "QE projected-band energies have "
                    "an inconsistent shape."
                )

            fig, ax = plt.subplots(
                figsize=(8, 6)
            )

            for band_index in range(
                band_data['nbands']
            ):
                ax.plot(
                    distances,
                    energy_array[
                        :,
                        band_index,
                    ],
                    color='gray',
                    linewidth=0.5,
                    zorder=1,
                )

            legend_handles = []

            for projection in projection_data[
                'projections'
            ]:
                weight_array = np.asarray(
                    projection[
                        'weights'
                    ],
                    dtype=float,
                )

                if weight_array.shape != expected_shape:
                    plt.close(
                        fig
                    )

                    raise RuntimeError(
                        "QE projected-band weights have "
                        "an inconsistent shape."
                    )

                marker_sizes = (
                    np.maximum(
                        weight_array,
                        0.0,
                    )
                    * 80.0
                )

                for band_index in range(
                    band_data['nbands']
                ):
                    ax.scatter(
                        distances,
                        energy_array[
                            :,
                            band_index,
                        ],
                        s=marker_sizes[
                            :,
                            band_index,
                        ],
                        color=projection[
                            'color'
                        ],
                        zorder=2,
                        alpha=0.6,
                        edgecolors='none',
                    )

                legend_handles.append(
                    Line2D(
                        [0],
                        [0],
                        marker='o',
                        linestyle='None',
                        markerfacecolor=(
                            projection[
                                'color'
                            ]
                        ),
                        markeredgecolor='none',
                        markersize=8,
                        label=projection[
                            'label'
                        ],
                    )
                )

            ax.set_xticks(
                band_data[
                    'special_distances'
                ]
            )

            ax.set_xticklabels(
                labels
            )

            ax.set_ylabel(
                self._t(
                    "fig_band_ylabel"
                )
            )

            ax.set_ylim(
                self.Energy_min,
                self.Energy_max,
            )

            ax.set_xlim(
                distances[0],
                distances[-1],
            )

            ax.axhline(
                y=0.0,
                color='black',
                linewidth=1.0,
                linestyle='-',
            )

            for special_distance in band_data[
                'special_distances'
            ]:
                ax.axvline(
                    x=special_distance,
                    color='black',
                    linewidth=0.5,
                    linestyle='--',
                )

            if legend_handles:
                ax.legend(
                    handles=legend_handles,
                    loc='lower left',
                    frameon=True,
                    fontsize=10,
                )

            plt.tight_layout()

            if spin_label is None:
                graph_file = Path(
                    self.struct
                    + '-BAND-QE-Graph-Projected-Band.png'
                )
            else:
                graph_file = Path(
                    self.struct
                    + '-BAND-QE-Graph-Projected-Band'
                    + f'-Spin-{spin_label}.png'
                )

            plt.savefig(
                graph_file,
                dpi=300,
            )

            plt.close(
                fig
            )

            parprint(
                "QE projected-band graph saved to: "
                f"{graph_file}"
            )

    def _bandcalc_gpaw(self):
        """Calculate and export GPAW band energies along the specified k-point path."""

        # -------------------------------------------------------------
        # BAND STRUCTURE CALCULATION
        # -------------------------------------------------------------

        if self.SOC_calc and self.Projected_band_plot:
            raise NotImplementedError('GPAW SOC projected bands are not supported.')

        # Start Band calc
        time31 = time.time()
        parprint("Starting band structure calculation...")

        hybrid = self.engine.is_hybrid(self.XC_calc)

        calc = self.engine.prepare_band_calc(
            filename=self.struct+'-GROUND-GPAW-Result-State.gpw',
            hybrid=hybrid,
            path=self.Band_path,
            npoints=self.Band_npoints,
            txt=self.struct+f'-BAND-{self.Engine}-Log-Bands.txt',
            occupations=self.Occupation,
            convergence=self.scf_settings['convergence'],
            nbands=self.Band_num_of_bands,
        )

        calc.get_potential_energy()
        self.bulk_configuration = _gpaw_saved_reference_atoms(
            calc, self.Spin_calc, self.bulk_configuration,
        )
        self.config.bulk_configuration = self.bulk_configuration
        ef = self.hybrid_fermi_level(calc) if hybrid else calc.get_fermi_level()
        if ef is None or not np.isfinite(ef):
            raise ValueError('GPAW bands require a finite Fermi-level reference.')
        bs = calc.band_structure()
        band_npoints = len(bs.path.kpts)

        Band_num_of_bands = calc.get_number_of_bands()
        parprint('Num of bands:'+str(Band_num_of_bands))

        distances, special_distances, labels = bs.path.get_linear_kpoint_axis()
        run_optical_exports(lambda: write_band_path_table(
            self.struct + '-BAND-GPAW-Result-KPath.dat', distances, special_distances, labels))

        if self.SOC_calc:
            parprint("Applying Spin-Orbit Coupling to Band Structure...")
            soc = gpaw_soc_eigenstates(calc)
            eps_skn = np.array([np.real(soc.eigenvalues())]) - ef
            # SOC eigenstates mix the collinear spin channels.
            spin_labels = None
        elif self.Spin_calc:
            eps_skn = np.array([[calc.get_eigenvalues(k, spin)
                                 for k in range(band_npoints)]
                                for spin in range(2)]) - ef
            spin_labels = ['Up', 'Down']
        else:
            eps_skn = np.array([[calc.get_eigenvalues(k, 0)
                                for k in range(band_npoints)]]) - ef
            spin_labels = None

        # The output rank writes both formats from memory. Propagate failures
        # to every MPI rank instead of reading partially written shared files.
        run_optical_exports(lambda: write_band_energy_tables(
            self.struct + '-BAND-GPAW', eps_skn, spin_labels))

        time32 = time.time()
        with paropen(self.struct+f'-TIMINGS-{self.Engine}-Log-Timings.txt', 'a') as f1:
            print('Band calculation: ', round((time32-time31),2), end="\n", file=f1)

        # JSON, DAT and live plots share the same E - Ef axis, including SOC.
        from ase.spectrum.band_structure import BandStructure
        saved_bands = BandStructure(path=bs.path, energies=eps_skn, reference=0.0)
        def export_band_state_and_plot():
            saved_bands.write(self.struct + '-BAND-GPAW-Result-State.json')
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots()
            try:
                saved_bands.plot(ax=ax, filename=self.struct + '-BAND-GPAW-Graph-Band.png',
                                 show=False, emin=self.Energy_min, emax=self.Energy_max,
                                 ylabel=self._t("fig_band_ylabel"))
            finally:
                plt.close(fig)
        run_optical_exports(export_band_state_and_plot)

        if self.Projected_band_plot:
            self._draw_projectedband(calc, reference_energy=ef)


    def _draw_projectedband(self, calc, reference_energy=None):
        """
        Internal method for dftsolve class to plot projected band structures.
        """

        if self.SOC_calc:
            raise NotImplementedError('GPAW SOC projected bands are not supported.')

        from gpaw.dos import get_projector_numbers

        nspins = calc.get_number_of_spins()

        filename = f"{self.struct}-BAND-GPAW-Graph-Projected-Band.png"

        Projections = self.Projections

        if not Projections:
            if world.rank == 0:
                print(
                    "Warning: 'Projections' list is missing "
                    "in config. Auto-generating total projection..."
                )

            total_atoms = len(
                calc.get_atoms()
            )

            Projections = [{
                'atoms': list(
                    range(total_atoms)
                ),
                'orbital': None,
                'color': 'blue',
                'label': 'Total Contribution',
            }]

        bs = calc.band_structure()
        reference_energy = bs.reference if reference_energy is None else reference_energy
        if reference_energy is None or not np.isfinite(reference_energy):
            raise ValueError('GPAW projected bands require a finite energy reference.')

        x, x_special, labels = bs.path.get_linear_kpoint_axis()

        band_slice = calc.wfs.bd.get_slice()

        for spin_index in range(nspins):
            if nspins == 1:
                filename = f"{self.struct}-BAND-GPAW-Graph-Projected-Band.png"
            else:
                spin_label = "Up" if spin_index == 0 else "Down"
                filename = f"{self.struct}-BAND-GPAW-Graph-Projected-Band-Spin-{spin_label}.png"

            energies = bs.energies[spin_index] - reference_energy
            nbands = energies.shape[1]
            projection_data = []


            for proj in Projections:
                atom_indices = proj.get('atoms', [])
                orbital = proj.get('orbital', None)
                if isinstance(orbital, str):
                    orbital = orbital.strip().lower()
                    if orbital not in ('s', 'p', 'd', 'f'):
                        raise ValueError('Projected-band orbitals must be s/p/d/f.')
                    orbital = 'spdf'.index(orbital)
                if orbital is not None and (isinstance(orbital, bool) or orbital not in (0, 1, 2, 3)):
                    raise ValueError('Projected-band orbitals must be s/p/d/f or 0/1/2/3.')
                color = proj.get('color', 'blue')
                label = proj.get('label', f"Atoms: {atom_indices}")

                # Local projection weights.
                weights_local = np.zeros(energies.shape)

                for kpt in calc.wfs.kpt_u:
                    # Skip if the k-point doesn't belong to the current spin channel
                    if kpt.s != spin_index:
                        continue
                    k = kpt.k  # Global k-point index
                    P_ani = kpt.P_ani
                    for a in atom_indices:
                        if a in P_ani:
                            if orbital is not None:
                                setup = calc.wfs.setups[a]
                                proj_indices = get_projector_numbers(setup, orbital)
                                w_n = np.sum(np.abs(P_ani[a][:, proj_indices])**2, axis=1)
                            else:
                                w_n = np.sum(np.abs(P_ani[a])**2, axis=1)
                            # Accumulate weights in the global k-point row and local band slice.
                            weights_local[k, band_slice] += w_n

                calc.world.sum(weights_local)
                if not np.isfinite(weights_local).all() or (weights_local < 0).any():
                    raise ValueError('GPAW projected-band weights must be finite and nonnegative.')

                projection_data.append((weights_local, color, label))

            legend_handles = []
            def export_projected_plot():
                import matplotlib.pyplot as plt
                from matplotlib.lines import Line2D
                fig, ax = plt.subplots(figsize=(8, 6))

                try:
                    # background standard bands
                    for n in range(nbands):
                        ax.plot(x, energies[:, n], color='gray', lw=0.5, zorder=1)

                    for weights, color, label in projection_data:
                        # Draw all scatter points without legend labels
                        for n in range(nbands):
                            ax.scatter(
                                x,
                                energies[:, n],
                                s=weights[:, n] * 80,
                                color=color,
                                zorder=2,
                                alpha=0.6,
                                edgecolors='none'
                            )

                        # One fixed-size legend entry
                        legend_handles.append(
                            Line2D(
                                [0], [0],
                                marker='o',
                                linestyle='None',
                                markerfacecolor=color,
                                markeredgecolor='none',
                                markersize=8,
                                label=label
                            )
                        )

                    ax.set_xticks(x_special)
                    ax.set_xticklabels(labels)
                    ax.set_ylabel(self._t("fig_band_ylabel"))
                    ax.set_ylim(self.Energy_min, self.Energy_max)
                    ax.set_xlim(x[0], x[-1])
                    ax.axhline(0, color='black', lw=1.0, ls='-')
                    for x_loc in x_special:
                        ax.axvline(x_loc, color='black', lw=0.5, ls='--')

                    if legend_handles:
                        ax.legend(handles=legend_handles,
                                  loc='lower left',
                                  frameon=True,
                                  fontsize=10)

                    plt.tight_layout()
                    plt.savefig(filename, dpi=300)
                finally:
                    plt.close(fig)
            run_optical_exports(export_projected_plot)


    def densitycalc(self):
        """Run the electron-density workflow for the selected engine."""

        if self.Engine == 'GPAW':
            return self._densitycalc_gpaw()

        if self.Engine == 'QE':
            return self._densitycalc_qe()

        raise ValueError(
            "Unsupported electron-density engine: "
            f"{self.Engine}"
        )

    def _densitycalc_gpaw(self):
        """Export pseudo and all-electron densities from a saved GPAW ground state."""

        # -------------------------------------------------------------
        # ALL-ELECTRON DENSITY
        # -------------------------------------------------------------

        # Electron-density calculation.
        time41 = time.time()
        parprint("Starting All-electron density calculation...")
        calc = self.engine.load_gpaw_calc(
            self.struct+'-GROUND-GPAW-Result-State.gpw',
            hybrid=self.engine.is_hybrid(self.XC_calc),
            txt=self.struct+'-EDENSITY-GPAW-Log-Calculation.txt',
        )
        self.bulk_configuration = _gpaw_saved_reference_atoms(
            calc, self.Spin_calc, self.bulk_configuration,
        )
        self.config.bulk_configuration = self.bulk_configuration
        self.bulk_configuration.calc = calc
        if self.Spin_calc == True:
            pseudo_density = calc.get_pseudo_density()
            n = calc.get_all_electron_density(gridrefinement=self.Refine_grid)
            npdown = calc.get_pseudo_density(spin=1)
            ndown = calc.get_all_electron_density(spin=1, gridrefinement=self.Refine_grid)
            npup = calc.get_pseudo_density(spin=0)
            nup = calc.get_all_electron_density(spin=0, gridrefinement=self.Refine_grid)
            nzeta = np.divide(nup - ndown, nup + ndown,
                             out=np.zeros_like(nup), where=(nup + ndown) != 0)
            npzeta = np.divide(npup - npdown, npup + npdown,
                              out=np.zeros_like(npup), where=(npup + npdown) != 0)
            # Export spin-down densities in electrons/Bohr³.
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_nall-Down.cube', self.bulk_configuration, data=ndown * Bohr**3)
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_npseudo-Down.cube', self.bulk_configuration, data=npdown * Bohr**3)
            # Export spin-up densities in electrons/Bohr³.
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_nall-Up.cube', self.bulk_configuration, data=nup * Bohr**3)
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_npseudo-Up.cube', self.bulk_configuration, data=npup * Bohr**3)
            # Export total densities in electrons/Bohr³.
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_nall-Total.cube', self.bulk_configuration, data=n * Bohr**3)
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_npseudo-Total.cube', self.bulk_configuration, data=pseudo_density * Bohr**3)
            # Zeta is dimensionless; vacuum grid points use zero polarization.
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_nall-Zeta.cube', self.bulk_configuration, data=nzeta)
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_npseudo-Zeta.cube', self.bulk_configuration, data=npzeta)
        else:
            pseudo_density = calc.get_pseudo_density()
            n = calc.get_all_electron_density(gridrefinement=self.Refine_grid)
            # Export densities in electrons/Bohr³.
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_nall-Total.cube', self.bulk_configuration, data=n * Bohr**3)
            write(self.struct+'-EDENSITY-GPAW-Result-All-electron_npseudo-Total.cube', self.bulk_configuration, data=pseudo_density * Bohr**3)
            
        time42 = time.time()
        with paropen(self.struct+f'-TIMINGS-{self.Engine}-Log-Timings.txt', 'a') as f1:
            print('Density calculation: ', round((time42-time41),2), end="\n", file=f1)

    def _densitycalc_qe(self):
        """Generate QE pseudo-valence electron-density Cube files."""
        self.engine.validate_qe_xc(
            self.XC_calc,
            pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
            allow_hybrid=True,
        )

        state_dir = Path(
            self.struct
            + '-GROUND-QE-Result-State'
        )

        jobs = [
            {
                'label': 'Pseudo-Total',
                'description': 'total pseudo-valence density',
                'plot_num': 0,
                'spin_component': (
                    0
                    if self.Spin_calc
                    else None
                ),
            },
        ]

        if self.Spin_calc:
            jobs.extend([
                {
                    'label': 'Pseudo-Up',
                    'description': 'spin-up pseudo-valence density',
                    'plot_num': 0,
                    'spin_component': 1,
                },
                {
                    'label': 'Pseudo-Down',
                    'description': 'spin-down pseudo-valence density',
                    'plot_num': 0,
                    'spin_component': 2,
                },
                {
                    'label': 'Spin-Density',
                    'description': 'spin density',
                    'plot_num': 6,
                    'spin_component': None,
                },
            ])

        outputs = {}

        for job in jobs:
            label = job[
                'label'
            ]

            parprint(
                "Starting QE "
                + job['description']
                + " calculation..."
            )

            input_file = Path(
                self.struct
                + f'-EDENSITY-QE-Input-{label}.in'
            )

            output_file = Path(
                self.struct
                + f'-EDENSITY-QE-Log-{label}.txt'
            )

            filplot = Path(
                self.struct
                + f'-EDENSITY-QE-Result-{label}.dat'
            )

            cube_file = Path(
                self.struct
                + f'-EDENSITY-QE-Result-{label}.cube'
            )

            try:
                workflow = self.engine.run_pp_density(
                    input_file=input_file,
                    output_file=output_file,
                    state_dir=state_dir,
                    filplot=filplot,
                    cube_file=cube_file,
                    plot_num=job['plot_num'],
                    spin_component=(
                        job['spin_component']
                    ),
                    parallel_cores=self.parallel_cores,
                    executable='pp.x',
                    prefix='nanoworks',
                    spin_orbit=getattr(
                        self,
                        'SOC_calc',
                        False,
                    ),
                )
            except Exception as exc:
                parprint(
                    "\033[91mERROR:\033[0m "
                    "QE electron-density calculation "
                    f"failed for {label}: {exc}"
                )
                raise

            outputs[
                label
            ] = workflow

            parprint(
                "QE "
                + job['description']
                + " written to: "
                + str(cube_file)
            )

        return outputs

    def _plot_qe_phonon_results(
        self,
        output_file,
        band_path,
        frequencies,
        dos_data,
    ):
        """Plot native QE phonon bands and total DOS in THz."""
        output_file = Path(
            output_file
        )
        distances = np.asarray(
            band_path.get('distances', []),
            dtype=float,
        )
        band_frequencies = np.asarray(
            frequencies.get('frequencies_thz', []),
            dtype=float,
        )
        dos_frequencies = np.asarray(
            dos_data.get('frequencies_thz', []),
            dtype=float,
        )
        total_dos = np.asarray(
            dos_data.get('dos', []),
            dtype=float,
        ) / self.engine.THZ_PER_CM_MINUS_ONE

        if (
            distances.ndim != 1
            or distances.size == 0
            or band_frequencies.ndim != 2
            or band_frequencies.shape[0] != distances.size
        ):
            raise ValueError(
                "QE phonon band data dimensions are inconsistent."
            )

        if (
            dos_frequencies.ndim != 1
            or total_dos.ndim != 1
            or dos_frequencies.size == 0
            or dos_frequencies.size != total_dos.size
        ):
            raise ValueError(
                "QE phonon DOS data dimensions are inconsistent."
            )

        special_distances = list(
            band_path.get('special_distances', [])
        )
        labels = list(
            band_path.get('labels', [])
        )

        if len(special_distances) != len(labels):
            raise ValueError(
                "QE phonon high-symmetry labels and positions "
                "do not match."
            )

        display_labels = [
            r'$\Gamma$'
            if label == 'G'
            else label
            for label in labels
        ]

        output_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        fig, (band_ax, dos_ax) = plt.subplots(
            1,
            2,
            figsize=(9, 6),
            sharey=True,
            gridspec_kw={
                'width_ratios': [3, 1],
                'wspace': 0.08,
            },
        )

        try:
            for mode_values in band_frequencies.T:
                band_ax.plot(
                    distances,
                    mode_values,
                    color='tab:blue',
                    linewidth=1.0,
                )

            for position in special_distances:
                band_ax.axvline(
                    position,
                    color='0.65',
                    linewidth=0.7,
                    linestyle='--',
                )

            band_ax.axhline(
                0.0,
                color='black',
                linewidth=0.8,
            )
            band_ax.set_xlim(
                distances[0],
                distances[-1],
            )
            band_ax.set_xticks(
                special_distances
            )
            band_ax.set_xticklabels(
                display_labels
            )
            band_ax.set_xlabel(
                'Wave vector'
            )
            band_ax.set_ylabel(
                'Frequency (THz)'
            )

            dos_ax.plot(
                total_dos,
                dos_frequencies,
                color='tab:red',
                linewidth=1.2,
            )
            dos_ax.fill_betweenx(
                dos_frequencies,
                0.0,
                total_dos,
                color='tab:red',
                alpha=0.2,
            )
            dos_ax.axhline(
                0.0,
                color='black',
                linewidth=0.8,
            )
            dos_ax.set_xlim(
                left=0.0
            )
            dos_ax.set_xlabel(
                'Phonon DOS (1/THz)'
            )
            dos_ax.tick_params(
                axis='y',
                labelleft=False,
            )

            fig.savefig(
                output_file,
                dpi=300,
                bbox_inches='tight',
            )
        finally:
            plt.close(fig)

        return output_file

    def phononcalc(self):
        """Run the phonon workflow using the selected DFT engine."""
        if self.Engine == 'GPAW':
            return self._phononcalc_gpaw()

        if self.Engine == 'QE':
            return self._phononcalc_qe()

        raise ValueError(
            f"Unsupported phonon engine: {self.Engine}"
        )

    def _phononcalc_qe(self):
        """Run the native Quantum ESPRESSO DFPT phonon workflow."""
        if getattr(self, 'Hubbard_U', {}):
            from nanoworks.qe_phonon import prepare_force_plan, run_force_plan
            started = time.time()
            parprint('Starting QE Hubbard-U finite-displacement phonons...')
            pseudo_dir, pseudopotentials = self._qe_pseudo_configuration()
            plan = prepare_force_plan(self.config, self.bulk_configuration,
                                      self.struct, pseudo_dir, pseudopotentials)
            workflow = run_force_plan(plan, parallel_cores=self.parallel_cores)
            with paropen(self.struct + '-TIMINGS-QE-Log-Timings.txt', 'a') as fd:
                print('Phonon calculation: ', round(time.time() - started, 2), file=fd)
            parprint('QE finite-displacement phonon calculations finished.')
            return workflow
        time51 = time.time()

        parprint(
            "Starting native QE phonon calculations..."
        )

        if self.Mode != 'PW':
            raise ValueError(
                "Quantum ESPRESSO phonon calculations support "
                "PW mode only."
            )

        self.engine.validate_qe_xc(
            self.XC_calc,
            pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
        )

        state_dir = Path(
            self.struct
            + '-GROUND-QE-Result-State'
        )

        if not self.engine.has_qe_state(
            state_dir,
            prefix='nanoworks',
        ):
            raise FileNotFoundError(
                f"{state_dir} does not contain a valid QE "
                "ground-state result. Complete the ground-state "
                "calculation before running phonons."
            )

        electronic_overrides = {
            'Phonon_PW_cutoff': self.Phonon_PW_cutoff,
            'Phonon_kpts_x': self.Phonon_kpts_x,
            'Phonon_kpts_y': self.Phonon_kpts_y,
            'Phonon_kpts_z': self.Phonon_kpts_z,
        }
        supplied_overrides = {
            name: value
            for name, value in electronic_overrides.items()
            if value is not None
        }

        if supplied_overrides:
            formatted_overrides = ', '.join(
                f"{name}={value}"
                for name, value in supplied_overrides.items()
            )
            parprint(
                "NOTICE: Native QE DFPT reuses the converged "
                "ground-state cutoff and electronic k-point mesh; "
                "the following GPAW finite-displacement settings "
                "are ignored: "
                + formatted_overrides
            )

        if self.Phonon_displacement != 1.0e-3:
            parprint(
                "NOTICE: Phonon_displacement is ignored by native "
                "QE DFPT because no displaced supercells are used."
            )

        qpoint_grid = (
            self.engine.resolve_qe_phonon_qpoint_grid(
                self.Phonon_supercell
            )
        )
        dos_qpoint_grid = (
            self.Phonon_qpts_x,
            self.Phonon_qpts_y,
            self.Phonon_qpts_z,
        )
        band_path = self.engine.build_band_path(
            self.bulk_configuration,
            path=self.Phonon_path,
            npoints=self.Phonon_npoints,
        )
        parprint(f'Phonon path: {band_path["path"]} '
                 f'({"automatic" if self.Phonon_path is None else "explicit"})')

        fildyn = Path(
            self.struct
            + '-PHONON-QE-Result-Dynamical-Matrix'
        )
        flfrc = Path(
            self.struct
            + '-PHONON-QE-Result-Force-Constants.fc'
        )
        flfrq = Path(
            self.struct
            + '-PHONON-QE-Result-Band.freq'
        )
        fldos = Path(
            self.struct
            + '-PHONON-QE-Result-DOS.dat'
        )

        ph_workflow = self.engine.run_ph(
            input_file=Path(
                self.struct
                + '-PHONON-QE-Input-PH.in'
            ),
            output_file=Path(
                self.struct
                + '-PHONON-QE-Log-PH.txt'
            ),
            state_dir=state_dir,
            fildyn=fildyn,
            qpoint_grid=qpoint_grid,
            parallel_cores=self.parallel_cores,
            executable='ph.x',
            prefix='nanoworks',
        )

        q2r_workflow = self.engine.run_q2r(
            input_file=Path(
                self.struct
                + '-PHONON-QE-Input-Q2R.in'
            ),
            output_file=Path(
                self.struct
                + '-PHONON-QE-Log-Q2R.txt'
            ),
            fildyn=fildyn,
            flfrc=flfrc,
            zasr='no',
            parallel_cores=self.parallel_cores,
            executable='q2r.x',
        )

        band_workflow = self.engine.run_matdyn_band(
            input_file=Path(
                self.struct
                + '-PHONON-QE-Input-Matdyn-Band.in'
            ),
            output_file=Path(
                self.struct
                + '-PHONON-QE-Log-Matdyn-Band.txt'
            ),
            flfrc=flfrc,
            flfrq=flfrq,
            band_path=band_path,
            acoustic_sum_rule=self.Phonon_acoustic_sum_rule,
            parallel_cores=self.parallel_cores,
            executable='matdyn.x',
        )

        dos_workflow = self.engine.run_matdyn_dos(
            input_file=Path(
                self.struct
                + '-PHONON-QE-Input-Matdyn-DOS.in'
            ),
            output_file=Path(
                self.struct
                + '-PHONON-QE-Log-Matdyn-DOS.txt'
            ),
            flfrc=flfrc,
            fldos=fldos,
            qpoint_grid=dos_qpoint_grid,
            acoustic_sum_rule=self.Phonon_acoustic_sum_rule,
            parallel_cores=self.parallel_cores,
            executable='matdyn.x',
        )

        band_data_file = self.engine.write_matdyn_band_data(
            output_file=Path(
                self.struct
                + '-PHONON-QE-Result-Band-THz.dat'
            ),
            band_path=band_path,
            frequencies=band_workflow[
                'frequencies'
            ],
        )
        dos_data_file = self.engine.write_matdyn_dos_data(
            output_file=Path(
                self.struct
                + '-PHONON-QE-Result-DOS-THz.dat'
            ),
            dos_data=dos_workflow[
                'dos'
            ],
        )
        graph_file = self._plot_qe_phonon_results(
            output_file=Path(
                self.struct
                + '-PHONON-QE-Graph-Phonon.png'
            ),
            band_path=band_path,
            frequencies=band_workflow[
                'frequencies'
            ],
            dos_data=dos_workflow[
                'dos'
            ],
        )

        thermal_data = None
        thermal_data_file = None

        if self.Phonon_thermal_calc:
            thermal_data = (
                self.engine.calculate_phonon_thermal_properties(
                    dos_workflow[
                        'dos'
                    ],
                    t_min=self.Phonon_T_min,
                    t_max=self.Phonon_T_max,
                    t_step=self.Phonon_T_step,
                )
            )
            thermal_data_file = (
                self.engine.write_phonon_thermal_properties(
                    output_file=Path(
                        self.struct
                        + '-PHONON-QE-Result-Thermal-Properties.dat'
                    ),
                    thermal_data=thermal_data,
                )
            )
            parprint(
                "QE phonon thermal properties written to: "
                + str(thermal_data_file)
            )
            parprint(
                "QE positive-frequency mode weight used for "
                "thermal integration: "
                f"{thermal_data['integrated_mode_weight']:.8f}"
            )

            if thermal_data['excluded_mode_weight'] > 1.0e-8:
                parprint(
                    "NOTICE: QE phonon thermal integration "
                    "excluded non-positive mode weight: "
                    f"{thermal_data['excluded_mode_weight']:.8f}"
                )

        time52 = time.time()

        with paropen(
            self.struct
            + '-TIMINGS-QE-Log-Timings.txt',
            'a',
        ) as fd:
            print(
                'Phonon calculation: ',
                round(time52 - time51, 2),
                file=fd,
            )

        parprint(
            "Native QE phonon calculations finished."
        )

        return {
            'qpoint_grid': qpoint_grid,
            'dos_qpoint_grid': dos_qpoint_grid,
            'band_path': band_path,
            'ph': ph_workflow,
            'q2r': q2r_workflow,
            'band': band_workflow,
            'dos': dos_workflow,
            'band_data_file': band_data_file,
            'dos_data_file': dos_data_file,
            'graph_file': graph_file,
            'thermal_data': thermal_data,
            'thermal_data_file': thermal_data_file,
        }

    def _phononcalc_gpaw(self):
        summary = self.struct + '-PHONON-GPAW-Result-Summary.json'
        collective_cache_call(write_json_atomic, summary,
            {'status': 'running', 'engine': 'GPAW', 'method': 'finite-displacement'})
        try:
            return self._run_phononcalc_gpaw()
        except (Exception, KeyboardInterrupt) as exc:
            collective_cache_call(write_json_atomic, summary,
                {'status': 'interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed',
                 'engine': 'GPAW', 'method': 'finite-displacement',
                 'error': str(exc) or 'Interrupted'})
            raise

    def _run_phononcalc_gpaw(self):
        """Compute or reuse force constants and export phonon bands, DOS and thermal results."""
        
        from phonopy import Phonopy
        import phonopy
        
        # -------------------------------------------------------------
        # PHONON CALCULATION
        # -------------------------------------------------------------

        time51 = time.time()
        parprint("Starting phonon calculations.")

        if self.engine.is_hybrid(self.XC_calc):
            parprint("\033[93mWARNING:\033[0m Phonon calculations use finite-difference forces; hybrid ("+self.XC_calc+") forces are expensive and unreliable in plane-wave GPAW.")
            parprint("It is recommended to compute phonons with PBE and use hybrids only for the electronic structure.")
            raise NotImplementedError('GPAW hybrid phonons are not supported.')

        ground_path = Path(self.struct+'-GROUND-GPAW-Result-State.gpw')
        calc = self.engine.load_gpaw_calc(str(ground_path))
        self.bulk_configuration = _gpaw_saved_reference_atoms(
            calc, self.Spin_calc, self.bulk_configuration,
        )
        self.config.bulk_configuration = self.bulk_configuration
        self.bulk_configuration.calc = calc

        bulk_configuration_ph = convert_atoms_to_phonopy(self.bulk_configuration)
        phonon = Phonopy(bulk_configuration_ph, self.Phonon_supercell, log_level=1)
        phonon.generate_displacements(distance=self.Phonon_displacement)
        with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
            print("[Phonopy] Atomic displacements:", end="\n", file=f2)
            disps = phonon.displacements
            for d in disps:
                print("[Phonopy] %d %s" % (d[0], d[1:]), end="\n", file=f2)

        calc = self.engine.create_phonon_calc(
            cutoff=self.Phonon_PW_cutoff,
            kpoint_size=(
                self.Phonon_kpts_x,
                self.Phonon_kpts_y,
                self.Phonon_kpts_z,
            ),
            txt=self.struct+'-PHONON-GPAW-Log-Calculation.txt',
            ground_calc=calc,
            supercell_multiplier=int(round(abs(np.linalg.det(self.Phonon_supercell)))),
        )
        calc = _wrap_gpaw_dispersion(
            calc, self.config.vdW_calc, self.config.XC_calc,
        )

        self.bulk_configuration.calc = calc

        path = get_band_path(self.bulk_configuration, self.Phonon_path, self.Phonon_npoints)

        phonon_path = self.struct+'-PHONON-GPAW-Result-Force-Constants.npy'
        sum_rule=self.Phonon_acoustic_sum_rule

        # Old caches without provenance are deliberately recomputed.
        cache_path = Path(self.struct+'-PHONON-GPAW-Result-Cache.json')
        cache_settings = {
            'schema': 2,
            'dispersion': str(self.config.vdW_calc).strip().upper(),
            'ground_state': [ground_path.stat().st_size, ground_path.stat().st_mtime_ns],
            'gpaw_version': getattr(sys.modules.get('gpaw'), '__version__', None),
            'phonopy_version': phonopy.__version__,
            'cutoff': self.Phonon_PW_cutoff,
            'kpoints': [self.Phonon_kpts_x, self.Phonon_kpts_y, self.Phonon_kpts_z],
            'symbols': self.bulk_configuration.get_chemical_symbols(),
            'cell': self.bulk_configuration.cell.tolist(),
            'positions': self.bulk_configuration.get_positions().tolist(),
            'magmoms': self.bulk_configuration.get_initial_magnetic_moments().tolist(),
            'masses': self.bulk_configuration.get_masses().tolist(),
            'supercell': np.asarray(self.Phonon_supercell).tolist(),
            'displacement': self.Phonon_displacement,
            'acoustic_sum_rule': bool(sum_rule),
        }
        cached_constants = collective_cache_call(load_verified_force_constants,
            phonon_path, cache_path, cache_settings, len(phonon.primitive), len(phonon.supercell))
        if cached_constants is None:
            parprint('Phonon force-constant cache is missing, stale or invalid; rebuilding from verified forces.')
            # Invalidate completion before rebuilding, including interrupted runs.
            collective_cache_call(write_json_atomic, cache_path, {})

        if cached_constants is not None:
            with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
                print('Reading FCs from {!r}'.format(phonon_path), end="\n", file=f2)
            phonon.force_constants = cached_constants

        else:
            with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
                print('Computing FCs',end="\n", file=f2)
            supercells = list(phonon.supercells_with_displacements)
            fnames = [self.struct+'-PHONON-GPAW-Result-Supercell-{:04}.npy'.format(i) for i in range(len(supercells))]
            # ASR and masses affect analysis; electronic force SCFs are mass-independent.
            force_settings = {key: value for key, value in cache_settings.items()
                              if key not in ('acoustic_sum_rule', 'masses')}
            set_of_forces = [
                self.load_or_compute_force(fname, calc, supercell,
                    cache_signature=force_signature(force_settings, supercell))
                for (fname, supercell) in zip(fnames, supercells)
            ]
            with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
                print('Building FC matrix', end="\n", file=f2)
            phonon.produce_force_constants(forces=set_of_forces, calculate_full_force_constants=False)
            if sum_rule:
                phonon.symmetrize_force_constants()
            with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
                print('Writing FCs to {!r}'.format(phonon_path), end="\n", file=f2)
            collective_cache_call(save_verified_force_constants, phonon_path, cache_path,
                phonon.force_constants, cache_settings, len(phonon.primitive), len(phonon.supercell))

        summary = self.struct + '-PHONON-GPAW-Result-Summary.json'
        collective_cache_call(write_json_atomic, summary,
            {'status': 'postprocessing', 'engine': 'GPAW', 'method': 'finite-displacement'})
        temperature = ((self.Phonon_T_min, self.Phonon_T_max, self.Phonon_T_step)
                       if self.Phonon_thermal_calc else None)
        provenance = {'xc': self.XC_calc, 'spin_polarized': self.Spin_calc,
            'hubbard_u': getattr(self, 'Hubbard_U', None), 'cache_settings': cache_settings,
            'reused_force_constants': cached_constants is not None}
        plan = collective_cache_call(prepare_gpaw_postprocess_plan, phonon,
            self.struct + '-PHONON-GPAW', self.Phonon_supercell, path,
            (self.Phonon_qpts_x, self.Phonon_qpts_y, self.Phonon_qpts_z), temperature, provenance)
        report = collective_cache_call(postprocess_gpaw_plan, plan, phonon)
        time52 = time.time()
        def write_timings():
            with open(self.struct + f'-TIMINGS-{self.Engine}-Log-Timings.txt', 'a', encoding='utf-8') as stream:
                print('Phonon calculation: ', round(time52 - time51, 2), file=stream)
        collective_cache_call(write_timings)
        collective_cache_call(write_json_atomic, summary, report)
        return report

    def opticalcalc(self):
        """Run the optical workflow using the selected DFT engine."""
        if self.Engine == 'GPAW':
            return self._opticalcalc_gpaw()

        if self.Engine == 'QE':
            return self._opticalcalc_qe()

        raise ValueError(
            f"Unsupported optical engine: {self.Engine}"
        )

    def _opticalcalc_qe(self):
        """Run the native QE NSCF and epsilon.x optical workflow."""
        time61 = time.time()

        parprint(
            "Starting native QE RPA optical calculation..."
        )

        if self.Mode != 'PW':
            raise ValueError(
                "Quantum ESPRESSO optical calculations support "
                "PW mode only."
            )

        if self.SOC_calc:
            raise NotImplementedError(
                "Quantum ESPRESSO SOC optical calculations are "
                "not supported yet."
            )

        calculation_type = str(
            self.Opt_calc_type
        ).strip().upper()

        if calculation_type != 'RPA':
            raise NotImplementedError(
                "Native Quantum ESPRESSO optical calculations "
                "currently support Opt_calc_type = 'RPA' only; "
                "epsilon.x does not provide the BSE workflow."
            )

        self.engine.validate_qe_xc(
            self.XC_calc,
            pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
        )

        state_dir = Path(
            self.struct
            + '-GROUND-QE-Result-State'
        )

        if not self.engine.has_qe_state(
            state_dir,
            prefix='nanoworks',
        ):
            raise FileNotFoundError(
                f"{state_dir} does not contain a valid QE "
                "ground-state result. Complete the ground-state "
                "calculation before running optics."
            )

        pseudo_dir, pseudopotentials = self._qe_pseudo_configuration(
        )
        optical_bands = resolve_qe_optical_bands(
            self.bulk_configuration, pseudopotentials, pseudo_dir,
            nbands=self.Opt_num_of_bands, total_charge=self.Total_charge,
            spinpol=self.Spin_calc,
        )
        self._resolved_optical_bands = optical_bands
        occupation = resolve_optical_occupation(self)
        parprint(f'Optical bands: {optical_bands["nbands"]} '
                 f'({optical_bands["source"]}; check optical convergence)')
        parprint(f'Optical occupation: {occupation["scheme"]}, '
                 f'width={occupation["width"]} eV ({occupation["source"]})')
        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )
        (
            optical_kpoint_density,
            optical_kpoint_size,
            optical_gamma,
        ) = resolve_stage_kpoint_settings(
            stage_density=self.Opt_kpts_density,
            stage_size=(
                self.Opt_kpts_x,
                self.Opt_kpts_y,
                self.Opt_kpts_z,
            ),
            stage_gamma=self.Opt_gamma,
            ground_density=self.Ground_kpts_density,
            ground_size=(
                self.Ground_kpts_x,
                self.Ground_kpts_y,
                self.Ground_kpts_z,
            ),
            ground_gamma=ground_gamma,
            atoms=self.bulk_configuration,
        )
        magnetic_moments = None

        if self.Spin_calc:
            magnetic_moments = resolve_initial_magnetic_moments(
                atoms=self.bulk_configuration,
                magmom_per_atom=self.Magmom_per_atom,
                magmom_single_atom=self.Magmom_single_atom,
            )

        nscf_workflow = self.engine.run_nscf(
            atoms=self.bulk_configuration,
            input_file=Path(
                self.struct
                + '-OPTICAL-QE-Input-NSCF.in'
            ),
            output_file=Path(
                self.struct
                + '-OPTICAL-QE-Log-NSCF.txt'
            ),
            state_dir=state_dir,
            pseudopotentials=pseudopotentials,
            pseudo_dir=pseudo_dir,
            cutoff_ev=self.Wavefunction_cutoff,
            density_cutoff_ratio=self.Density_cutoff_ratio,
            exx_kpoint_density=self.EXX_kpoint_density,
            exx_cutoff_ev=self.EXX_cutoff,
            kpoint_density=optical_kpoint_density,
            kpoint_size=optical_kpoint_size,
            gamma=optical_gamma,
            total_charge=self.Total_charge,
            nbands=optical_bands['nbands'],
            spinpol=self.Spin_calc,
            magnetic_moments=magnetic_moments,
            hubbard_u=self.Hubbard_U,
            xc_calc=self.XC_calc,
            pseudo_xc=getattr(self, 'Pseudo_xc', 'pbe'),
            exx_fraction=self.XC_exx_fraction,
            omega=self.XC_omega,
            occupation=optical_engine_occupation(self),
            **self._qe_scf_settings(),
            **self._qe_electrostatic_settings(),
            **self._qe_dispersion_settings(),
            nosym=True,
            noinv=True,
            parallel_cores=self.parallel_cores,
            executable='pw.x',
            prefix='nanoworks',
        )

        parprint(
            "QE optical NSCF calculation finished."
        )

        epsilon_workflow = self.engine.run_epsilon(
            input_file=Path(
                self.struct
                + '-OPTICAL-QE-Input-Epsilon.in'
            ),
            output_file=Path(
                self.struct
                + '-OPTICAL-QE-Log-Epsilon.txt'
            ),
            state_dir=state_dir,
            result_dir=Path(
                self.struct
                + '-OPTICAL-QE-Result-Raw'
            ),
            calculation='eps',
            smeartype='gauss',
            intersmear=self.Opt_eta,
            intrasmear=0.0,
            wmin=self.Opt_min_en,
            wmax=self.Opt_max_en,
            nw=self.Opt_num_of_data,
            shift=self.Opt_shift_en,
            parallel_cores=self.parallel_cores,
            executable='epsilon.x',
            prefix='nanoworks',
        )

        parprint(
            "QE epsilon.x calculation finished."
        )

        optical_data = epsilon_workflow[
            'optical_data'
        ]
        table_files = self.engine.write_epsilon_optical_data(
            optical_data,
            Path(
                self.struct
                + '-OPTICAL-QE-Result-Calculation-RPA'
            ),
        )

        for direction, table_file in table_files.items():
            parprint(
                "QE optical "
                + direction
                + "-direction data saved to: "
                + str(table_file)
            )

        figure_files = {}

        if world.rank == 0:
            for direction, table_file in table_files.items():
                plot_data = np.loadtxt(
                    table_file,
                    skiprows=1,
                )
                figure_prefix = (
                    self.struct
                    + '-OPTICAL-QE-Graph-RPA-'
                    + direction
                    + 'direction'
                )
                self._generate_optical_figures(
                    plot_data,
                    figure_prefix,
                    f"QE RPA ({direction})",
                )
                figure_files[direction] = figure_prefix
                parprint(
                    "QE optical figures saved with prefix: "
                    + figure_prefix
                )

        time62 = time.time()

        with paropen(
            self.struct
            + f'-TIMINGS-{self.Engine}-Log-Timings.txt',
            'a',
        ) as fd:
            print(
                'Optical calculation: ',
                round(time62 - time61, 2),
                file=fd,
            )

        summary_file = self._write_optical_summary(table_files)
        return {
            'summary_file': summary_file,
            'nscf': nscf_workflow,
            'epsilon': epsilon_workflow,
            'table_files': table_files,
            'figure_prefixes': figure_files,
        }

    def _opticalcalc_gpaw(self):
        """Prepare GPAW wavefunctions and export RPA or BSE optical spectra."""

        # -------------------------------------------------------------
        # OPTICAL CALCULATION
        # -------------------------------------------------------------

        # Optical response calculation.
        time61 = time.time()
        
        ground_gamma = (
            self.Gamma
            if self.Ground_gamma is None
            else self.Ground_gamma
        )
        
        for name, value in validate_optical_settings(self).items():
            setattr(self, name, value)
        response_blocks = None
        if self.Opt_calc_type == 'RPA':
            response_blocks = resolve_gpaw_optical_blocks(self.Opt_nblocks, world.size)

        if self.Mode == 'PW':
            parprint("Starting optical calculation...")
            try:
                hybrid = self.engine.is_hybrid(self.XC_calc)
                
                opt_kpoint_density, opt_kpoint_size, opt_gamma = (
                    resolve_stage_kpoint_settings(
                        stage_density=self.Opt_kpts_density,
                        stage_size=(
                            self.Opt_kpts_x,
                            self.Opt_kpts_y,
                            self.Opt_kpts_z,
                        ),
                        stage_gamma=self.Opt_gamma,
                        ground_density=self.Ground_kpts_density,
                        ground_size=(
                            self.Ground_kpts_x,
                            self.Ground_kpts_y,
                            self.Ground_kpts_z,
                        ),
                        ground_gamma=ground_gamma,
                        atoms=self.bulk_configuration,
                    )
                )

                if hybrid:
                    parprint(
                        "Hybrid XC detected: reading ground state directly "
                        "for optical calculation..."
                    )

                calc = self.engine.prepare_optical_calc(
                    filename=self.struct+'-GROUND-GPAW-Result-State.gpw',
                    hybrid=hybrid,
                    txt=self.struct+'-OPTICAL-GPAW-Log-Calculation.txt',
                    nbands=self.Opt_num_of_bands,
                    smearing=self.Opt_FD_smearing,
                    occupation=optical_engine_occupation(self),
                    spinpol=self.Spin_calc,
                    kpoint_density=opt_kpoint_density,
                    kpoint_size=opt_kpoint_size,
                    gamma=opt_gamma,
                )
            except FileNotFoundError as err:
                # Report the error before exiting.
                parprint('\033[91mERROR:\033[0mThe GPAW ground-state file is missing. Run Ground_calc=True in this input or provide the saved ground state.')
                sys.exit(1)

            calc.get_potential_energy()

            self.bulk_configuration = _gpaw_saved_reference_atoms(
                calc, self.Spin_calc, self.bulk_configuration,
            )
            self.config.bulk_configuration = self.bulk_configuration
            calc.diagonalize_full_hamiltonian(nbands=self.Opt_num_of_bands)  # diagonalize Hamiltonian
            calc.write(self.struct+'-OPTICAL-GPAW-Result-State.gpw', mode= 'all')  # write wavefunctions

            if self.Opt_calc_type == 'BSE':
                from gpaw.response.bse import BSE
                
                parprint('Starting BSE calculations')
                bse = BSE(calc= self.struct+'-OPTICAL-GPAW-Result-State.gpw', ecut=self.Opt_cut_of_energy,
                             valence_bands=self.Opt_BSE_valence,
                             conduction_bands=self.Opt_BSE_conduction,
                             nbands=self.Opt_num_of_bands,
                             eshift=self.Opt_shift_en,
                             mode='BSE',
                             integrate_gamma='sphere', txt=self.struct+'-OPTICAL-GPAW-Log-Calculation-BSE.txt')

                parprint("Starting dielectric function calculation...")
                bse.get_dielectric_function(filename=self.struct+'-OPTICAL-GPAW-Result-Calculation-BSE_dielec.csv',
                                            eta=self.Opt_eta, w_w=np.linspace(self.Opt_min_en, self.Opt_max_en, self.Opt_num_of_data),
                                            write_eig=self.struct+'-OPTICAL-GPAW-Result-Calculation-BSE_eig.dat')
                table_files = self._export_gpaw_optical_tables()

            elif self.Opt_calc_type == 'RPA':
                parprint('Starting RPA calculations')
                from gpaw.response.df import DielectricFunction
                df = DielectricFunction(calc=self.struct+'-OPTICAL-GPAW-Result-State.gpw',
                                        frequencies={'type': 'nonlinear', 'domega0': self.Opt_domega0, 'omega2': self.Opt_omega2},
                                        eta=self.Opt_eta, intraband=False, hilbert=False,
                                        nblocks=response_blocks,
                                        ecut=self.Opt_cut_of_energy, txt=self.struct+'-OPTICAL-GPAW-Log-Calculation-RPA.txt')
                # Writing to files as: omega, nlfc.real, nlfc.imag, lfc.real, lfc.imag
                # Here lfc is local field correction
                parprint("Starting dielectric function calculation...")
                df.get_dielectric_function(direction='x', filename=self.struct+'-OPTICAL-GPAW-Result-Calculation-RPA_dielec_xdirection.csv')
                df.get_dielectric_function(direction='y', filename=self.struct+'-OPTICAL-GPAW-Result-Calculation-RPA_dielec_ydirection.csv')
                df.get_dielectric_function(direction='z', filename=self.struct+'-OPTICAL-GPAW-Result-Calculation-RPA_dielec_zdirection.csv')

                table_files = self._export_gpaw_optical_tables()

            else:
                parprint('\033[91mERROR:\033[0mUnknown optical calculation type.')
                sys.exit(1)

        elif self.Mode == 'LCAO':
            parprint('\033[91mERROR:\033[0mNot implemented in LCAO mode yet.')
        else:
            parprint('\033[91mERROR:\033[0mNot implemented in FD mode yet.')
        time62 = time.time()
        with paropen(self.struct+f'-TIMINGS-{self.Engine}-Log-Timings.txt', 'a') as f1:
            print('Optical calculation: ', round((time62-time61),2), end="\n", file=f1)
        
        # Plot generated optical data
        self._plot_optical_results()
        return {'table_files': table_files,
                'summary_file': self._write_optical_summary({
                    Path(filename).name: filename for filename in table_files})}

    def _write_optical_summary(self, table_files):
        """Publish a completion summary on MPI root and share errors with all ranks."""
        return run_optical_exports(lambda: write_optical_summary(
            self.struct + f'-OPTICAL-{self.Engine}-Result-Summary.json',
            self, table_files))
    
    def _export_gpaw_optical_tables(self):
        """Convert raw GPAW spectra on root using the shared optical formulas."""
        def export():
            prefix = self.struct + '-OPTICAL-GPAW-Result-Calculation'
            tables = {}
            if self.Opt_calc_type == 'BSE':
                raw = np.loadtxt(prefix + '-BSE_dielec.csv', delimiter=',')
                if raw.ndim != 2 or raw.shape[1] != 3:
                    raise ValueError('GPAW BSE dielectric spectra require energy, real and imaginary columns.')
                tables[prefix + '-BSE-AllData.dat'] = derive_optical_table(raw[:, 0], raw[:, 1], raw[:, 2])
            elif self.Opt_calc_type == 'RPA':
                grid = None
                for direction in 'xyz':
                    raw = np.loadtxt(prefix + f'-RPA_dielec_{direction}direction.csv', delimiter=',')
                    if raw.ndim != 2 or raw.shape[1] != 5:
                        raise ValueError('GPAW RPA dielectric spectra require energy and NLFC/LFC complex columns.')
                    if grid is not None and (raw[:, 0].shape != grid.shape or
                            not np.allclose(raw[:, 0], grid, rtol=0., atol=1e-9)):
                        raise ValueError('GPAW RPA directions use different photon-energy grids.')
                    grid = raw[:, 0]
                    for kind, column in (('NLFC', 1), ('LFC', 3)):
                        tables[prefix + f'-RPA-{kind}-AllData_{direction}direction.dat'] = derive_optical_table(
                            raw[:, 0], raw[:, column], raw[:, column + 1])
            else:
                raise ValueError('Unknown GPAW optical calculation type.')
            # No derived output is replaced until the full raw set is valid.
            for path, table in tables.items():
                write_optical_table(path, table)
            return list(tables)
        return run_optical_exports(export)

    def _generate_optical_figures(self, data, file_prefix, title_suffix):
        """Use the common GPAW/QE/offline plotting implementation."""
        return generate_optical_figures(data, file_prefix, title_suffix, self._t)

    def _plot_optical_results(self):
        """Plot required files for the active method; share failures across MPI."""
        def export():
            parprint('Generating optical property figures...')
            spectra = []
            if self.Opt_calc_type == 'BSE':
                spectra.append((f'{self.struct}-OPTICAL-GPAW-Result-Calculation-BSE-AllData.dat',
                    f'{self.struct}-OPTICAL-GPAW-Graph-BSE', 'BSE'))
            elif self.Opt_calc_type == 'RPA':
                for kind in ('LFC', 'NLFC'):
                    for direction in ('xdirection', 'ydirection', 'zdirection'):
                        spectra.append((
                            f'{self.struct}-OPTICAL-GPAW-Result-Calculation-RPA-{kind}-AllData_{direction}.dat',
                            f'{self.struct}-OPTICAL-GPAW-Graph-RPA-{kind}-{direction}',
                            f'RPA {kind} ({direction})'))
            else:
                raise ValueError('Unknown GPAW optical calculation type.')
            # Read and validate the entire set before updating existing figures.
            tables = [validate_optical_table(np.loadtxt(filename, skiprows=1))
                      for filename, _, _ in spectra]
            for table, (_, prefix, title) in zip(tables, spectra):
                self._generate_optical_figures(table, prefix, title)
            return [prefix for _, prefix, _ in spectra]
        return run_optical_exports(export)

    def run_gpaw(self, calc, cell):
        cell = convert_atoms_to_ase(cell)
        cell.calc = calc
        forces = cell.get_forces()
        drift_force = forces.sum(axis=0)
        with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
            print(("[Phonopy] Drift force:" + "%11.5f" * 3) % tuple(drift_force), end="\n", file=f2)
        # Simple translational invariance
        for force in forces:
            force -= drift_force / forces.shape[0]
        return forces

    def load_or_compute_force(self, path, calc, atoms, reuse_cache=True, cache_signature=None):
        if cache_signature is not None:
            # Individual provenance permits resuming before the global force
            # constants are complete. Legacy arrays alone are not sufficient.
            cached = collective_cache_call(load_verified_force, path, cache_signature, len(atoms))
        elif reuse_cache and os.path.exists(path):
            cached = collective_cache_call(np.load, path)
        else:
            cached = None
        if cached is not None:
            with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
                print('Reading {!r}'.format(path), end="\n", file=f2)
            return cached

        else:
            with paropen(self.struct+'-PHONON-GPAW-Log-Phonopy.txt', 'a') as f2:
                print('Computing {!r}'.format(path), end="\n", file=f2)
            force_set = self.run_gpaw(calc, atoms)
            if cache_signature is None:
                collective_cache_call(write_array_atomic, path, force_set)
            else:
                collective_cache_call(save_verified_force, path, force_set, cache_signature, len(atoms))
            return force_set

# Elastic related functions
import numpy as np

def reconstruct_full_tensor(independent, atoms):
    """
    Reconstruct the full 6x6 elastic tensor from the independent elastic constants
    returned by get_elastic_tensor(), based on the spacegroup determined by ASE.
    
    Parameters:
      independent : NumPy array of independent elastic constants.
      atoms       : ASE Atoms object.
      
    Returns:
      A 6x6 NumPy array representing the full elastic tensor.
      
    Implemented cases:
      - 3 independent constants: cubic, in order C11, C12, C44, 
        mapped as:
            C11  C12  C12   0    0    0
            C12  C11  C12   0    0    0
            C12  C12  C11   0    0    0
             0    0    0   C44   0    0
             0    0    0    0   C44   0
             0    0    0    0    0   C44
      - 5 independent constants: hexagonal, in Elastic order
        C11, C33, C12, C13, C44, mapped as:
            C11  C12  C13   0    0    0
            C12  C11  C13   0    0    0
            C13  C13  C33   0    0    0
             0    0    0   C44   0    0
             0    0    0    0   C44   0
             0    0    0    0    0   (C11-C12)/2
      - 21 independent constants: assumed triclinic; these are
        taken as the lower triangular elements (in order) and then mirrored.
    """
    symbol = _spacegroup_label(atoms, symprec=1e-2)
    parprint(f"[DEBUG] Reconstructing tensor from {independent.size} independent constants; spacegroup: {symbol}")
    if independent.size == 3:
        # Cubic symmetry has equal yz, xz and xy shear stiffnesses.
        C11, C12, C44 = independent
        full = np.array([
            [C11, C12, C12, 0,   0,   0],
            [C12, C11, C12, 0,   0,   0],
            [C12, C12, C11, 0,   0,   0],
            [0,   0,   0,   C44, 0,   0],
            [0,   0,   0,   0,   C44, 0],
            [0,   0,   0,   0,   0,   C44]
        ])
        return full
    elif independent.size == 5:
        # Assume hexagonal symmetry.
        C11, C33, C12, C13, C44 = independent
        C66 = (C11 - C12) / 2
        full = np.array([
            [C11, C12, C13, 0,   0,   0],
            [C12, C11, C13, 0,   0,   0],
            [C13, C13, C33, 0,   0,   0],
            [0,   0,   0,   C44, 0,   0],
            [0,   0,   0,   0,   C44, 0],
            [0,   0,   0,   0,   0,   C66]
        ])
        return full
    elif independent.size == 21:
        full = np.zeros((6,6))
        idx = 0
        for i in range(6):
            for j in range(i+1):
                full[i,j] = independent[idx]
                idx += 1
        # Mirror the lower triangle to the upper triangle.
        full = full + full.T - np.diag(np.diag(full))
        return full
    else:
        raise ValueError("Reconstruction for symmetry with {} independent constants is not implemented.".format(independent.size))


# Phonon related functions
# The remaining functions related to phonon calculations in this file are MIT-licensed by (C) 2020 Michael Lamparski

def get_band_path(atoms, path_str, npoints, path_frac=None, labels=None):
    from ase.dft.kpoints import bandpath
    from phonopy.phonon.band_structure import get_band_qpoints_and_path_connections

    atoms = convert_atoms_to_ase(atoms)
    from nanoworks.phonon_settings import resolve_phonon_path
    automatic = path_str is None
    path_str = resolve_phonon_path(atoms, path_str)
    parprint(f'Phonon path: {path_str} ({"automatic" if automatic else "explicit"})')

    # Commas are part of ase's supported syntax, but we'll take care of them
    # ourselves to make it easier to get things the way phonopy wants them
    if path_frac is None:
        path_frac = []
        for substr in path_str.split(','):
            path = bandpath(substr, atoms.get_cell()[...], npoints=1)
            path_frac.append(path.kpts)

    if labels is None:
        labels = []
        for substr in path_str.split(','):
            path = bandpath(substr, atoms.get_cell()[...], npoints=1)

            _, _, substr_labels = path.get_linear_kpoint_axis()
            labels.extend(['$\\Gamma$' if s == 'G' else s for s in substr_labels])

    qpoints, connections = get_band_qpoints_and_path_connections(path_frac, npoints=npoints)
    return qpoints, labels, connections

def convert_atoms_to_ase(atoms):
    masses = atoms.get_masses() if hasattr(atoms, 'get_masses') else atoms.masses
    moments = getattr(atoms, 'magnetic_moments', None)
    if hasattr(atoms, 'get_initial_magnetic_moments'):
        moments = atoms.get_initial_magnetic_moments()
    if hasattr(atoms, 'get_chemical_symbols'):
        return Atoms(
            symbols=atoms.get_chemical_symbols(),
            scaled_positions=atoms.get_scaled_positions(),
            cell=atoms.get_cell(),
            pbc=True,
            magmoms=moments,
            masses=masses,
        )
    else:
        return Atoms(
            symbols=atoms.symbols,
            scaled_positions=atoms.scaled_positions,
            cell=atoms.cell,
            pbc=True,
            magmoms=moments,
            masses=masses,
        )

def convert_atoms_to_phonopy(atoms):
    from phonopy.structure.atoms import PhonopyAtoms
    from nanoworks.phonon_settings import validate_atomic_masses

    return PhonopyAtoms(
        symbols=atoms.get_chemical_symbols(),
        scaled_positions=atoms.get_scaled_positions(),
        cell=atoms.get_cell(),
        masses=validate_atomic_masses(atoms.get_masses(), len(atoms)),
        magnetic_moments=(
            atoms.get_initial_magnetic_moments()
            if atoms.has('initial_magmoms') else None
        ),
    )


# End of phonon related functions------------------------------

# Projected Band Structure related functions-------------------

def projected_weights(calc):
    ns = calc.get_number_of_spins()
    atom_num = calc.atoms.get_atomic_numbers()
    atoms = calc.atoms
    
    # Defining the atoms and angular momentum to project onto.
    lan = range(58, 72)
    act = range(90, 104)
    atom_num = np.asarray(atom_num)
    ang_mom_a = {}
    atoms = Atoms(numbers=atom_num)
    magnetic_elements = {'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn',
                'Y', 'Zr', 'Nb', 'Mo', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In',
                'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl'}

    for a, (z, magn) in enumerate(zip(atom_num, magnetic_elements)):
        if z in lan or z in act:
            ang_mom_a[a] = 'spdf'
        else:
            ang_mom_a[a] = 'spd' if magn else 'sp'

    # For each unique atom
    a_x = [a for a in ang_mom_a for _ in ang_mom_a[a]]
    ang_mom_x = [ang_mom for a in ang_mom_a for ang_mom in ang_mom_a[a]]

    # Get i index for each unique symbol
    sym_ang_mom_i = []
    i_x = []
    for a, ang_mom in zip(a_x, ang_mom_x):
        symbol = atoms.symbols[a]
        sym_ang_mom = '.'.join([str(symbol), str(ang_mom)])
        if sym_ang_mom in sym_ang_mom_i:
            i = sym_ang_mom_i.index(sym_ang_mom)
        else:
            i = len(sym_ang_mom_i)
            sym_ang_mom_i.append(sym_ang_mom)
        i_x.append(i)

    nk, nb = len(calc.get_ibz_k_points()), calc.get_number_of_bands()
    projector_weight_skni = np.zeros((ns, nk, nb, len(sym_ang_mom_i)))
    ali_x = [(a, ang_mom, i) for (a, ang_mom, i) in zip(a_x, ang_mom_x, i_x)]
    
    from gpaw.utilities.dos import raw_orbital_LDOS
    
    for _, (a, ang_mom, i) in enumerate(ali_x):
        # Extract weights
        for s in range(ns):
            __, weights = raw_orbital_LDOS(calc, a, s, ang_mom)
            projector_weight_kn = weights.reshape((nk, nb))
            projector_weight_kn /= calc.wfs.kd.weight_k[:, np.newaxis]
            projector_weight_skni[s, :, :, i] += projector_weight_kn

    return projector_weight_skni, sym_ang_mom_i

# End of Projected Band Structure related functions----------------


def release_stage_resources(solver):
    """Release calculator references and synchronize calculation ranks."""
    atoms = getattr(
        solver,
        'bulk_configuration',
        None,
    )

    if atoms is not None:
        atoms.calc = None

    gc.collect()
    world.barrier()


def should_split_gpaw_optical(config):
    """Return whether a mixed GPAW workflow needs an optical process boundary."""
    if (
        config.Engine != 'GPAW'
        or not getattr(config, 'Optical_calc', False)
    ):
        return False

    return any((
        getattr(config, 'Ground_calc', False),
        getattr(config, 'Elastic_calc', False),
        getattr(config, 'DOS_calc', False),
        getattr(config, 'Band_calc', False),
        getattr(config, 'Density_calc', False),
        getattr(config, 'Phonon_calc', False),
    ))


def publish_dft_citations(directory, components, stages, engine):
    """Publish references once, without turning a citation I/O error into a DFT failure."""
    if not components:
        return
    try:
        path = append_citations(directory, f'dftsolve ({engine})', stages, components)
    except (OSError, ValueError) as exc:
        print(f'WARNING: Could not write calculation citations: {exc}', file=sys.stderr)
    else:
        print(f'Please cite the scientific components used: {path}')


def run_gpaw_stage_processes(
    parallel,
    filtered_args,
    citation_directory=None,
):
    """Run GPAW electronic and optical stages in fresh processes."""
    try:
        command = build_gpaw_process_command(
            parallel,
            filtered_args,
        )
    except RuntimeError as exc:
        parprint(
            'ERROR: ' + str(exc)
        )
        return 1

    try:
        parts_dir = TemporaryDirectory(prefix='.nanoworks-citations-', dir=citation_directory)
    except OSError as exc:
        print(f'WARNING: Could not prepare calculation citations: {exc}', file=sys.stderr)
        parts_dir = None

    try:
        for stage_group in ('electronic', 'optical'):
            child_env = os.environ.copy()
            child_env[STARTUP_BANNER_ENV] = '1'
            child_env[GPAW_STAGE_GROUP_ENV] = stage_group
            child_env[GPAW_EXPECTED_MPI_SIZE_ENV] = str(1 if parallel is None else parallel)
            child_env.pop(GPAW_CITATION_PARTS_ENV, None)
            if parts_dir is not None:
                child_env[GPAW_CITATION_PARTS_ENV] = parts_dir.name
            child_env['OMP_NUM_THREADS'] = '1'
            child_env['OPENBLAS_NUM_THREADS'] = '1'
            child_env['MKL_NUM_THREADS'] = '1'
            child_env['VECLIB_MAXIMUM_THREADS'] = '1'
            child_env['NUMEXPR_NUM_THREADS'] = '1'
            child_env['OMP_DYNAMIC'] = 'FALSE'

            parprint(
                "Starting GPAW "
                + stage_group
                + " stage process..."
            )
            completed = subprocess.run(
                command,
                env=child_env,
                check=False,
            )

            if completed.returncode != 0:
                parprint(
                    "ERROR: GPAW "
                    + stage_group
                    + " stage process failed with exit code "
                    + str(completed.returncode)
                    + "."
                )
                return completed.returncode
    finally:
        if parts_dir is not None:
            try:
                if citation_directory is not None:
                    components, stages = read_citation_parts(parts_dir.name)
                    publish_dft_citations(citation_directory, components, stages, 'GPAW')
            except OSError as exc:
                print(f'WARNING: Could not read calculation citations: {exc}', file=sys.stderr)
            finally:
                try:
                    parts_dir.cleanup()
                except OSError as exc:
                    print(f'WARNING: Could not clean up calculation citations: {exc}', file=sys.stderr)

    return 0


def run_calculation_stages(
    solver,
    config,
    stages=None,
    on_completed=None,
):
    """Run all requested DFT stages in dependency-safe order."""
    if stages is None:
        stages = resolve_calculation_stages(config)

    for stage in stages:
        if stage == 'optical':
            release_stage_resources(
                solver
            )

        getattr(
            solver,
            f'{stage}calc',
        )()

        if stage == 'optical':
            release_stage_resources(
                solver
            )
        if on_completed is not None:
            on_completed(stage)


def required_dft_executables(config):
    """Return external executables required by the selected workflow."""
    if config.Engine != 'QE':
        return ()

    executables = set()

    if config.Ground_calc:
        executables.add('pw.x')

    if config.Elastic_calc:
        executables.add('thermo_pw.x')

    if config.DOS_calc:
        executables.update({
            'pw.x',
            'dos.x',
            'projwfc.x',
        })

    if config.Band_calc:
        executables.update({
            'pw.x',
            'bands.x',
        })

        if config.Projected_band_plot:
            executables.add('projwfc.x')

    if config.Density_calc:
        executables.add('pp.x')

    if config.Phonon_calc:
        if config.Hubbard_U:
            executables.add('pw.x')
        else:
            executables.update({'ph.x', 'q2r.x', 'matdyn.x'})

    if config.Optical_calc:
        executables.update({
            'pw.x',
            'epsilon.x',
        })

    return tuple(
        sorted(executables)
    )


def check_dft_configuration(
    config,
    struct,
    parallel_cores=1,
    check_executables=True,
    check_saved_state=True,
):
    """Check workflow capabilities and runtime dependencies without running DFT."""
    checks = []

    def add(status, name, detail):
        checks.append({
            'status': status,
            'name': name,
            'detail': detail,
        })

    stages = resolve_calculation_stages(
        config
    )
    cli_overrides = getattr(config, '_cli_overrides', {})
    if cli_overrides:
        add('ok', 'cli-overrides', json.dumps(cli_overrides, sort_keys=True))
    add(
        'ok',
        'workflow',
        ' -> '.join(stages),
    )

    try:
        parallel_cores = int(
            parallel_cores
        )
    except (TypeError, ValueError):
        parallel_cores = 0

    if parallel_cores <= 0:
        add(
            'error',
            'parallel',
            'Parallel core count must be a positive integer.',
        )
    else:
        add(
            'ok',
            'parallel',
            f'{parallel_cores} process(es)',
        )

    if config.bulk_configuration is None:
        add(
            'error',
            'structure',
            'No atomic structure was supplied.',
        )
    else:
        add(
            'ok',
            'structure',
            str(
                config.bulk_configuration
                .get_global_number_of_atoms()
            )
            + ' atom(s)',
        )

    if config.Elastic_calc:
        try:
            elastic_dimensionality = normalize_elastic_dimensionality(
                config.Elastic_dimensionality
            )
            elastic_normal_axis = normalize_elastic_normal_axis(
                config.Elastic_normal_axis
            )
            dimensionality_detail = (
                f'{elastic_dimensionality}, normal axis '
                f'{elastic_normal_axis}'
            )

            if config.bulk_configuration is not None:
                dimensionality = resolve_elastic_dimensionality(
                    config.bulk_configuration,
                    dimensionality=elastic_dimensionality,
                    normal_axis=elastic_normal_axis,
                )
                dimensionality_detail += (
                    f", resolved as {dimensionality['resolved']}"
                )
        except Exception as exc:
            add(
                'error',
                'elastic-dimensionality',
                str(exc),
            )
        else:
            add(
                'ok',
                'elastic-dimensionality',
                dimensionality_detail,
            )

    if config.Wavefunction_cutoff <= 0:
        add(
            'error',
            'cutoff',
            'Wavefunction_cutoff must be positive.',
        )
    else:
        add(
            'ok',
            'cutoff',
            f'{config.Wavefunction_cutoff:g} eV',
        )

    if config.Energy_max <= config.Energy_min:
        add(
            'error',
            'energy-window',
            'Energy_max must be greater than Energy_min.',
        )

    if config.Optical_calc:
        try:
            optical_settings = validate_optical_settings(config)
            occupation = resolve_optical_occupation(config)
        except (TypeError, ValueError) as exc:
            add('error', 'optical-settings', str(exc))
        else:
            add('ok', 'optical-occupation', f'{occupation["scheme"]}, '
                f'width={occupation["width"]} eV ({occupation["source"]})')
            broadening = describe_rpa_broadening(config.Engine, optical_settings)
            if broadening is not None:
                fwhm = broadening['nominal_isolated_fwhm_ev']
                width = f'{fwhm:g} eV' if fwhm is not None else 'not representable'
                add('ok', 'optical-broadening',
                    f'{config.Engine} {broadening["native_parameter"]}='
                    f'{broadening["native_value_ev"]:g} eV; '
                    f'approximate isolated-resonance FWHM={width}')
                step = broadening['frequency_step_ev']
                detail = f'{broadening["frequency_step_kind"]}={step:g} eV'
                if fwhm == 0.:
                    add('warning', 'optical-frequency-grid',
                        detail + '; zero broadening does not define a resolved finite linewidth.')
                elif fwhm is not None and fwhm < 5. * step:
                    add('warning', 'optical-frequency-grid',
                        detail + '; fewer than five nominal intervals per isolated linewidth; '
                        'consider a finer frequency grid and test convergence.')
                else:
                    add('ok', 'optical-frequency-grid', detail)

    phonon_details = None
    if config.Phonon_calc:
        try:
            _, phonon_details = validate_phonon_settings(config)
        except (TypeError, ValueError) as exc:
            add('error', 'phonon-settings', str(exc))
        else:
            add('ok', 'phonon-method', phonon_details['method'])
            if 'path' in phonon_details:
                add('ok', 'phonon-path', f'{phonon_details["path"]} '
                    f'({phonon_details["path_source"]}; re-evaluated after relaxation)')
            add('ok', 'phonon-dos-mesh', ' x '.join(map(str, phonon_details['dos_mesh'])))
            if 'atomic_masses_amu' in phonon_details:
                masses = phonon_details['atomic_masses_amu']
                add('ok', 'phonon-masses', f"{len(masses)} atoms, {min(masses):g} to {max(masses):g} amu; "
                    + phonon_details['mass_source'])
            if 'displacement_angstrom' in phonon_details:
                add('ok', 'phonon-displacement', f"{phonon_details['displacement_angstrom']:g} Angstrom")
            if 'temperature_range_kelvin' in phonon_details:
                low, high, step = phonon_details['temperature_range_kelvin']
                add('ok', 'phonon-temperature', f'{low:g} to {high:g} K, step {step:g} K')
            if 'supercell_atoms' in phonon_details:
                add('ok', 'phonon-supercell', f"{phonon_details['supercell_atoms']} atoms, "
                    f"{phonon_details['supercell_multiplier']} unit cells")
            elif 'dfpt_qpoint_grid' in phonon_details:
                add('ok', 'phonon-dfpt-grid', ' x '.join(map(str, phonon_details['dfpt_qpoint_grid'])))

    requested_hybrid_stages = list(stages)
    if config.Geo_optim:
        requested_hybrid_stages.append(
            'cell-relaxation'
            if any(config.Relax_cell)
            else 'geometry'
        )
    unsupported_hybrid_stages = get_unsupported_hybrid_stages(
        config.XC_calc,
        config.Engine,
        requested_hybrid_stages,
    )
    hybrid_stage_labels = {
        'geometry': 'geometry optimization',
        'cell-relaxation': 'cell relaxation',
        'elastic': 'elastic calculations',
        'phonon': 'phonon calculations',
        'optical': 'optical calculations',
    }
    for stage in unsupported_hybrid_stages:
        label = hybrid_stage_labels.get(stage, f'{stage} calculations')
        verb = (
            'is'
            if stage in {'geometry', 'cell-relaxation'}
            else 'are'
        )
        add(
            'error',
            'hybrid-geometry'
            if stage in {'geometry', 'cell-relaxation'}
            else f'hybrid-{stage}',
            f'{config.Engine} hybrid {label} {verb} not supported.',
        )

    if config.Engine == 'QE':
        engine = load_engine_module('QE')
        atoms = config.bulk_configuration
        if atoms is not None:
            ground_size = (config.Ground_kpts_x, config.Ground_kpts_y,
                           config.Ground_kpts_z)
            ground_gamma = (config.Gamma if config.Ground_gamma is None
                            else config.Ground_gamma)
            sampling_stages = []
            if config.Ground_calc:
                sampling_stages.append(('ground', None))
            for enabled, label, prefix in (
                (config.Elastic_calc, 'elastic', 'Elastic'),
                (config.DOS_calc, 'dos', 'DOS'),
                (config.Optical_calc, 'optical', 'Opt'),
            ):
                if enabled:
                    sampling_stages.append((label, prefix))
            for label, prefix in sampling_stages:
                try:
                    density, size, gamma = config.Ground_kpts_density, ground_size, ground_gamma
                    if prefix is not None:
                        density, size, gamma = resolve_stage_kpoint_settings(
                            stage_density=getattr(config, prefix + '_kpts_density'),
                            stage_size=tuple(getattr(config, prefix + '_kpts_' + axis)
                                             for axis in 'xyz'),
                            stage_gamma=getattr(config, prefix + '_gamma'),
                            ground_density=density, ground_size=size,
                            ground_gamma=gamma, atoms=atoms,
                        )
                    mesh = engine.resolve_qe_kpoint_size(atoms, density=density, size=size)
                except (TypeError, ValueError, OverflowError) as exc:
                    add('error', f'kpoints:{label}', str(exc))
                else:
                    add('ok', f'kpoints:{label}', ' x '.join(map(str, mesh))
                        + (' (Gamma-centered)' if gamma else ' (automatic shifts)')
                        + '; initial structure')
        if config.Phonon_calc and config.Hubbard_U:
            if importlib.util.find_spec('phonopy') is None:
                add('error', 'python:phonopy', 'phonopy is required for QE Hubbard-U phonons.')
        if config.Mode != 'PW':
            add(
                'error',
                'mode',
                'The QE backend supports PW mode only.',
            )
        else:
            add(
                'ok',
                'mode',
                'PW',
            )

        vdw_method = str(
            config.vdW_calc
        ).strip().upper()
        if vdw_method not in {'NONE', 'D3'}:
            add(
                'error',
                'vdW',
                "QE vdW_calc must be 'None' or 'D3'.",
            )
        elif vdw_method == 'D3':
            add(
                'ok',
                'vdW',
                'Grimme-D3',
            )

        if config.SOC_calc:
            add(
                'ok',
                'soc',
                'noncollinear spin-orbit '
                'Ground/DOS/Band/projected-band workflow',
            )

        if (
            config.Optical_calc
            and str(config.Opt_calc_type).strip().upper() != 'RPA'
        ):
            add(
                'error',
                'optical-method',
                "Native QE optics requires Opt_calc_type = 'RPA'.",
            )

        if config.DOS_calc:
            try:
                resolve_dos_settings(
                    'QE',
                    config.DOS_integration,
                    config.DOS_width,
                    resolve_engine_occupation(
                        'QE',
                        scheme=config.Occupation_scheme,
                        width=config.Smearing_width,
                    ),
                )
            except Exception as exc:
                add(
                    'error',
                    'dos-occupation',
                    str(exc),
                )

        if check_executables:
            for executable in required_dft_executables(config):
                resolved = shutil.which(
                    executable
                )

                if resolved is None:
                    add(
                        'error',
                        f'executable:{executable}',
                        f'{executable} was not found in PATH.',
                    )
                else:
                    add(
                        'ok',
                        f'executable:{executable}',
                        resolved,
                    )

        if check_executables and parallel_cores > 1:
            mpi_executable = (
                shutil.which('mpiexec')
                or shutil.which('mpirun')
                or shutil.which('srun')
            )

            if mpi_executable is None:
                add(
                    'error',
                    'mpi-launcher',
                    'mpiexec, mpirun, or srun was not found.',
                )
            else:
                add(
                    'ok',
                    'mpi-launcher',
                    mpi_executable,
                )

        pseudo_required = any((
            config.Ground_calc,
            config.Elastic_calc,
            config.DOS_calc,
            config.Band_calc,
            config.Optical_calc,
            config.Phonon_calc and bool(config.Hubbard_U),
        ))

        if pseudo_required and config.bulk_configuration is not None:
            try:
                pseudo_dir, pseudopotentials = (
                    resolve_qe_pseudo_configuration(
                        config,
                        config.bulk_configuration,
                    )
                )
            except Exception as exc:
                add(
                    'error',
                    'pseudopotentials',
                    str(exc),
                )
            else:
                add(
                    'ok',
                    'pseudopotentials',
                    f'{len(pseudopotentials)} species in {pseudo_dir}',
                )
                try:
                    cutoffs = resolve_qe_cutoff_settings(
                        config.Wavefunction_cutoff,
                        {symbol: pseudopotentials[symbol] for symbol in
                         set(config.bulk_configuration.get_chemical_symbols())},
                        pseudo_dir=pseudo_dir,
                        density_cutoff_ratio=config.Density_cutoff_ratio,
                    )
                except (KeyError, TypeError, ValueError) as exc:
                    add('error', 'density-cutoff', str(exc))
                else:
                    add('ok', 'density-cutoff',
                        f'{cutoffs["density_ev"]:g} eV, ratio '
                        f'{cutoffs["density_ratio"]:g} ({cutoffs["source"]})')
                    for notice in cutoffs['notices']:
                        add('warning', 'cutoff-recommendation', notice)
                if config.Optical_calc:
                    try:
                        optical_bands = resolve_qe_optical_bands(
                            config.bulk_configuration, pseudopotentials, pseudo_dir,
                            nbands=config.Opt_num_of_bands, total_charge=config.Total_charge,
                            spinpol=config.Spin_calc,
                        )
                    except (KeyError, OSError, TypeError, ValueError) as exc:
                        add('error', 'optical-bands', str(exc))
                    else:
                        add('ok', 'optical-bands', f'{optical_bands["nbands"]} bands, '
                            f'{optical_bands["electrons"]:g} electrons '
                            f'({optical_bands["source"]}; check optical convergence)')

        if (
            check_saved_state
            and not config.Ground_calc
            and any((
                config.DOS_calc,
                config.Band_calc,
                config.Density_calc,
                config.Phonon_calc,
                config.Optical_calc,
            ))
        ):
            state_dir = Path(
                str(struct)
                + '-GROUND-QE-Result-State'
            )

            if engine.has_qe_state(
                state_dir,
                prefix='nanoworks',
            ):
                try:
                    spin_settings = (
                        engine.validate_qe_state_spin_orbit(
                            state_dir,
                            expected=config.SOC_calc,
                            prefix='nanoworks',
                        )
                    )
                except (FileNotFoundError, ValueError, RuntimeError) as exc:
                    add(
                        'error',
                        'ground-state-spin-mode',
                        str(exc),
                    )
                else:
                    add(
                        'ok',
                        'ground-state',
                        str(state_dir),
                    )
                    if spin_settings['spin_orbit'] is not None:
                        add(
                            'ok',
                            'ground-state-spin-mode',
                            (
                                'SOC'
                                if spin_settings['spin_orbit']
                                else 'non-SOC'
                            ),
                        )
            else:
                add(
                    'error',
                    'ground-state',
                    'Ground_calc is False and no valid QE state was found at '
                    + str(state_dir),
                )

    elif config.Engine == 'GPAW':
        if config.Mode not in {
            'PW',
            'LCAO',
        }:
            add(
                'error',
                'mode',
                'The GPAW backend supports PW and LCAO modes.',
            )
        else:
            add(
                'ok',
                'mode',
                config.Mode,
            )

        if (
            check_executables
            and importlib.util.find_spec('gpaw') is None
        ):
            add(
                'error',
                'python:gpaw',
                'The gpaw Python package is not installed.',
            )
        elif check_executables:
            add(
                'ok',
                'python:gpaw',
                'installed',
            )

        if (
            check_executables
            and str(config.vdW_calc).strip().upper() == 'D3'
            and (config.Ground_calc or config.Elastic_calc or config.Phonon_calc)
        ):
            executable = shutil.which('dftd3')
            add(
                'ok' if executable else 'error',
                'executable:dftd3',
                executable or 'dftd3 is required for GPAW Grimme-D3 calculations but was not found in PATH.',
            )

        for stage, module_name in (
            ('elastic', 'elastic'),
            ('phonon', 'phonopy'),
        ):
            if (
                getattr(config, f'{stage.capitalize()}_calc')
                and importlib.util.find_spec(module_name) is None
            ):
                add(
                    'error',
                    f'python:{module_name}',
                    f'{module_name} is required for the {stage} stage.',
                )

        if config.Optical_calc and config.Opt_calc_type == 'RPA':
            try:
                blocks = resolve_gpaw_optical_blocks(config.Opt_nblocks, parallel_cores)
            except ValueError as exc:
                add('error', 'optical-blocks', str(exc))
            else:
                add('ok', 'optical-blocks', f'{blocks} matrix blocks across {parallel_cores} MPI processes')

        if config.Optical_calc and config.Mode != 'PW':
            add(
                'error',
                'optical-mode',
                'GPAW optical calculations require PW mode.',
            )

        if check_executables and parallel_cores > 1:
            mpi_executable = (
                shutil.which('mpiexec')
                or shutil.which('mpirun')
                or shutil.which('srun')
            )

            if mpi_executable is None:
                add(
                    'error',
                    'mpi-launcher',
                    'mpiexec, mpirun, or srun was not found.',
                )

        if check_saved_state and not config.Ground_calc:
            state_file = Path(
                struct
                + '-GROUND-GPAW-Result-State.gpw'
            )

            if state_file.is_file():
                add(
                    'ok',
                    'ground-state',
                    str(state_file),
                )
            else:
                add(
                    'error',
                    'ground-state',
                    'Ground_calc is False and no GPAW state was found at '
                    + str(state_file),
                )

    errors = [
        check
        for check in checks
        if check['status'] == 'error'
    ]

    return {
        'ok': not errors,
        'engine': config.Engine,
        'stages': stages,
        'checks': checks,
        'errors': errors,
        **({'phonon': phonon_details} if phonon_details is not None else {}),
    }


def format_dft_preflight_report(report):
    """Format a deterministic human-readable preflight report."""
    lines = [
        'dftsolve preflight check',
        f"Engine: {report['engine']}",
        'Stages: ' + ' -> '.join(report['stages']),
        '',
    ]

    for check in report['checks']:
        label = check['status'].upper()
        lines.append(
            f"[{label}] {check['name']}: {check['detail']}"
        )

    lines.extend([
        '',
        (
            'Result: READY'
            if report['ok']
            else f"Result: BLOCKED ({len(report['errors'])} error(s))"
        ),
    ])

    return '\n'.join(lines)


def format_dft_preflight_json(report):
    """Format a versioned machine-readable preflight report."""
    payload = {
        'schema_version': 1,
        'ok': bool(report['ok']),
        'engine': report['engine'],
        'stages': list(report['stages']),
        'checks': report['checks'],
        'errors': report['errors'],
        'error_count': len(report['errors']),
    }
    override_check = next((check for check in report['checks']
                           if check['name'] == 'cli-overrides'), None)
    if override_check is not None:
        payload['overrides'] = json.loads(override_check['detail'])
    if 'phonon' in report:
        payload['phonon'] = report['phonon']

    return json.dumps(
        payload,
        indent=2,
        sort_keys=True,
    )


def prepare_qe_dry_run(
    config,
    struct,
    parallel_cores=1,
):
    """Write QE input files and a command plan without executing QE."""
    if config.Engine != 'QE':
        raise NotImplementedError(
            "dftsolve --dry-run currently supports Engine = 'QE' only."
        )

    engine = load_engine_module('QE')
    validated_xc = engine.validate_qe_xc(
        config.XC_calc,
        pseudo_xc=config.Pseudo_xc,
        allow_hybrid=True,
    )
    hybrid = str(validated_xc).strip().lower() in {
        'hse06',
        'hse03',
        'pbe0',
    }

    parallel_cores = int(parallel_cores)

    if parallel_cores <= 0:
        raise ValueError(
            "Dry-run parallel core count must be a positive integer."
        )

    struct = Path(struct).expanduser().resolve()
    struct.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    atoms = config.bulk_configuration
    jobs = []
    setup_directories = set()
    notes = []

    if config.Geo_optim and any((
        config.Elastic_calc,
        config.DOS_calc,
        config.Band_calc,
        config.Density_calc,
        config.Phonon_calc,
        config.Optical_calc,
    )):
        notes.append(
            "Downstream inputs contain the supplied geometry. Regenerate the "
            "dry-run deck after relaxation if the optimized geometry must be "
            "embedded in those inputs."
        )

    def command_for(executable, input_file, input_from_stdin=False):
        command = []

        if parallel_cores > 1:
            launcher = (
                shutil.which('mpiexec')
                or shutil.which('mpirun')
                or shutil.which('srun')
                or 'mpiexec'
            )
            flag = (
                '-n'
                if Path(launcher).name == 'srun'
                else '-np'
            )
            command.extend([
                str(launcher),
                flag,
                str(parallel_cores),
            ])

        command.append(executable)
        if not input_from_stdin:
            command.extend([
                '-i',
                str(input_file),
            ])
        return command

    def add_job(
        job_id,
        stage,
        executable,
        input_file,
        output_file,
        input_text,
        depends_on=None,
        working_directory=None,
        metadata=None,
        input_from_stdin=False,
    ):
        input_file = Path(input_file).expanduser().resolve()
        output_file = Path(output_file).expanduser().resolve()
        input_file.parent.mkdir(
            parents=True,
            exist_ok=True,
        )
        input_file.write_text(
            input_text,
            encoding='utf-8',
        )

        command = command_for(
            executable,
            input_file,
            input_from_stdin=input_from_stdin,
        )
        working_directory = (
            Path(working_directory).expanduser().resolve()
            if working_directory is not None
            else None
        )

        if working_directory is not None:
            setup_directories.add(
                str(working_directory)
            )

        setup_directories.add(
            str(output_file.parent)
        )
        jobs.append({
            'id': job_id,
            'stage': stage,
            'executable': executable,
            'input_file': str(input_file),
            'output_file': str(output_file),
            'working_directory': (
                str(working_directory)
                if working_directory is not None
                else None
            ),
            'command': command,
            'input_from_stdin': bool(input_from_stdin),
            'depends_on': list(depends_on or []),
            'metadata': dict(metadata or {}),
        })

    ground_state_dir = Path(
        str(struct) + '-GROUND-QE-Result-State'
    ).resolve()
    setup_directories.add(
        str(ground_state_dir)
    )

    pseudo_dir = None
    pseudopotentials = None
    magnetic_moments = None
    needs_pw_input = any((
        config.Ground_calc,
        config.Elastic_calc,
        config.DOS_calc,
        config.Band_calc,
        config.Optical_calc,
        config.Phonon_calc and bool(config.Hubbard_U),
    ))

    if needs_pw_input:
        pseudo_dir, pseudopotentials = resolve_qe_pseudo_configuration(
            config,
            atoms,
        )

        if config.Spin_calc:
            magnetic_moments = resolve_initial_magnetic_moments(
                atoms=atoms,
                magmom_per_atom=config.Magmom_per_atom,
                magmom_single_atom=config.Magmom_single_atom,
            )

    ground_gamma = (
        config.Gamma
        if config.Ground_gamma is None
        else config.Ground_gamma
    )
    scf_settings = resolve_qe_scf_settings(
        accuracy=config.SCF_accuracy,
        max_steps=config.SCF_max_steps,
        mixing=config.SCF_mixing,
        solver=config.Electronic_solver,
    )
    def stage_nbands(requested):
        # A newly planned Ground calculation replaces any pre-existing state.
        return engine.resolve_qe_stage_nbands(
            requested,
            state_dir=None if config.Ground_calc else ground_state_dir,
            ground_nbands=config.Ground_num_of_bands,
        )

    common_pw = {
        'atoms': atoms,
        'pseudopotentials': pseudopotentials,
        'cutoff_ev': config.Wavefunction_cutoff,
        'density_cutoff_ratio': config.Density_cutoff_ratio,
        'electrostatic_boundary': config.Electrostatic_boundary,
        'electrostatic_normal_axis': config.Electrostatic_normal_axis,
        'dipole_correction': config.Dipole_correction,
        'vdw_calc': config.vdW_calc,
        'total_charge': config.Total_charge,
        'spinpol': config.Spin_calc,
        'spin_orbit': config.SOC_calc,
        'magnetic_moments': magnetic_moments,
        'hubbard_u': config.Hubbard_U,
        'xc_calc': config.XC_calc,
        'pseudo_xc': config.Pseudo_xc,
        'exx_fraction': config.XC_exx_fraction,
        'omega': config.XC_omega,
        'exx_kpoint_density': config.EXX_kpoint_density,
        'exx_cutoff_ev': config.EXX_cutoff,
        'prefix': 'nanoworks',
        'pseudo_dir': pseudo_dir,
        'outdir': ground_state_dir,
        **scf_settings,
    }
    portable_occupation = resolve_engine_occupation(
        'QE',
        scheme=config.Occupation_scheme,
        width=config.Smearing_width,
    )

    if config.Ground_calc:
        ground_mesh = engine.resolve_qe_kpoint_size(
            atoms,
            density=config.Ground_kpts_density,
            size=(
                config.Ground_kpts_x,
                config.Ground_kpts_y,
                config.Ground_kpts_z,
            ),
        )
        ground_occupation = engine.resolve_qe_occupation(
            portable_occupation
        )
        ground_kwargs = {
            **common_pw,
            'kpoint_size': ground_mesh,
            'gamma': ground_gamma,
            'nbands': config.Ground_num_of_bands,
            'occupations': ground_occupation['occupations'],
            'smearing': ground_occupation['smearing'],
            'width_ev': ground_occupation['width_ev'],
        }

        if config.Geo_optim:
            variable_cell = True in config.Relax_cell
            label = 'VC-RELAX' if variable_cell else 'RELAX'
            input_text = engine.render_relax_input(
                optimizer=config.Geometry_optimizer,
                max_force=config.Geometry_force_tolerance,
                max_step=config.Geometry_max_step,
                max_steps=config.Geometry_max_steps,
                relax_cell=config.Relax_cell,
                hydrostatic_pressure=config.Hydrostatic_pressure,
                fix_symmetry=config.Fix_symmetry,
                **ground_kwargs,
            )
        else:
            label = 'SCF'
            input_text = engine.render_scf_input(
                **ground_kwargs
            )

        add_job(
            'ground',
            'ground',
            'pw.x',
            Path(str(struct) + f'-GROUND-QE-Input-{label}.in'),
            Path(str(struct) + f'-GROUND-QE-Log-{label}.txt'),
            input_text,
        )
    elif any((
        config.DOS_calc,
        config.Band_calc,
        config.Density_calc,
        config.Phonon_calc,
        config.Optical_calc,
    )):
        notes.append(
            "Ground_calc is False; generated post-processing commands expect "
            f"an existing QE state in {ground_state_dir}."
        )

    ground_dependency = ['ground'] if config.Ground_calc else []

    if config.Elastic_calc:
        (
            elastic_density,
            elastic_size,
            elastic_gamma,
        ) = resolve_stage_kpoint_settings(
            stage_density=config.Elastic_kpts_density,
            stage_size=(
                config.Elastic_kpts_x,
                config.Elastic_kpts_y,
                config.Elastic_kpts_z,
            ),
            stage_gamma=config.Elastic_gamma,
            ground_density=config.Ground_kpts_density,
            ground_size=(
                config.Ground_kpts_x,
                config.Ground_kpts_y,
                config.Ground_kpts_z,
            ),
            ground_gamma=ground_gamma,
            atoms=atoms,
        )
        elastic_mesh = engine.resolve_qe_kpoint_size(
            atoms,
            density=elastic_density,
            size=elastic_size,
        )
        elastic_occupation = engine.resolve_qe_occupation(
            portable_occupation
        )
        elastic_work_dir = Path(
            str(struct) + '-ELASTIC-QE-Result-thermo_pw'
        ).resolve()
        elastic_state_dir = elastic_work_dir / 'state'
        elastic_control_file = elastic_work_dir / 'thermo_control'
        elastic_work_dir.mkdir(parents=True, exist_ok=True)
        elastic_control_file.write_text(
            engine.render_thermo_control(),
            encoding='utf-8',
        )
        setup_directories.add(str(elastic_work_dir))
        setup_directories.add(str(elastic_state_dir))
        add_job(
            'elastic',
            'elastic',
            'thermo_pw.x',
            elastic_work_dir / 'elastic.in',
            Path(str(struct) + '-ELASTIC-QE-Log-thermo_pw.txt'),
            engine.render_scf_input(
                **{
                    **common_pw,
                    'outdir': elastic_state_dir,
                },
                kpoint_size=elastic_mesh,
                gamma=elastic_gamma,
                nbands=config.Ground_num_of_bands,
                occupations=elastic_occupation['occupations'],
                smearing=elastic_occupation['smearing'],
                width_ev=elastic_occupation['width_ev'],
            ),
            depends_on=ground_dependency,
            working_directory=elastic_work_dir,
            input_from_stdin=True,
            metadata={
                'driver': 'thermo_pw',
                'thermo_pw_version': None,
                'thermo_pw_reference_version': '.'.join(
                    map(str, engine.THERMO_PW_SUPPORTED_VERSION)
                ),
                'calculation': 'scf_elastic_constants',
                'dimensionality': resolve_elastic_dimensionality(
                    atoms,
                    dimensionality=config.Elastic_dimensionality,
                    normal_axis=config.Elastic_normal_axis,
                ),
            },
        )

    if config.DOS_calc:
        (
            dos_density,
            dos_size,
            dos_gamma,
        ) = resolve_stage_kpoint_settings(
            stage_density=config.DOS_kpts_density,
            stage_size=(
                config.DOS_kpts_x,
                config.DOS_kpts_y,
                config.DOS_kpts_z,
            ),
            stage_gamma=config.DOS_gamma,
            ground_density=config.Ground_kpts_density,
            ground_size=(
                config.Ground_kpts_x,
                config.Ground_kpts_y,
                config.Ground_kpts_z,
            ),
            ground_gamma=ground_gamma,
            atoms=atoms,
        )
        dos_mesh = engine.resolve_qe_kpoint_size(
            atoms,
            density=dos_density,
            size=dos_size,
        )
        dos_settings = resolve_dos_settings(
            'QE',
            config.DOS_integration,
            config.DOS_width,
            portable_occupation,
        )
        dos_occupation = dos_settings['electronic_occupation']
        qe_dos_occupation = engine.resolve_qe_occupation(
            dos_occupation
        )
        degauss = (
            engine.ev_to_rydberg(dos_settings['degauss_ev'])
            if dos_settings['degauss_ev'] is not None
            else None
        )
        delta_e = (
            float(config.Energy_max)
            - float(config.Energy_min)
        ) / (int(config.DOS_npoints) - 1)

        if hybrid:
            dos_state_dir = Path(
                str(struct) + '-DOS-QE-Result-State'
            ).resolve()
            setup_directories.add(
                str(dos_state_dir)
            )
            dos_pw = {
                **common_pw,
                'outdir': dos_state_dir,
            }
            dos_electronic_job = 'dos-hybrid-scf'
            dos_input_file = Path(
                str(struct) + '-DOS-QE-Input-Hybrid-SCF.in'
            )
            dos_output_file = Path(
                str(struct) + '-DOS-QE-Log-Hybrid-SCF.txt'
            )
            dos_input_text = engine.render_scf_input(
                **dos_pw,
                kpoint_size=dos_mesh,
                gamma=dos_gamma,
                nbands=stage_nbands(config.DOS_num_of_bands),
                occupations=qe_dos_occupation['occupations'],
                smearing=qe_dos_occupation['smearing'],
                width_ev=qe_dos_occupation['width_ev'],
            )
        else:
            dos_state_dir = ground_state_dir
            dos_electronic_job = 'dos-nscf'
            dos_input_file = Path(
                str(struct) + '-DOS-QE-Input-NSCF.in'
            )
            dos_output_file = Path(
                str(struct) + '-DOS-QE-Log-NSCF.txt'
            )
            dos_input_text = engine.render_nscf_input(
                **common_pw,
                kpoint_size=dos_mesh,
                gamma=dos_gamma,
                nbands=stage_nbands(config.DOS_num_of_bands),
                occupations=qe_dos_occupation['occupations'],
                smearing=qe_dos_occupation['smearing'],
                width_ev=qe_dos_occupation['width_ev'],
            )

        add_job(
            dos_electronic_job,
            'dos',
            'pw.x',
            dos_input_file,
            dos_output_file,
            dos_input_text,
            depends_on=ground_dependency,
            metadata={
                'calculation': (
                    'scf'
                    if hybrid
                    else 'nscf'
                ),
                'hybrid': hybrid,
                'kpoint_size': list(dos_mesh),
            },
        )
        add_job(
            'dos-total',
            'dos',
            'dos.x',
            Path(str(struct) + '-DOS-QE-Input-DOS.in'),
            Path(str(struct) + '-DOS-QE-Log-DOS.txt'),
            engine.render_dos_input(
                prefix='nanoworks',
                outdir=dos_state_dir,
                fildos=Path(str(struct) + '-DOS-QE-Result-Raw-DOS.dat'),
                bz_sum=dos_settings['bz_sum'],
                delta_e=delta_e,
                degauss=degauss,
                ngauss=dos_settings['ngauss'],
            ),
            depends_on=[dos_electronic_job],
        )
        add_job(
            'dos-projected',
            'dos',
            'projwfc.x',
            Path(str(struct) + '-DOS-QE-Input-PDOS.in'),
            Path(str(struct) + '-DOS-QE-Log-PDOS.txt'),
            engine.render_projwfc_input(
                prefix='nanoworks',
                outdir=dos_state_dir,
                filpdos=Path(str(struct) + '-DOS-QE-Result-Raw-PDOS'),
                delta_e=delta_e,
                degauss=degauss,
                ngauss=dos_settings['ngauss'],
            ),
            depends_on=[dos_electronic_job],
            metadata={
                'spin_orbit': bool(config.SOC_calc),
                'projection_basis': (
                    'total-angular-momentum'
                    if config.SOC_calc
                    else 'orbital'
                ),
            },
        )

        if config.SOC_calc:
            notes.append(
                'QE SOC PDOS uses projwfc.x total-angular-momentum '
                '(l_j) projections.'
            )

        else:
            notes.append(
                'DOS and PDOS dry-run inputs omit Emin/Emax because the '
                'absolute energy window depends on the electronic-stage '
                'Fermi energy.'
            )

    if config.Band_calc:
        band_path = engine.build_band_path(
            atoms,
            path=config.Band_path,
            npoints=config.Band_npoints,
        )
        band_occupation = engine.resolve_qe_occupation(
            portable_occupation
        )

        if hybrid:
            band_state_dir = Path(
                str(struct) + '-BAND-QE-Result-State'
            ).resolve()
            setup_directories.add(
                str(band_state_dir)
            )
            band_mesh = engine.resolve_qe_kpoint_size(
                atoms,
                density=config.Ground_kpts_density,
                size=(
                    config.Ground_kpts_x,
                    config.Ground_kpts_y,
                    config.Ground_kpts_z,
                ),
            )
            exx_qpoint_grid = band_mesh
            if config.EXX_kpoint_density is not None:
                exx_qpoint_grid = (
                    engine.resolve_qe_exx_qpoint_grid(
                        atoms,
                        config.EXX_kpoint_density,
                    )
                )
            additional_kpoints = (
                engine.build_qe_exx_additional_kpoints(
                    band_path=band_path,
                    qpoint_grid=exx_qpoint_grid,
                )
            )
            helper_indices = list(
                additional_kpoints['helper_indices']
            )
            hybrid_index_metadata = {
                'band_indices': list(
                    additional_kpoints['band_indices']
                ),
                'helper_count': len(helper_indices),
                'helper_index_range': (
                    [
                        helper_indices[0],
                        helper_indices[-1] + 1,
                    ]
                    if helper_indices
                    else []
                ),
            }
            band_pw = {
                **common_pw,
                'outdir': band_state_dir,
            }
            add_job(
                'band-hybrid-scf',
                'band',
                'pw.x',
                Path(
                    str(struct)
                    + '-BAND-QE-Input-Hybrid-SCF.in'
                ),
                Path(
                    str(struct)
                    + '-BAND-QE-Log-Hybrid-SCF.txt'
                ),
                engine.render_scf_input(
                    **band_pw,
                    kpoint_size=band_mesh,
                    gamma=ground_gamma,
                    nbands=stage_nbands(config.Band_num_of_bands),
                    occupations=band_occupation['occupations'],
                    smearing=band_occupation['smearing'],
                    width_ev=band_occupation['width_ev'],
                    exx_additional_kpoints=additional_kpoints,
                ),
                depends_on=ground_dependency,
                metadata={
                    'calculation': 'scf',
                    'hybrid': True,
                    'qpoint_grid': list(
                        additional_kpoints['qpoint_grid']
                    ),
                    **hybrid_index_metadata,
                },
            )
            add_job(
                'band-postprocess',
                'band',
                'bands.x',
                Path(
                    str(struct)
                    + '-BAND-QE-Input-Bands.x.in'
                ),
                Path(
                    str(struct)
                    + '-BAND-QE-Log-Bands.x.txt'
                ),
                engine.render_bands_postprocess_input(
                    prefix='nanoworks',
                    outdir=band_state_dir,
                    filband=Path(
                        str(struct)
                        + '-BAND-QE-Result-Bands.x.dat'
                    ),
                    lsym=False,
                ),
                depends_on=['band-hybrid-scf'],
                metadata={
                    **hybrid_index_metadata,
                },
            )
            band_projection_dependency = 'band-postprocess'
        else:
            band_state_dir = ground_state_dir
            add_job(
                'band',
                'band',
                'pw.x',
                Path(str(struct) + '-BAND-QE-Input-Bands.in'),
                Path(str(struct) + '-BAND-QE-Log-Bands.txt'),
                engine.render_bands_input(
                    **common_pw,
                    band_path=band_path,
                    nbands=stage_nbands(config.Band_num_of_bands),
                    occupations=band_occupation['occupations'],
                    smearing=band_occupation['smearing'],
                    width_ev=band_occupation['width_ev'],
                ),
                depends_on=ground_dependency,
                metadata={
                    'calculation': 'bands',
                    'hybrid': False,
                },
            )
            band_projection_dependency = 'band'

        if config.Projected_band_plot:
            add_job(
                'band-projections',
                'band',
                'projwfc.x',
                Path(str(struct) + '-BAND-QE-Input-Projections.in'),
                Path(str(struct) + '-BAND-QE-Log-Projections.txt'),
                engine.render_projwfc_input(
                    prefix='nanoworks',
                    outdir=band_state_dir,
                    filpdos=Path(
                        str(struct)
                        + '-BAND-QE-Result-Projections-pdos'
                    ),
                    filproj=Path(
                        str(struct)
                        + '-BAND-QE-Result-Projections'
                    ),
                    lsym=False,
                    diag_basis=False,
                ),
                depends_on=[band_projection_dependency],
                metadata={
                    'hybrid': hybrid,
                    'spin_orbit': bool(config.SOC_calc),
                    'projection_basis': (
                        'total-angular-momentum'
                        if config.SOC_calc
                        else 'orbital'
                    ),
                    **(
                        hybrid_index_metadata
                        if hybrid
                        else {}
                    ),
                },
            )

    if config.Density_calc:
        density_jobs = [
            ('Pseudo-Total', 0, 0 if config.Spin_calc else None),
        ]

        if config.Spin_calc:
            density_jobs.extend([
                ('Pseudo-Up', 0, 1),
                ('Pseudo-Down', 0, 2),
                ('Spin-Density', 6, None),
            ])

        for label, plot_num, spin_component in density_jobs:
            add_job(
                'density-' + label.lower(),
                'density',
                'pp.x',
                Path(str(struct) + f'-EDENSITY-QE-Input-{label}.in'),
                Path(str(struct) + f'-EDENSITY-QE-Log-{label}.txt'),
                engine.render_pp_input(
                    prefix='nanoworks',
                    outdir=ground_state_dir,
                    filplot=Path(
                        str(struct)
                        + f'-EDENSITY-QE-Result-{label}.dat'
                    ),
                    fileout=Path(
                        str(struct)
                        + f'-EDENSITY-QE-Result-{label}.cube'
                    ),
                    plot_num=plot_num,
                    spin_component=spin_component,
                ),
                depends_on=ground_dependency,
            )

    if config.Phonon_calc and config.Hubbard_U:
        from nanoworks.qe_phonon import prepare_force_plan
        force_plan = prepare_force_plan(config, atoms, struct, pseudo_dir, pseudopotentials)
        force_ids = []
        for force_job in force_plan['jobs']:
            force_ids.append(force_job['id'])
            setup_directories.add(force_job['state_dir'])
            add_job(force_job['id'], 'phonon', 'pw.x',
                    force_job['input_file'], force_job['output_file'],
                    force_job['input_text'], depends_on=ground_dependency,
                    metadata={'method': 'finite-displacement', 'natoms': force_job['natoms']})
            jobs[-1]['completion_command'] = [sys.executable, '-m', 'nanoworks.qe_phonon',
                force_plan['manifest_file'], '--record-force', force_job['id']]
            jobs[-1]['cache_check_command'] = [sys.executable, '-m', 'nanoworks.qe_phonon',
                force_plan['manifest_file'], '--check-force', force_job['id']]
            if len(force_ids) == 1:
                jobs[-1]['preparation_command'] = [sys.executable, '-m', 'nanoworks.qe_phonon',
                    force_plan['manifest_file'], '--begin']
        command = [sys.executable, '-m', 'nanoworks.qe_phonon', force_plan['manifest_file']]
        jobs.append({'id': 'phonon-postprocess', 'stage': 'phonon',
            'executable': sys.executable, 'input_file': force_plan['manifest_file'],
            'output_file': str(struct) + '-PHONON-QE-Log-Phonopy.txt',
            'working_directory': None, 'command': command, 'serial_command': command,
            'input_from_stdin': False, 'depends_on': force_ids,
            'metadata': {'method': 'finite-displacement'}})
        notes.append('QE Hubbard-U phonons use Phonopy and pw.x forces. The generated '
                     'postprocessor requires Nanoworks and Phonopy on the execution host.')

    if config.Phonon_calc and not config.Hubbard_U:
        qpoint_grid = engine.resolve_qe_phonon_qpoint_grid(
            config.Phonon_supercell
        )
        phonon_path = engine.build_band_path(
            atoms,
            path=config.Phonon_path,
            npoints=config.Phonon_npoints,
        )
        fildyn = Path(
            str(struct) + '-PHONON-QE-Result-Dynamical-Matrix'
        )
        flfrc = Path(
            str(struct) + '-PHONON-QE-Result-Force-Constants.fc'
        )
        add_job(
            'phonon-grid',
            'phonon',
            'ph.x',
            Path(str(struct) + '-PHONON-QE-Input-PH.in'),
            Path(str(struct) + '-PHONON-QE-Log-PH.txt'),
            engine.render_ph_input(
                prefix='nanoworks',
                outdir=ground_state_dir,
                fildyn=fildyn,
                qpoint_grid=qpoint_grid,
            ),
            depends_on=ground_dependency,
        )
        add_job(
            'phonon-force-constants',
            'phonon',
            'q2r.x',
            Path(str(struct) + '-PHONON-QE-Input-Q2R.in'),
            Path(str(struct) + '-PHONON-QE-Log-Q2R.txt'),
            engine.render_q2r_input(
                fildyn=fildyn,
                flfrc=flfrc,
                zasr='no',
            ),
            depends_on=['phonon-grid'],
        )
        add_job(
            'phonon-band',
            'phonon',
            'matdyn.x',
            Path(str(struct) + '-PHONON-QE-Input-Matdyn-Band.in'),
            Path(str(struct) + '-PHONON-QE-Log-Matdyn-Band.txt'),
            engine.render_matdyn_band_input(
                flfrc=flfrc,
                flfrq=Path(
                    str(struct) + '-PHONON-QE-Result-Band.freq'
                ),
                band_path=phonon_path,
                acoustic_sum_rule=config.Phonon_acoustic_sum_rule,
            ),
            depends_on=['phonon-force-constants'],
        )
        add_job(
            'phonon-dos',
            'phonon',
            'matdyn.x',
            Path(str(struct) + '-PHONON-QE-Input-Matdyn-DOS.in'),
            Path(str(struct) + '-PHONON-QE-Log-Matdyn-DOS.txt'),
            engine.render_matdyn_dos_input(
                flfrc=flfrc,
                fldos=Path(
                    str(struct) + '-PHONON-QE-Result-DOS.dat'
                ),
                qpoint_grid=(
                    config.Phonon_qpts_x,
                    config.Phonon_qpts_y,
                    config.Phonon_qpts_z,
                ),
                acoustic_sum_rule=config.Phonon_acoustic_sum_rule,
            ),
            depends_on=['phonon-force-constants'],
        )

    if config.Optical_calc:
        (
            optical_density,
            optical_size,
            optical_gamma,
        ) = resolve_stage_kpoint_settings(
            stage_density=config.Opt_kpts_density,
            stage_size=(
                config.Opt_kpts_x,
                config.Opt_kpts_y,
                config.Opt_kpts_z,
            ),
            stage_gamma=config.Opt_gamma,
            ground_density=config.Ground_kpts_density,
            ground_size=(
                config.Ground_kpts_x,
                config.Ground_kpts_y,
                config.Ground_kpts_z,
            ),
            ground_gamma=ground_gamma,
            atoms=atoms,
        )
        optical_mesh = engine.resolve_qe_kpoint_size(
            atoms,
            density=optical_density,
            size=optical_size,
        )
        optical_occupation = engine.resolve_qe_occupation(optical_engine_occupation(config))
        optical_bands = resolve_qe_optical_bands(
            atoms, pseudopotentials, pseudo_dir, nbands=config.Opt_num_of_bands,
            total_charge=config.Total_charge, spinpol=config.Spin_calc,
        )
        add_job(
            'optical-nscf',
            'optical',
            'pw.x',
            Path(str(struct) + '-OPTICAL-QE-Input-NSCF.in'),
            Path(str(struct) + '-OPTICAL-QE-Log-NSCF.txt'),
            engine.render_nscf_input(
                **common_pw,
                kpoint_size=optical_mesh,
                gamma=optical_gamma,
                nbands=optical_bands['nbands'],
                occupations=optical_occupation['occupations'],
                smearing=optical_occupation['smearing'],
                width_ev=optical_occupation['width_ev'],
                nosym=True,
                noinv=True,
            ),
            depends_on=ground_dependency,
            metadata={'bands': optical_bands, 'occupation': resolve_optical_occupation(config)},
        )
        optical_result_dir = Path(
            str(struct) + '-OPTICAL-QE-Result-Raw'
        ).resolve()
        add_job(
            'optical-epsilon',
            'optical',
            'epsilon.x',
            Path(str(struct) + '-OPTICAL-QE-Input-Epsilon.in'),
            Path(str(struct) + '-OPTICAL-QE-Log-Epsilon.txt'),
            engine.render_epsilon_input(
                prefix='nanoworks',
                outdir=ground_state_dir,
                calculation='eps',
                smeartype='gauss',
                intersmear=config.Opt_eta,
                intrasmear=0.0,
                wmin=config.Opt_min_en,
                wmax=config.Opt_max_en,
                nw=config.Opt_num_of_data,
                shift=config.Opt_shift_en,
            ),
            depends_on=['optical-nscf'],
            working_directory=optical_result_dir,
        )

    plan_file = Path(
        str(struct) + '-DRYRUN-QE-Plan.json'
    )
    script_file = Path(
        str(struct) + '-DRYRUN-QE-Run.sh'
    )
    plan = {
        'schema_version': 1,
        'engine': 'QE',
        'dry_run': True,
        'scheduler': 'local',
        'parallel_cores': parallel_cores,
        'spin_polarized': bool(config.Spin_calc),
        'spin_orbit': bool(config.SOC_calc),
        'stages': list(resolve_calculation_stages(config)),
        'jobs': jobs,
        'notes': notes,
        'setup_directories': sorted(setup_directories),
        'plan_file': str(plan_file),
        'script_file': str(script_file),
    }
    if getattr(config, '_cli_overrides', {}):
        plan['overrides'] = config._cli_overrides
    plan_file.write_text(
        json.dumps(
            plan,
            indent=2,
            sort_keys=True,
        ) + '\n',
        encoding='utf-8',
    )

    script_lines = [
        '#!/usr/bin/env bash',
        'set -euo pipefail',
        '',
        '# Generated by dftsolve --dry-run; inspect before execution.',
    ]

    for directory in sorted(setup_directories):
        script_lines.append(
            'mkdir -p ' + shlex.quote(directory)
        )

    script_lines.append('')

    for job in jobs:
        if job.get('preparation_command'):
            script_lines.append(shlex.join(job['preparation_command']))
        job_start = len(script_lines)
        command = shlex.join(job['command'])
        output_file = shlex.quote(job['output_file'])
        input_redirect = (
            ' < ' + shlex.quote(job['input_file'])
            if job.get('input_from_stdin')
            else ''
        )

        if job['working_directory'] is None:
            script_lines.append(
                f"{command}{input_redirect} > {output_file}"
            )
        else:
            script_lines.append(
                '(cd '
                + shlex.quote(job['working_directory'])
                + ' && '
                + command
                + input_redirect
                + ' > '
                + output_file
                + ')'
            )

        if job.get('completion_command'):
            script_lines.append(shlex.join(job['completion_command']))
        script_lines[job_start:] = guard_qe_force_commands(job, script_lines[job_start:])

    script_file.write_text(
        '\n'.join(script_lines) + '\n',
        encoding='utf-8',
    )
    script_file.chmod(
        script_file.stat().st_mode | 0o111
    )

    return plan


def guard_qe_force_commands(job, commands):
    """Skip matching force records and stop on errors distinct from cache misses."""
    check = job.get('cache_check_command')
    if not check:
        return commands
    return [
        'if ' + shlex.join(check) + '; then',
        '  : # Verified force already exists.',
        'else',
        '  nanoworks_force_cache_status=$?',
        '  if [ "$nanoworks_force_cache_status" -ne 3 ]; then',
        '    exit "$nanoworks_force_cache_status"',
        '  fi',
        *['  ' + command for command in commands],
        'fi',
    ]


SLURM_PROFILE_KEYS = {
    'time',
    'memory',
    'partition',
    'account',
    'qos',
    'modules',
    'job_name',
}


def resolve_slurm_profile_path(profile):
    """Resolve a Slurm profile path or a named user profile."""
    profile = str(profile).strip()

    if not profile:
        raise ValueError(
            "Slurm profile name must not be empty."
        )

    requested = Path(profile).expanduser()

    if requested.is_file():
        return requested.resolve()

    if requested.parent != Path('.'):
        raise FileNotFoundError(
            f"Slurm profile was not found: {requested}"
        )

    profile_name = requested.name

    if not profile_name.endswith('.json'):
        profile_name += '.json'

    named_profile = (
        Path.home()
        / '.config'
        / 'nanoworks'
        / 'clusters'
        / profile_name
    )

    if not named_profile.is_file():
        raise FileNotFoundError(
            "Slurm profile was not found as a file or named profile: "
            + profile
        )

    return named_profile.resolve()


def load_slurm_profile(profile):
    """Load and validate a reusable JSON Slurm profile."""
    profile_file = resolve_slurm_profile_path(
        profile
    )

    try:
        document = json.loads(
            profile_file.read_text(
                encoding='utf-8'
            )
        )
    except json.JSONDecodeError as exc:
        raise ValueError(
            f"Invalid JSON in Slurm profile '{profile_file}': {exc}"
        ) from exc

    if not isinstance(document, dict):
        raise ValueError(
            "Slurm profile must contain a JSON object."
        )

    settings = document.get(
        'slurm',
        document,
    )

    if not isinstance(settings, dict):
        raise ValueError(
            "The Slurm profile 'slurm' value must be an object."
        )

    unknown = sorted(
        set(settings) - SLURM_PROFILE_KEYS
    )

    if unknown:
        raise ValueError(
            "Unsupported Slurm profile setting(s): "
            + ', '.join(unknown)
        )

    resolved = dict(settings)
    modules = resolved.get('modules')

    if modules is not None:
        if (
            not isinstance(modules, list)
            or not all(
                isinstance(module, str)
                for module in modules
            )
        ):
            raise ValueError(
                "Slurm profile modules must be a list of strings."
            )

        resolved['modules'] = list(modules)

    for key in SLURM_PROFILE_KEYS - {'modules'}:
        value = resolved.get(key)

        if value is not None and not isinstance(value, str):
            raise ValueError(
                f"Slurm profile {key} must be a string."
            )

    resolved['profile_file'] = str(
        profile_file
    )
    return resolved


def write_qe_slurm_script(
    plan,
    wall_time='24:00:00',
    memory=None,
    partition=None,
    account=None,
    qos=None,
    modules=None,
    job_name=None,
    profile_file=None,
):
    """Write a Slurm batch script from a QE dry-run plan."""
    if plan.get('engine') != 'QE' or not plan.get('dry_run'):
        raise ValueError(
            "A native QE dry-run plan is required for Slurm generation."
        )

    jobs = list(plan.get('jobs', []))

    if not jobs:
        raise ValueError(
            "The QE dry-run plan does not contain any executable jobs."
        )

    parallel_cores = int(plan.get('parallel_cores', 0))

    if parallel_cores <= 0:
        raise ValueError(
            "The QE dry-run plan has an invalid parallel core count."
        )

    def validate_token(name, value, extra_characters=''):
        if value is None:
            return None

        value = str(value).strip()

        if not value:
            raise ValueError(
                f"Slurm {name} must not be empty."
            )

        allowed = set(
            'abcdefghijklmnopqrstuvwxyz'
            'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
            '0123456789._-'
            + extra_characters
        )

        if any(character not in allowed for character in value):
            raise ValueError(
                f"Slurm {name} contains unsupported characters."
            )

        return value

    wall_time = str(wall_time).strip()
    day_count = None
    clock = wall_time

    if '-' in wall_time:
        day_text, clock = wall_time.split('-', 1)

        if not day_text.isdigit():
            raise ValueError(
                "Slurm time must use HH:MM:SS or D-HH:MM:SS."
            )

        day_count = int(day_text)

    clock_parts = clock.split(':')

    if (
        len(clock_parts) != 3
        or not all(part.isdigit() for part in clock_parts)
    ):
        raise ValueError(
            "Slurm time must use HH:MM:SS or D-HH:MM:SS."
        )

    hours, minutes, seconds = (
        int(part)
        for part in clock_parts
    )

    if (
        minutes >= 60
        or seconds >= 60
        or (day_count is not None and hours >= 24)
        or (
            (day_count is None or day_count == 0)
            and hours == 0
            and minutes == 0
            and seconds == 0
        )
    ):
        raise ValueError(
            "Slurm time contains an invalid clock value."
        )

    memory = validate_token('memory', memory)
    partition = validate_token('partition', partition)
    account = validate_token('account', account)
    qos = validate_token('qos', qos)
    modules = [
        validate_token(
            'module name',
            module,
            extra_characters='+/@:',
        )
        for module in (modules or [])
    ]

    if job_name is None:
        plan_name = Path(
            plan['plan_file']
        ).name
        job_name = plan_name.split(
            '-DRYRUN-',
            1,
        )[0]

    raw_job_name = str(job_name).strip()
    job_name = ''.join(
        character
        if character.isalnum() or character in '-_'
        else '-'
        for character in raw_job_name
    ).strip('-_')[:64]

    if not job_name:
        job_name = 'nanoworks-qe'

    local_script = Path(
        plan['script_file']
    )
    slurm_script = local_script.with_suffix(
        '.slurm'
    )
    output_prefix = str(
        local_script.with_suffix('')
    )
    slurm_output = output_prefix + '-SLURM-%j.out'
    slurm_error = output_prefix + '-SLURM-%j.err'
    lines = [
        '#!/usr/bin/env bash',
        f'#SBATCH --job-name={job_name}',
        '#SBATCH --nodes=1',
        f'#SBATCH --ntasks={parallel_cores}',
        '#SBATCH --cpus-per-task=1',
        f'#SBATCH --time={wall_time}',
        f'#SBATCH --output={slurm_output}',
        f'#SBATCH --error={slurm_error}',
    ]

    if partition is not None:
        lines.append(
            f'#SBATCH --partition={partition}'
        )

    if account is not None:
        lines.append(
            f'#SBATCH --account={account}'
        )

    if qos is not None:
        lines.append(
            f'#SBATCH --qos={qos}'
        )

    if memory is not None:
        lines.append(
            f'#SBATCH --mem={memory}'
        )

    lines.extend([
        '',
        'set -euo pipefail',
        '',
    ])

    if modules:
        for module in modules:
            lines.append(
                'module load ' + shlex.quote(module)
            )
        lines.append('')
    else:
        lines.extend([
            '# Load the site-specific Quantum ESPRESSO module here.',
            '# Elastic jobs require a thermo_pw build matching that QE release.',
        ])

    lines.extend([
        'export OMP_NUM_THREADS=1',
        'export OPENBLAS_NUM_THREADS=1',
        'export MKL_NUM_THREADS=1',
        'export VECLIB_MAXIMUM_THREADS=1',
        'export NUMEXPR_NUM_THREADS=1',
        'export OMP_DYNAMIC=FALSE',
        '',
    ])

    for directory in plan.get('setup_directories', []):
        lines.append(
            'mkdir -p ' + shlex.quote(str(directory))
        )

    if plan.get('setup_directories'):
        lines.append('')

    for job in jobs:
        if job.get('preparation_command'):
            lines.append(shlex.join(job['preparation_command']))
        job_start = len(lines)
        command_parts = [
            'srun',
            '-n',
            str(parallel_cores),
            str(job['executable']),
        ]
        input_from_stdin = bool(
            job.get('input_from_stdin')
        )

        if not input_from_stdin:
            command_parts.extend([
                '-i',
                str(job['input_file']),
            ])

        if job.get('serial_command'):
            command_parts = job['serial_command']
        command = shlex.join(command_parts)
        input_redirect = (
            ' < ' + shlex.quote(str(job['input_file']))
            if input_from_stdin
            else ''
        )
        output_file = shlex.quote(
            str(job['output_file'])
        )
        working_directory = job.get(
            'working_directory'
        )

        if working_directory is None:
            lines.append(
                f"{command}{input_redirect} > {output_file}"
            )
        else:
            lines.append(
                '(cd '
                + shlex.quote(str(working_directory))
                + ' && '
                + command
                + input_redirect
                + ' > '
                + output_file
                + ')'
            )

        if job.get('completion_command'):
            lines.append(shlex.join(job['completion_command']))
        lines[job_start:] = guard_qe_force_commands(job, lines[job_start:])

    slurm_script.write_text(
        '\n'.join(lines) + '\n',
        encoding='utf-8',
    )
    slurm_script.chmod(
        slurm_script.stat().st_mode | 0o111
    )
    plan['scheduler'] = 'slurm'
    plan['slurm'] = {
        'script_file': str(slurm_script),
        'job_name': job_name,
        'nodes': 1,
        'ntasks': parallel_cores,
        'cpus_per_task': 1,
        'time': wall_time,
        'memory': memory,
        'partition': partition,
        'account': account,
        'qos': qos,
        'modules': modules,
        'profile_file': profile_file,
        'output': slurm_output,
        'error': slurm_error,
    }
    plan['slurm_script_file'] = str(
        slurm_script
    )
    Path(plan['plan_file']).write_text(
        json.dumps(
            plan,
            indent=2,
            sort_keys=True,
        ) + '\n',
        encoding='utf-8',
    )

    return slurm_script


def format_dft_dry_run_report(plan):
    """Format a concise summary of generated QE dry-run artifacts."""
    lines = [
        'dftsolve QE dry run',
        'Stages: ' + ' -> '.join(plan['stages']),
        f"Jobs: {len(plan['jobs'])}",
        f"Plan: {plan['plan_file']}",
        f"Script: {plan['script_file']}",
    ]

    if plan.get('slurm_script_file'):
        lines.append(
            f"Slurm: {plan['slurm_script_file']}"
        )

    if plan.get('slurm', {}).get('profile_file'):
        lines.append(
            "Slurm profile: "
            + plan['slurm']['profile_file']
        )

    lines.append(
        'Result: PREPARED (no calculations executed)'
    )
    return '\n'.join(lines)


def main():
    expected_mpi_size = os.environ.get(GPAW_EXPECTED_MPI_SIZE_ENV)
    if expected_mpi_size is not None:
        try:
            validate_gpaw_mpi_world(expected_mpi_size)
        except (ImportError, RuntimeError, ValueError) as exc:
            print(f'ERROR: {exc}', file=sys.stderr, flush=True)
            return 2

    meter = None
    parser = ArgumentParser(prog ='dftsolve.py', description=Description, formatter_class=RawFormatter)
    parser.add_argument("-i", "--input", dest = "inputfile", help="Use input file for calculation variables (also you can insert geometry)")
    parser.add_argument("-g", "--geometry",dest ="geometryfile", help="Use CIF file for geometry")
    parser.add_argument("-a", "--auto", dest="auto", action='store_true', help="Automatically generate input parameters based on geometry")
    parser.add_argument("-v", "--version", dest="version", action='store_true')
    parser.add_argument("-e", "--energy", dest="energymeas", action='store_true', help='Measure energy consumption using pyRAPL')
    parser.add_argument('-E', '--engine', help='Override the input engine (GPAW or QE)')
    parser.add_argument('-s', '--set', dest='overrides', action='append', metavar='KEYWORD=VALUE', help='Override an input keyword; repeat for multiple values')
    parser.add_argument("-p", "--parallel", dest="parallel", type=int, help="Number of cores to run in parallel")
    parser.add_argument("--check", dest="check", action='store_true', help="Validate the selected workflow without running calculations")
    parser.add_argument("--json", dest="json", action='store_true', help="Print --check results as machine-readable JSON")
    parser.add_argument("--dry-run", dest="dry_run", action='store_true', help="Write QE inputs and an execution plan without running calculations")
    parser.add_argument('--plot', metavar='RESULT', help='Regenerate figures beside an optical, DOS, PDOS or band DAT table without DFT calculations')
    parser.add_argument("--scheduler", choices=('local', 'slurm'), help="Execution script type generated by --dry-run")
    parser.add_argument("--cluster-profile", help="Slurm profile JSON file or named profile from ~/.config/nanoworks/clusters")
    parser.add_argument("--slurm-time", help="Slurm wall time (HH:MM:SS or D-HH:MM:SS)")
    parser.add_argument("--slurm-memory", help="Optional Slurm memory request, for example 32G")
    parser.add_argument("--slurm-partition", help="Optional Slurm partition name")
    parser.add_argument("--slurm-account", help="Optional Slurm account/project name")
    parser.add_argument("--slurm-qos", help="Optional Slurm quality-of-service name")
    parser.add_argument("--slurm-module", action='append', help="Module to load in the Slurm script; repeat for multiple modules")
    parser.add_argument("--slurm-job-name", help="Optional Slurm job name")

    args = None

    try:
        if world.rank == 0:
            args = parser.parse_args()
    finally:
        args = broadcast(args, root=0, comm=world)

    if args is None:
        parprint("No arguments used.")
        sys.exit(1)

    def configuration_error(message):
        if args.check and args.json:
            error = {'status': 'error', 'name': 'configuration', 'detail': message}
            parprint(format_dft_preflight_json({
                'ok': False, 'engine': None, 'stages': [],
                'checks': [error], 'errors': [error],
            }))
        else:
            parprint(f'ERROR: {message}')
        return 2

    if args.plot is not None:
        incompatible = (args.inputfile, args.geometryfile, args.auto, args.engine,
                        args.overrides, args.check, args.json, args.dry_run, args.version,
                        args.energymeas, args.parallel is not None,
                        REQUESTED_PARALLEL is not None, args.scheduler,
                        args.cluster_profile, args.slurm_time, args.slurm_memory,
                        args.slurm_partition, args.slurm_account, args.slurm_qos,
                        args.slurm_module, args.slurm_job_name)
        if any(incompatible):
            return configuration_error('--plot cannot be combined with calculation, MPI or scheduler options.')
        try:
            from nanoworks.result_plotting import plot_saved_result
            result = run_optical_exports(lambda: plot_saved_result(args.plot))
        except (OSError, ValueError, RuntimeError) as exc:
            return configuration_error(str(exc))
        count = sum(len(files) for files in result['figure_files'].values())
        parprint(f"Saved {count} figures to {result['output_directory']} (no DFT calculations).")
        return 0

    try:
        cli_overrides = parse_dft_overrides(args.overrides, args.engine)
    except ValueError as exc:
        return configuration_error(str(exc))

    if args.json and not args.check:
        parprint("ERROR: --json requires --check.")
        return 2

    if args.check and args.dry_run:
        parprint("ERROR: --check and --dry-run cannot be used together.")
        return 2

    slurm_profile = {}

    if args.cluster_profile is not None:
        try:
            slurm_profile = load_slurm_profile(
                args.cluster_profile
            )
        except (OSError, ValueError) as exc:
            parprint(
                "ERROR: Could not load Slurm profile: "
                + str(exc)
            )
            return 2

    scheduler = args.scheduler

    if scheduler is None:
        scheduler = (
            'slurm'
            if slurm_profile
            else 'local'
        )

    if slurm_profile and scheduler != 'slurm':
        parprint(
            "ERROR: --cluster-profile requires the Slurm scheduler."
        )
        return 2

    if scheduler != 'local' and not args.dry_run:
        parprint("ERROR: --scheduler requires --dry-run.")
        return 2

    energymeas = False
    inFile = None
    configpath = None


    try:
        if args.version == True:
            parprint(f"nanoworks: dftsolve: version: {nanoworks.__version__}")
            sys.exit(0)

        if args.auto:
            if args.geometryfile is None:
                return configuration_error('Auto mode (-a) requires a geometry file (-g).')
            inFile = os.path.join(os.getcwd(), args.geometryfile)
        elif args.inputfile is not None:
            configpath = os.path.join(os.getcwd(),args.inputfile)
            sys.path.append(os.getcwd())
        else:
            return configuration_error('Please use an input file with -i argument or use auto mode -a.')


        if args.geometryfile :
            inFile = os.path.join(os.getcwd(),args.geometryfile)

        if (
            args.energymeas == True
            and not args.check
            and not args.dry_run
        ):
            try:
                import pyRAPL
                energymeas = True
                # Start energy consumption calculation.
                pyRAPL.setup()
                meter = pyRAPL.Measurement('dftsolve')
                meter.begin()
            except:
                parprint("\033[91mERROR:\033[0m Unexpected error while using -e argument.")
                parprint("-e works only with Intel CPUs after Sandy Bridge generation. Do not use with AMD CPUs")
                parprint("You also need to install pymongo and pandas libraries.")
                parprint("If you got permission error, try: sudo chmod -R a+r /sys/class/powercap/intel-rapl")
                parprint("More information about the error:")
                parprint(sys.exc_info()[0])
                sys.exit(1)

    except getopt.error as err:
        parprint (str(err))

    if not args.check and not args.dry_run and os.environ.get(STARTUP_BANNER_ENV) != '1':
        parprint(nanoworks.format_startup_banner('dftsolve'), flush=True)

    time0 = time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(time.time()))

    try:
        if args.auto:
            struct, config = struct_from_auto(
                inFile,
                write_output=(
                    not args.check
                    and not args.dry_run
                ),
                report_structure=(
                    not args.check
                    and not args.dry_run
                ),
                **({'overrides': cli_overrides} if cli_overrides else {}),
            )
        else:
            struct, config = struct_from_file(
                inputfile=configpath,
                geometryfile=inFile,
                create_output=(
                    not args.check
                    and not args.dry_run
                ),
                report_structure=(
                    not args.check
                    and not args.dry_run
                ),
                **({'overrides': cli_overrides} if cli_overrides else {}),
            )

    except (OSError, SyntaxError, ImportError, ValueError, TypeError, NotImplementedError) as exc:
        return configuration_error(f'Invalid calculation configuration: {exc}')

    if REQUESTED_PARALLEL is not None:
        parallel_cores = REQUESTED_PARALLEL
    else:
        parallel_cores = world.size

    if cli_overrides and not args.check and not args.dry_run:
        parprint('Command-line overrides: ' + json.dumps(cli_overrides, sort_keys=True))
        if world.rank == 0:
            Path(struct + f'-CONFIG-{config.Engine}-Input-Overrides.json').write_text(
                json.dumps(cli_overrides, indent=2, sort_keys=True) + '\n',
                encoding='utf-8',
            )

    if args.check:
        report = check_dft_configuration(
            config,
            struct=struct,
            parallel_cores=parallel_cores,
        )
        if args.json:
            output = format_dft_preflight_json(
                report
            )
        else:
            output = format_dft_preflight_report(
                report
            )

        parprint(output)
        return 0 if report['ok'] else 2

    if args.dry_run:
        report = check_dft_configuration(
            config,
            struct=struct,
            parallel_cores=parallel_cores,
            check_executables=False,
            check_saved_state=False,
        )

        if not report['ok']:
            parprint(
                format_dft_preflight_report(
                    report
                )
            )
            return 2

        try:
            plan = prepare_qe_dry_run(
                config,
                struct=struct,
                parallel_cores=parallel_cores,
            )

            if scheduler == 'slurm':
                write_qe_slurm_script(
                    plan,
                    wall_time=(
                        args.slurm_time
                        if args.slurm_time is not None
                        else slurm_profile.get(
                            'time',
                            '24:00:00',
                        )
                    ),
                    memory=(
                        args.slurm_memory
                        if args.slurm_memory is not None
                        else slurm_profile.get('memory')
                    ),
                    partition=(
                        args.slurm_partition
                        if args.slurm_partition is not None
                        else slurm_profile.get('partition')
                    ),
                    account=(
                        args.slurm_account
                        if args.slurm_account is not None
                        else slurm_profile.get('account')
                    ),
                    qos=(
                        args.slurm_qos
                        if args.slurm_qos is not None
                        else slurm_profile.get('qos')
                    ),
                    modules=(
                        args.slurm_module
                        if args.slurm_module is not None
                        else slurm_profile.get('modules')
                    ),
                    job_name=(
                        args.slurm_job_name
                        if args.slurm_job_name is not None
                        else slurm_profile.get('job_name')
                    ),
                    profile_file=slurm_profile.get(
                        'profile_file'
                    ),
                )
        except Exception as exc:
            parprint(
                "ERROR: QE dry-run preparation failed: "
                + str(exc)
            )
            return 2

        parprint(
            format_dft_dry_run_report(
                plan
            )
        )
        return 0

    gpaw_stage_group = os.environ.get(
        GPAW_STAGE_GROUP_ENV
    )

    if gpaw_stage_group not in (None, 'electronic', 'optical'):
        parprint(
            "ERROR: Invalid internal GPAW stage group: "
            + gpaw_stage_group
        )
        return 2

    if (
        gpaw_stage_group is None
        and should_split_gpaw_optical(config)
    ):
        if world.size != 1:
            parprint(
                "ERROR: Automatic GPAW optical process separation must "
                "start from the serial dftsolve command. Use "
                "'dftsolve -p N' instead of launching dftsolve under "
                "MPI directly."
            )
            return 2

        parprint(
            "GPAW optical calculation will run in a fresh process "
            "after the electronic stages to release memory."
        )
        return run_gpaw_stage_processes(
            REQUESTED_PARALLEL,
            FILTERED_ARGS,
            citation_directory=Path(struct).parent,
        )

    # Parallel execution is backend-specific.
    #
    # GPAW requires the complete Python calculation to run under MPI.
    # QE keeps Nanoworks serial and launches pw.x with the requested
    # number of MPI processes.
    if (
        config.Engine == 'GPAW'
        and REQUESTED_PARALLEL is not None
    ):
        restart_gpaw_with_mpi(
            REQUESTED_PARALLEL,
            FILTERED_ARGS,
        )
    
    with paropen(
        struct
        + f'-TIMINGS-{config.Engine}-Log-Timings.txt',
        'a',
    ) as f1:
        print("dftsolve.py execution timings (seconds):", end="\n", file=f1)
        print("Execution started:", time0, end="\n", file=f1)

    dftsolver = dftsolve(
        struct,
        config,
        parallel_cores=parallel_cores,
    )

    if gpaw_stage_group != 'optical':
        dftsolver.structurecalc()

    # Run ground state and every requested downstream calculation.
    # Optical stays last because its response step can require much more
    # memory than the other post-processing stages.
    selected_stages = None

    if gpaw_stage_group == 'electronic':
        selected_stages = tuple(
            stage
            for stage in resolve_calculation_stages(config)
            if stage != 'optical'
        )
    elif gpaw_stage_group == 'optical':
        selected_stages = ('optical',)

    citation_components = set()
    completed_stages = []

    def record_completed_stage(stage):
        components = completed_dft_components(config, stage)
        if components:
            citation_components.update(components)
            if stage == 'ground' and config.Geo_optim:
                stage = 'ground (geometry optimization)'
            completed_stages.append(stage)

    try:
        run_calculation_stages(
            dftsolver,
            config,
            stages=selected_stages,
            on_completed=record_completed_stage,
        )
    finally:
        if world.rank == 0:
            parts = os.environ.get(GPAW_CITATION_PARTS_ENV)
            if parts and gpaw_stage_group in ('electronic', 'optical'):
                try:
                    write_citation_part(parts, gpaw_stage_group, citation_components, completed_stages)
                except (OSError, ValueError) as exc:
                    print(f'WARNING: Could not record calculation citations: {exc}', file=sys.stderr)
            elif gpaw_stage_group is None:
                publish_dft_citations(Path(struct).parent, citation_components, completed_stages, config.Engine)

    # Close the timing log.
    with paropen(
        struct
        + f'-TIMINGS-{config.Engine}-Log-Timings.txt',
        'a',
    ) as f1:
        print("---------------------------------------", end="\n", file=f1)

    if args.energymeas == True and meter is not None:
        log_energy_consumption(
            meter,
            struct,
            config.Engine,
        )

    return 0

if __name__ == "__main__":
    sys.exit(main())

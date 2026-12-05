# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

"""Command-line entry point for Nanoworks convergence workflows."""

import argparse
import importlib.util
import csv
import json
import math
import os
import runpy
import shutil
import sys
from pathlib import Path

import nanoworks
from nanoworks.convergence import (
    ConvergencePlan,
    ConvergenceRunResult,
    ConvergenceSelection,
    CutoffSweepPoint,
    CutoffSweepResult,
    KPointSweepPoint,
    KPointSweepResult,
    LatticeSelection,
    LatticeSweepPoint,
    LatticeSweepResult,
    build_convergence_plan,
    run_cutoff_sweep,
    run_kpoint_sweep,
    run_lattice_sweep,
)
from nanoworks.convergence_backends import load_convergence_backend
from nanoworks.engine import resolve_initial_magnetic_moments, validate_gpaw_mpi_world
from nanoworks.occupations import resolve_engine_occupation
from nanoworks.cutoffs import validate_cutoff_settings
from nanoworks.pseudos import (
    DEFAULT_PSEUDO_FAMILY, resolve_qe_pseudo_options, validate_qe_pseudo_workflow,
)
from nanoworks.citations import append_citations
from nanoworks.dft_citations import completed_static_components
from nanoworks.hybrids import (
    resolve_hybrid_settings,
    validate_exx_cutoff,
    validate_exx_kpoint_density,
)


GPAW_MPI_ENV = 'NANOWORKS_DFTCONVERGE_MPI'


def load_convergence_input(input_file):
    """Execute a Nanoworks-style Python input and return its variables."""
    input_file = Path(input_file)

    if not input_file.is_file():
        raise ValueError(
            'Convergence input file does not exist: ' + str(input_file)
        )

    return {
        key: value
        for key, value in runpy.run_path(str(input_file)).items()
        if not key.startswith('_')
    }


def create_parser():
    """Create the dftconverge argument parser."""
    parser = argparse.ArgumentParser(
        prog='dftconverge',
        description=(
            'Run engine-independent cutoff, k-point, and lattice '
            'convergence workflows or regenerate their plots.'
        ),
    )
    parser.add_argument(
        '-i',
        '--input',
        help='Python input containing convergence settings.',
    )
    parser.add_argument(
        '-g',
        '--geometry',
        help='Input structure readable by ASE.',
    )
    parser.add_argument(
        '-p',
        '--parallel',
        type=int,
        default=1,
        help='Number of calculation processes.',
    )
    parser.add_argument(
        '--check',
        action='store_true',
        help='Validate and print the workflow without calculations.',
    )
    parser.add_argument(
        '--plot-results',
        metavar='JSON',
        help=(
            'Regenerate PNG plots from convergence-results.json without '
            'running calculations.'
        ),
    )
    parser.add_argument(
        '-v',
        '--version',
        action='version',
        version='%(prog)s ' + nanoworks.__version__,
    )
    return parser


def build_gpaw_mpi_command(parallel_cores, args):
    """Build the GPAW MPI restart command for dftconverge."""
    if parallel_cores > 1 and os.environ.get('GPAW_MPI_BACKEND') == 'serial':
        raise RuntimeError(
            'GPAW_MPI_BACKEND=serial cannot be used with multiple MPI processes. '
            'Unset it or choose cgpaw or mpi4py.'
        )

    mpi_executable = (
        shutil.which('mpiexec')
        or shutil.which('mpirun')
        or shutil.which('srun')
    )
    if mpi_executable is None:
        raise RuntimeError(
            'mpiexec, mpirun, or srun was not found for parallel GPAW.'
        )

    if importlib.util.find_spec('gpaw') is None:
        raise RuntimeError(
            'GPAW is not installed in the current Python environment: '
            f'{sys.executable}'
        )

    process_flag = (
        '-n'
        if 'srun' in Path(mpi_executable).name
        else '-np'
    )
    return [
        mpi_executable,
        process_flag,
        str(parallel_cores),
        sys.executable,
        '-m',
        'gpaw',
        'python',
        '--',
        str(Path(__file__).resolve()),
        '-p',
        str(parallel_cores),
        '-i',
        str(args.input),
        '-g',
        str(args.geometry),
    ]


def restart_gpaw_with_mpi(parallel_cores, args):
    """Replace the serial command with a GPAW MPI process."""
    command = build_gpaw_mpi_command(parallel_cores, args)
    child_environment = os.environ.copy()
    child_environment[GPAW_MPI_ENV] = '1'

    for variable in (
        'OMP_NUM_THREADS',
        'OPENBLAS_NUM_THREADS',
        'MKL_NUM_THREADS',
        'VECLIB_MAXIMUM_THREADS',
        'NUMEXPR_NUM_THREADS',
    ):
        child_environment[variable] = '1'

    print(
        'Restarting GPAW convergence with '
        + str(parallel_cores)
        + ' processes: '
        + ' '.join(command)
    )
    sys.stdout.flush()
    os.execvpe(command[0], command, child_environment)


def _parallel_rank():
    """Return the ASE/GPAW rank while remaining serial for QE."""
    try:
        from ase.parallel import world
    except ImportError:
        return 0

    return world.rank


def format_plan(plan):
    """Render a concise human-readable convergence plan."""
    lines = [
        'Nanoworks dftconverge plan',
        'Engine: ' + plan.engine,
        'Input: ' + str(plan.input_file),
        'Geometry: ' + str(plan.geometry_file),
        'Parallel processes: ' + str(plan.parallel_cores),
        'Tasks:',
    ]

    lines.extend(
        '  ' + str(index) + '. ' + task
        for index, task in enumerate(plan.tasks, start=1)
    )
    lines.append('Result: VALID (no calculations executed)')
    return '\n'.join(lines)


def _positive_float_values(config, key, minimum_count):
    """Validate an increasing positive numeric convergence sequence."""
    values = config.get(key)
    if values is None:
        raise ValueError(key + ' is required for the selected tasks.')
    if isinstance(values, (str, bytes)):
        raise TypeError(key + ' must be a numeric sequence.')

    try:
        values = tuple(float(value) for value in values)
    except (TypeError, ValueError) as exc:
        raise TypeError(key + ' must be a numeric sequence.') from exc

    if len(values) < minimum_count:
        raise ValueError(
            key + ' must contain at least ' + str(minimum_count) + ' values.'
        )
    if any(
        not math.isfinite(value) or value <= 0.0
        for value in values
    ):
        raise ValueError(key + ' values must be finite and positive.')
    if any(
        current <= previous
        for previous, current in zip(values, values[1:])
    ):
        raise ValueError(key + ' values must be strictly increasing.')
    return values


def _validate_kpoint_values(config, minimum_count):
    """Validate density or explicit-mesh k-point candidates."""
    values = config.get('Convergence_kpoints')
    if values is None:
        raise ValueError(
            'Convergence_kpoints is required for the selected tasks.'
        )
    if isinstance(values, (str, bytes)):
        raise TypeError(
            'Convergence_kpoints must be a sequence.'
        )

    try:
        values = tuple(values)
    except TypeError as exc:
        raise TypeError(
            'Convergence_kpoints must be a sequence.'
        ) from exc

    if len(values) < minimum_count:
        raise ValueError(
            'Convergence_kpoints must contain at least '
            + str(minimum_count)
            + ' values.'
        )

    modes = []
    metrics = []
    for value in values:
        if isinstance(value, (bool, str, bytes)):
            raise TypeError(
                'K-point candidates must be densities or '
                'three-value meshes.'
            )
        try:
            density = float(value)
        except (TypeError, ValueError):
            density = None

        if density is not None:
            if not math.isfinite(density) or density <= 0.0:
                raise ValueError(
                    'K-point densities must be finite and positive.'
                )
            modes.append('density')
            metrics.append(density)
            continue

        try:
            mesh = tuple(value)
        except TypeError as exc:
            raise TypeError(
                'K-point candidates must be densities or '
                'three-value meshes.'
            ) from exc
        if len(mesh) != 3:
            raise ValueError(
                'Each explicit k-point mesh must contain three values.'
            )

        normalized = []
        for component in mesh:
            if isinstance(component, bool):
                raise TypeError(
                    'K-point mesh components must be positive integers.'
                )
            try:
                integer = int(component)
            except (TypeError, ValueError) as exc:
                raise TypeError(
                    'K-point mesh components must be positive integers.'
                ) from exc
            if integer != component or integer <= 0:
                raise ValueError(
                    'K-point mesh components must be positive integers.'
                )
            normalized.append(integer)

        modes.append('mesh')
        metrics.append(math.prod(normalized))

    if len(set(modes)) != 1:
        raise ValueError(
            'Convergence_kpoints cannot mix densities and meshes.'
        )
    if any(
        current <= previous
        for previous, current in zip(metrics, metrics[1:])
    ):
        raise ValueError(
            'Convergence_kpoints values must be strictly increasing.'
        )


def _validate_ground_kpoint_settings(config):
    """Validate the fixed k-point mode used outside a k-point sweep."""
    density = config.get('Ground_kpts_density')
    mesh_keys = (
        'Ground_kpts_x',
        'Ground_kpts_y',
        'Ground_kpts_z',
    )

    if density is not None and any(key in config for key in mesh_keys):
        raise ValueError(
            'Ground_kpts_density and Ground_kpts_x/y/z are mutually '
            'exclusive; choose a density or an explicit mesh.'
        )

    if density is not None:
        if isinstance(density, bool):
            raise TypeError(
                'Ground_kpts_density must be a finite positive number.'
            )
        try:
            density = float(density)
        except (TypeError, ValueError) as exc:
            raise TypeError(
                'Ground_kpts_density must be a finite positive number.'
            ) from exc
        if not math.isfinite(density) or density <= 0.0:
            raise ValueError(
                'Ground_kpts_density must be a finite positive number.'
            )
        return

    for key in mesh_keys:
        value = config.get(key, 5)
        if isinstance(value, bool):
            raise TypeError(key + ' must be a positive integer.')
        try:
            integer = int(value)
        except (TypeError, ValueError) as exc:
            raise TypeError(key + ' must be a positive integer.') from exc
        if integer != value or integer <= 0:
            raise ValueError(key + ' must be a positive integer.')


def validate_convergence_config(config, plan):
    """Validate execution settings without reading atoms or DFT engines."""
    if 'Occupation' in config:
        raise ValueError(
            'Occupation is no longer supported; use Occupation_scheme '
            'and Smearing_width.'
        )

    legacy_pseudo_keys = sorted(
        key for key in config
        if key.startswith('QE_pseudo_') or key == 'QE_pseudopotentials'
    )
    if legacy_pseudo_keys:
        raise ValueError(
            'Engine-prefixed pseudopotential keywords are no longer '
            'supported. Use Pseudo_family, Pseudo_xc, '
            'Pseudo_relativistic, Pseudo_accuracy, Pseudo_dir, and '
            'Pseudopotentials. Found: '
            + ', '.join(legacy_pseudo_keys)
        )

    if 'QE_executable' in config:
        raise ValueError(
            'QE_executable is no longer supported; use '
            'Engine_executable.'
        )

    consecutive = config.get('Convergence_consecutive_points', 2)
    if isinstance(consecutive, bool):
        raise TypeError(
            'Convergence_consecutive_points must be a positive integer.'
        )
    try:
        normalized_consecutive = int(consecutive)
    except (TypeError, ValueError) as exc:
        raise TypeError(
            'Convergence_consecutive_points must be a positive integer.'
        ) from exc
    if normalized_consecutive != consecutive or normalized_consecutive <= 0:
        raise ValueError(
            'Convergence_consecutive_points must be a positive integer.'
        )

    tolerance = float(
        config.get('Convergence_energy_tolerance', 0.001)
    )
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError(
            'Convergence_energy_tolerance must be finite and positive.'
        )

    default_xc = 'PBE' if plan.engine == 'QE' else 'LDA'
    hybrid_settings = resolve_hybrid_settings(
        config.get('XC_calc', default_xc),
        exx_fraction=config.get('XC_exx_fraction'),
        omega=config.get('XC_omega'),
        engine=plan.engine,
    )

    explicit_exx_controls = (
        (
            'EXX_kpoint_density',
            validate_exx_kpoint_density(
                config.get('EXX_kpoint_density')
            ),
        ),
        ('EXX_cutoff', config.get('EXX_cutoff')),
    )
    for control_name, control_value in explicit_exx_controls:
        if control_value is None:
            continue
        if plan.engine != 'QE':
            raise NotImplementedError(
                f'{control_name} is currently supported by the '
                'QE backend only.'
            )
        if hybrid_settings is None:
            raise ValueError(
                f'{control_name} requires XC_calc to be '
                'HSE06, HSE03, or PBE0 for QE.'
            )

    minimum_count = normalized_consecutive + 1
    cutoff_values = None
    if 'cutoff' in plan.tasks:
        cutoff_values = _positive_float_values(
            config,
            'Convergence_cutoffs',
            minimum_count,
        )
        validate_cutoff_settings(
            wavefunction_cutoff=cutoff_values[0],
            density_cutoff_ratio=config.get(
                'Density_cutoff_ratio',
                None,
            ),
        )
    if 'kpoints' in plan.tasks:
        _validate_kpoint_values(config, minimum_count)
    if 'lattice' in plan.tasks:
        _positive_float_values(
            config,
            'Convergence_lattice_scales',
            3,
        )

        axes = config.get('Convergence_lattice_axes')
        if axes is not None:
            try:
                axes = tuple(axes)
            except TypeError as exc:
                raise TypeError(
                    'Convergence_lattice_axes must contain three booleans.'
                ) from exc
            if (
                len(axes) != 3
                or any(not isinstance(value, bool) for value in axes)
                or not any(axes)
            ):
                raise ValueError(
                    'Convergence_lattice_axes must select at least one '
                    'of three boolean axes.'
                )

    if 'cutoff' not in plan.tasks and any(
        task in plan.tasks for task in ('kpoints', 'lattice')
    ):
        cutoff = config.get('Wavefunction_cutoff')
        if cutoff is None:
            raise ValueError(
                'K-point or lattice execution without a cutoff sweep '
                'requires Wavefunction_cutoff.'
            )
        validate_cutoff_settings(
            wavefunction_cutoff=cutoff,
            density_cutoff_ratio=config.get(
                'Density_cutoff_ratio',
                None,
            ),
        )

    if config.get('EXX_cutoff') is not None:
        if cutoff_values is not None:
            largest_wavefunction_cutoff = cutoff_values[-1]
        else:
            largest_wavefunction_cutoff = config.get(
                'Wavefunction_cutoff'
            )
        validate_exx_cutoff(
            config.get('EXX_cutoff'),
            largest_wavefunction_cutoff,
        )

    uses_ground_kpoints = (
        'cutoff' in plan.tasks
        or (
            'lattice' in plan.tasks
            and 'kpoints' not in plan.tasks
        )
    )
    if uses_ground_kpoints:
        _validate_ground_kpoint_settings(config)

    if bool(config.get('SOC_calc', False)):
        raise ValueError(
            'SOC_calc is not supported by dftconverge yet. Selecting '
            'fully relativistic pseudopotentials does not enable SOC.'
        )

    if plan.engine == 'QE':
        validate_qe_pseudo_workflow(config)
        resolve_qe_pseudo_options(
            xc_calc=config.get('XC_calc', 'PBE'),
            family=config.get('Pseudo_family'),
            xc=config.get('Pseudo_xc'),
            relativistic=config.get('Pseudo_relativistic'),
            accuracy=config.get('Pseudo_accuracy'),
        )

    if not isinstance(config.get('Convergence_plot', True), bool):
        raise TypeError('Convergence_plot must be a boolean.')

    return config


def _build_kpoint_settings(config):
    """Translate Nanoworks ground-state k-points for a cutoff sweep."""
    gamma = config.get('Ground_gamma')
    if gamma is None:
        gamma = config.get('Gamma', True)

    density = config.get('Ground_kpts_density')
    if density is not None:
        return {
            'density': float(density),
            'gamma': bool(gamma),
        }

    return {
        'size': (
            int(config.get('Ground_kpts_x', 5)),
            int(config.get('Ground_kpts_y', 5)),
            int(config.get('Ground_kpts_z', 5)),
        ),
        'gamma': bool(gamma),
    }


def _build_static_energy_settings(config, atoms, engine):
    """Translate shared dftsolve-style settings for convergence runs."""
    spinpol = bool(config.get('Spin_calc', False))
    magnetic_moments = None

    if spinpol:
        magnetic_moments = resolve_initial_magnetic_moments(
            atoms,
            magmom_per_atom=config.get('Magmom_per_atom', 1.0),
            magmom_single_atom=config.get('Magmom_single_atom'),
        )

    default_xc = 'PBE' if engine == 'QE' else 'LDA'
    xc_calc = config.get('XC_calc', default_xc)
    hybrid_settings = resolve_hybrid_settings(
        xc_calc,
        exx_fraction=config.get('XC_exx_fraction'),
        omega=config.get('XC_omega'),
        engine=engine,
    )
    if hybrid_settings is not None:
        if isinstance(xc_calc, dict):
            xc_calc = dict(xc_calc)
            xc_calc['name'] = hybrid_settings['name']
        else:
            xc_calc = hybrid_settings['name']

    return {
        'total_charge': config.get('Total_charge', 0.0),
        'nbands': config.get('Ground_num_of_bands'),
        'spinpol': spinpol,
        'magnetic_moments': magnetic_moments,
        'hubbard_u': config.get('Hubbard_U', {}),
        'density_cutoff_ratio': config.get(
            'Density_cutoff_ratio',
            None,
        ),
        'xc_calc': xc_calc,
        'pseudo_xc': (
            resolve_qe_pseudo_options(
                xc_calc=xc_calc,
                family=config.get('Pseudo_family'),
                xc=config.get('Pseudo_xc'),
            )['xc'] if engine == 'QE'
            else config.get('Pseudo_xc', 'pbe')
        ),
        'exx_fraction': (
            None if hybrid_settings is None
            else hybrid_settings['exx_fraction']
        ),
        'omega': (
            None if hybrid_settings is None
            else hybrid_settings['omega']
        ),
        'exx_kpoint_density': validate_exx_kpoint_density(
            config.get('EXX_kpoint_density')
        ),
        'exx_cutoff_ev': config.get('EXX_cutoff'),
        'xc_backend': config.get('XC_backend', 'pw'),
        'occupation': resolve_engine_occupation(
            engine,
            scheme=config.get('Occupation_scheme', 'fermi-dirac'),
            width=config.get('Smearing_width', 0.05),
        ),
        'scf_accuracy': config.get('SCF_accuracy', 'normal'),
        'scf_max_steps': config.get('SCF_max_steps'),
        'scf_mixing': config.get('SCF_mixing'),
        'electronic_solver': config.get(
            'Electronic_solver',
            'default',
        ),
    }


def _build_backend(
    config,
    plan,
    atoms,
    *,
    backend_loader=load_convergence_backend,
    pseudo_dir_getter=None,
    pseudo_resolver=None,
):
    """Construct the selected backend without importing unused engines."""
    if plan.engine == 'GPAW':
        return backend_loader('GPAW')

    validate_qe_pseudo_workflow(config)
    if pseudo_dir_getter is None or pseudo_resolver is None:
        from nanoworks.pseudos import (
            get_qe_pseudo_dir,
            resolve_qe_pseudopotentials,
        )

        pseudo_dir_getter = get_qe_pseudo_dir
        pseudo_resolver = resolve_qe_pseudopotentials

    pseudo_options = resolve_qe_pseudo_options(
        xc_calc=config.get('XC_calc', 'PBE'),
        family=config.get('Pseudo_family'),
        xc=config.get('Pseudo_xc'),
        relativistic=config.get('Pseudo_relativistic'),
        accuracy=config.get('Pseudo_accuracy'),
    )
    pseudo_dir = config.get('Pseudo_dir')
    if pseudo_dir is None:
        pseudo_dir = pseudo_dir_getter(**pseudo_options)

    pseudopotentials = config.get('Pseudopotentials')
    if pseudopotentials is None:
        pseudopotentials = pseudo_resolver(atoms, **pseudo_options)

    return backend_loader(
        'QE',
        pseudopotentials=pseudopotentials,
        pseudo_dir=pseudo_dir,
        executable=config.get('Engine_executable', 'pw.x'),
    )


def _resolve_workdir(config, plan):
    """Resolve convergence output paths relative to the input file."""
    workdir = Path(
        config.get(
            'Convergence_workdir',
            plan.geometry_file.stem + '-convergence',
        )
    )
    if not workdir.is_absolute():
        workdir = plan.input_file.parent / workdir

    return workdir


def _emit_progress(progress_callback, event, task, **values):
    """Send a structured progress event when reporting is enabled."""
    if progress_callback is None:
        return

    progress_callback({
        'event': event,
        'task': task,
        **values,
    })


def _format_progress_value(task, value):
    """Format one convergence parameter for terminal progress."""
    if task == 'cutoff':
        return '{:g} eV'.format(value)
    if task == 'kpoints':
        if isinstance(value, tuple):
            return 'x'.join(str(component) for component in value)
        return '{:g} density'.format(value)
    return 'scale {:g}'.format(value)


def print_convergence_progress(event):
    """Print one immediately flushed convergence progress event."""
    task = event['task']
    label = {
        'cutoff': 'Cutoff',
        'kpoints': 'K-point',
        'lattice': 'Lattice',
    }[task]

    if event['event'] == 'start':
        print(
            '{} sweep started ({} points).'.format(
                label,
                event['total'],
            ),
            flush=True,
        )
        return

    if event['event'] == 'point':
        print(
            '[{} {}/{}] {} | E = {:.12g} eV | '
            'E/atom = {:.12g} eV'.format(
                task,
                event['index'],
                event['total'],
                _format_progress_value(task, event['value']),
                event['total_energy_ev'],
                event['energy_ev_per_atom'],
            ),
            flush=True,
        )
        return

    selected = event.get('selected')
    if selected is None:
        detail = (
            'minimum not bracketed'
            if task == 'lattice'
            else 'convergence not reached'
        )
        print(
            '{} sweep complete: {}.'.format(label, detail),
            flush=True,
        )
        return

    print(
        '{} sweep complete: selected {}.'.format(
            label,
            _format_progress_value(task, selected),
        ),
        flush=True,
    )


def convergence_citation_components(config, engine):
    """Select references for completed convergence SCFs."""
    xc = config.get('XC_calc', 'PBE' if engine == 'QE' else 'LDA')
    family = None
    if (engine == 'QE' and config.get('Pseudo_dir') is None
            and config.get('Pseudopotentials') is None):
        family = config.get('Pseudo_family')
        family = DEFAULT_PSEUDO_FAMILY if family is None else str(family).strip().lower()
    return completed_static_components(
        engine, xc, family, hubbard=bool(config.get('Hubbard_U')),
    )


def execute_with_citations(config, plan, rank):
    """Append one citation record for completed convergence points."""
    completed = {}

    def report(event):
        if event['event'] == 'point':
            task = event['task']
            completed[task] = completed.get(task, 0) + 1
        print_convergence_progress(event)

    try:
        return execute_convergence_plan(
            config, plan, progress_callback=report if rank == 0 else None,
        )
    finally:
        if rank == 0 and completed:
            try:
                path = append_citations(
                    _resolve_workdir(config, plan),
                    f'dftconverge ({plan.engine})',
                    [f'{task} ({count} points)' for task, count in completed.items()],
                    convergence_citation_components(config, plan.engine),
                )
            except (OSError, ValueError) as exc:
                print(f'WARNING: Could not write calculation citations: {exc}', file=sys.stderr)
            else:
                print(f'Please cite the scientific components used: {path}')



def execute_convergence_plan(
    config,
    plan,
    *,
    structure_reader=None,
    backend_loader=load_convergence_backend,
    pseudo_dir_getter=None,
    pseudo_resolver=None,
    progress_callback=None,
):
    """Execute the implemented portion of a validated workflow plan."""
    validate_convergence_config(config, plan)

    if structure_reader is None:
        from ase.io import read

        structure_reader = read

    atoms = structure_reader(str(plan.geometry_file))
    backend = _build_backend(
        config,
        plan,
        atoms,
        backend_loader=backend_loader,
        pseudo_dir_getter=pseudo_dir_getter,
        pseudo_resolver=pseudo_resolver,
    )

    workdir = _resolve_workdir(config, plan)

    tolerance = config.get('Convergence_energy_tolerance', 0.001)
    consecutive_points = config.get(
        'Convergence_consecutive_points',
        2,
    )
    settings = _build_static_energy_settings(
        config,
        atoms,
        plan.engine,
    )
    cutoff_result = None
    kpoint_result = None
    lattice_result = None

    if 'cutoff' in plan.tasks:
        cutoff_values = config.get('Convergence_cutoffs')
        if cutoff_values is None:
            raise ValueError(
                'Cutoff execution requires Convergence_cutoffs.'
            )

        _emit_progress(
            progress_callback,
            'start',
            'cutoff',
            total=len(cutoff_values),
        )
        cutoff_result = run_cutoff_sweep(
            backend=backend,
            atoms=atoms,
            cutoff_values=cutoff_values,
            kpoint_settings=_build_kpoint_settings(config),
            workdir=workdir / 'cutoff',
            settings=settings,
            parallel_cores=plan.parallel_cores,
            tolerance_ev_per_atom=tolerance,
            consecutive_points=consecutive_points,
            progress_callback=progress_callback,
        )
        _emit_progress(
            progress_callback,
            'complete',
            'cutoff',
            selected=(
                None
                if cutoff_result.selection is None
                else cutoff_result.selection.value
            ),
        )

    has_downstream_task = any(
        task in plan.tasks
        for task in ('kpoints', 'lattice')
    )
    if cutoff_result is not None:
        if cutoff_result.selection is None:
            if has_downstream_task:
                raise RuntimeError(
                    'Cutoff convergence was not reached; remaining '
                    'tasks were not started.'
                )
            selected_cutoff_ev = None
        else:
            selected_cutoff_ev = cutoff_result.selection.value
    elif has_downstream_task:
        selected_cutoff_ev = config.get('Wavefunction_cutoff')
        if selected_cutoff_ev is None:
            raise ValueError(
                'K-point or lattice execution without a cutoff sweep '
                'requires Wavefunction_cutoff.'
            )
    else:
        selected_cutoff_ev = None

    if 'kpoints' in plan.tasks:
        kpoint_values = config.get('Convergence_kpoints')
        if kpoint_values is None:
            raise ValueError(
                'K-point execution requires Convergence_kpoints.'
            )

        _emit_progress(
            progress_callback,
            'start',
            'kpoints',
            total=len(kpoint_values),
        )
        kpoint_result = run_kpoint_sweep(
            backend=backend,
            atoms=atoms,
            kpoint_values=kpoint_values,
            cutoff_ev=selected_cutoff_ev,
            workdir=workdir / 'kpoints',
            settings=settings,
            parallel_cores=plan.parallel_cores,
            gamma=_build_kpoint_settings(config)['gamma'],
            tolerance_ev_per_atom=tolerance,
            consecutive_points=consecutive_points,
            progress_callback=progress_callback,
        )
        _emit_progress(
            progress_callback,
            'complete',
            'kpoints',
            selected=(
                None
                if kpoint_result.selection is None
                else kpoint_result.selection.value
            ),
        )

    if 'lattice' in plan.tasks:
        lattice_scales = config.get('Convergence_lattice_scales')
        if lattice_scales is None:
            raise ValueError(
                'Lattice execution requires Convergence_lattice_scales.'
            )

        if kpoint_result is not None:
            if kpoint_result.selection is None:
                raise RuntimeError(
                    'K-point convergence was not reached; lattice '
                    'execution was not started.'
                )

            selected_kpoint = kpoint_result.selection.value
            if isinstance(selected_kpoint, tuple):
                lattice_kpoints = {
                    'density': None,
                    'size': selected_kpoint,
                    'gamma': _build_kpoint_settings(config)['gamma'],
                }
            else:
                lattice_kpoints = {
                    'density': selected_kpoint,
                    'gamma': _build_kpoint_settings(config)['gamma'],
                }
        else:
            lattice_kpoints = _build_kpoint_settings(config)

        _emit_progress(
            progress_callback,
            'start',
            'lattice',
            total=len(lattice_scales),
        )
        lattice_result = run_lattice_sweep(
            backend=backend,
            atoms=atoms,
            lattice_scales=lattice_scales,
            cutoff_ev=selected_cutoff_ev,
            kpoint_settings=lattice_kpoints,
            workdir=workdir / 'lattice',
            settings=settings,
            parallel_cores=plan.parallel_cores,
            axes=config.get('Convergence_lattice_axes'),
            progress_callback=progress_callback,
        )
        _emit_progress(
            progress_callback,
            'complete',
            'lattice',
            selected=(
                None
                if lattice_result.selection is None
                else lattice_result.selection.scale
            ),
        )

    return ConvergenceRunResult(
        cutoff=cutoff_result,
        kpoints=kpoint_result,
        lattice=lattice_result,
    )


def _selected_kpoint_json(selection):
    """Return a JSON-safe selected k-point description."""
    if selection is None:
        return None

    value = selection.value
    if isinstance(value, tuple):
        return {'size': list(value)}

    return {'density': value}


def _kpoint_settings_json(settings):
    """Return one explicit, JSON-safe k-point mode."""
    rendered = {
        'gamma': bool(settings.get('gamma', False)),
    }
    density = settings.get('density')
    if density is not None:
        rendered['density'] = density
    else:
        rendered['size'] = list(settings['size'])
    return rendered


def _cell_volume(cell):
    """Return the absolute volume of a three-vector cell."""
    a, b, c = cell
    return abs(float(
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    ))


def fit_lattice_energy_volume(points):
    """Fit a convex quadratic E(V) curve inside the sampled range."""
    points = tuple(points)
    if len(points) < 3:
        return None

    volumes = tuple(_cell_volume(point.cell) for point in points)
    if len(set(volumes)) < 3:
        return None

    import numpy as np

    coefficients = np.polyfit(
        np.asarray(volumes, dtype=float),
        np.asarray(
            [point.energy_ev_per_atom for point in points],
            dtype=float,
        ),
        2,
    )
    quadratic, linear, constant = (
        float(value)
        for value in coefficients
    )
    if not all(
        math.isfinite(value)
        for value in (quadratic, linear, constant)
    ) or quadratic <= 0.0:
        return None

    equilibrium_volume = -linear / (2.0 * quadratic)
    if not min(volumes) <= equilibrium_volume <= max(volumes):
        return None

    minimum_energy = (
        quadratic * equilibrium_volume ** 2
        + linear * equilibrium_volume
        + constant
    )
    if not math.isfinite(minimum_energy):
        return None

    return {
        'model': 'quadratic',
        'equilibrium_volume_angstrom3': equilibrium_volume,
        'minimum_energy_ev_per_atom': minimum_energy,
        'coefficients': (quadratic, linear, constant),
    }


def _stored_selection(points, selected_value, value_getter):
    """Rebuild a plot selection from a value stored in result JSON."""
    if selected_value is None:
        return None

    for index, point in enumerate(points):
        value = value_getter(point)
        if value == selected_value:
            return ConvergenceSelection(
                value=value,
                index=index,
                delta_ev_per_atom=0.0,
                stable_deltas_ev_per_atom=(),
            )

    raise ValueError(
        'Selected convergence value is not present in its stored sweep.'
    )


def load_convergence_results(summary_file):
    """Load versioned result JSON for calculation-free plot generation."""
    summary_file = Path(summary_file)
    if not summary_file.is_file():
        raise ValueError(
            'Convergence result JSON does not exist: ' + str(summary_file)
        )

    try:
        summary = json.loads(summary_file.read_text(encoding='utf-8'))
    except json.JSONDecodeError as exc:
        raise ValueError(
            'Convergence result JSON is not valid: ' + str(exc)
        ) from exc

    if not isinstance(summary, dict):
        raise ValueError('Convergence result JSON must contain an object.')
    if summary.get('schema_version') != 1:
        raise ValueError(
            'Unsupported convergence result schema version: '
            + repr(summary.get('schema_version'))
        )

    engine = summary.get('engine')
    sweeps = summary.get('sweeps')
    selected = summary.get('selected')
    if not isinstance(engine, str) or not engine:
        raise ValueError('Convergence result JSON has no valid engine.')
    if not isinstance(sweeps, dict) or not sweeps:
        raise ValueError('Convergence result JSON has no stored sweeps.')
    if not isinstance(selected, dict):
        raise ValueError('Convergence result JSON has no selected values.')

    try:
        cutoff_result = None
        if 'cutoff' in sweeps:
            cutoff_points = tuple(
                CutoffSweepPoint(
                    cutoff_ev=float(point['cutoff_ev']),
                    total_energy_ev=float(point['total_energy_ev']),
                    energy_ev_per_atom=float(point['energy_ev_per_atom']),
                )
                for point in sweeps['cutoff']
            )
            cutoff_result = CutoffSweepResult(
                points=cutoff_points,
                selection=_stored_selection(
                    cutoff_points,
                    selected.get('cutoff_ev'),
                    lambda point: point.cutoff_ev,
                ),
            )

        kpoint_result = None
        if 'kpoints' in sweeps:
            kpoint_points = []
            for point in sweeps['kpoints']:
                value = point['value']
                if isinstance(value, list):
                    value = tuple(int(component) for component in value)
                settings = dict(point['kpoint_settings'])
                if 'size' in settings:
                    settings['size'] = tuple(settings['size'])
                kpoint_points.append(KPointSweepPoint(
                    value=value,
                    kpoint_settings=settings,
                    total_energy_ev=float(point['total_energy_ev']),
                    energy_ev_per_atom=float(point['energy_ev_per_atom']),
                ))
            kpoint_points = tuple(kpoint_points)
            selected_kpoints = selected.get('kpoints')
            if selected_kpoints is None:
                selected_kpoint_value = None
            elif 'size' in selected_kpoints:
                selected_kpoint_value = tuple(selected_kpoints['size'])
            else:
                selected_kpoint_value = selected_kpoints['density']
            kpoint_result = KPointSweepResult(
                points=kpoint_points,
                selection=_stored_selection(
                    kpoint_points,
                    selected_kpoint_value,
                    lambda point: point.value,
                ),
            )

        lattice_result = None
        if 'lattice' in sweeps:
            lattice_points = tuple(
                LatticeSweepPoint(
                    scale=float(point['scale']),
                    cell=tuple(
                        tuple(float(component) for component in vector)
                        for vector in point['cell']
                    ),
                    total_energy_ev=float(point['total_energy_ev']),
                    energy_ev_per_atom=float(point['energy_ev_per_atom']),
                )
                for point in sweeps['lattice']
            )
            selected_scale = selected.get('lattice_scale')
            lattice_selection = None
            if selected_scale is not None:
                selected_index = next(
                    (
                        index
                        for index, point in enumerate(lattice_points)
                        if point.scale == selected_scale
                    ),
                    None,
                )
                if selected_index is None:
                    raise ValueError(
                        'Selected lattice scale is not present in its '
                        'stored sweep.'
                    )
                selected_point = lattice_points[selected_index]
                lattice_selection = LatticeSelection(
                    scale=selected_point.scale,
                    index=selected_index,
                    total_energy_ev=selected_point.total_energy_ev,
                    energy_ev_per_atom=selected_point.energy_ev_per_atom,
                )
            lattice_result = LatticeSweepResult(
                points=lattice_points,
                selection=lattice_selection,
            )
    except (KeyError, TypeError, ValueError) as exc:
        if isinstance(exc, ValueError) and str(exc).startswith('Selected '):
            raise
        raise ValueError(
            'Convergence result JSON contains invalid sweep data: '
            + str(exc)
        ) from exc

    result = ConvergenceRunResult(
        cutoff=cutoff_result,
        kpoints=kpoint_result,
        lattice=lattice_result,
    )
    if all(value is None for value in (
        result.cutoff,
        result.kpoints,
        result.lattice,
    )):
        raise ValueError(
            'Convergence result JSON has no supported stored sweeps.'
        )

    tasks = tuple(
        task
        for task in ('cutoff', 'kpoints', 'lattice')
        if task in sweeps
    )
    plan = ConvergencePlan(
        engine=engine,
        tasks=tasks,
        input_file=Path(summary.get('input_file', '')),
        geometry_file=Path(summary.get('geometry_file', '')),
    )
    return plan, result


def _result_summary(plan, result):
    """Build the stable, engine-independent JSON result structure."""
    cutoff_selection = None
    if result.cutoff is not None and result.cutoff.selection is not None:
        cutoff_selection = result.cutoff.selection.value

    lattice_selection = None
    if result.lattice is not None and result.lattice.selection is not None:
        lattice_selection = result.lattice.selection.scale

    summary = {
        'schema_version': 1,
        'engine': plan.engine,
        'tasks': list(plan.tasks),
        'input_file': str(plan.input_file),
        'geometry_file': str(plan.geometry_file),
        'selected': {
            'cutoff_ev': cutoff_selection,
            'kpoints': (
                None
                if result.kpoints is None
                else _selected_kpoint_json(result.kpoints.selection)
            ),
            'lattice_scale': lattice_selection,
        },
        'sweeps': {},
    }

    if result.cutoff is not None:
        summary['sweeps']['cutoff'] = [
            {
                'cutoff_ev': point.cutoff_ev,
                'total_energy_ev': point.total_energy_ev,
                'energy_ev_per_atom': point.energy_ev_per_atom,
            }
            for point in result.cutoff.points
        ]

    if result.kpoints is not None:
        summary['sweeps']['kpoints'] = [
            {
                'value': (
                    list(point.value)
                    if isinstance(point.value, tuple)
                    else point.value
                ),
                'kpoint_settings': _kpoint_settings_json(
                    point.kpoint_settings
                ),
                'total_energy_ev': point.total_energy_ev,
                'energy_ev_per_atom': point.energy_ev_per_atom,
            }
            for point in result.kpoints.points
        ]

    if result.lattice is not None:
        lattice_fit = fit_lattice_energy_volume(result.lattice.points)
        summary['sweeps']['lattice'] = [
            {
                'scale': point.scale,
                'cell': [list(vector) for vector in point.cell],
                'volume_angstrom3': _cell_volume(point.cell),
                'total_energy_ev': point.total_energy_ev,
                'energy_ev_per_atom': point.energy_ev_per_atom,
            }
            for point in result.lattice.points
        ]
        summary['lattice_fit'] = (
            None
            if lattice_fit is None
            else {
                key: value
                for key, value in lattice_fit.items()
                if key != 'coefficients'
            }
        )

    return summary


def _result_rows(result):
    """Yield flat rows suitable for plotting or spreadsheet import."""
    if result.cutoff is not None:
        for point in result.cutoff.points:
            yield {
                'task': 'cutoff',
                'parameter_type': 'cutoff_ev',
                'parameter_value': '{:g}'.format(point.cutoff_ev),
                'total_energy_ev': point.total_energy_ev,
                'energy_ev_per_atom': point.energy_ev_per_atom,
            }

    if result.kpoints is not None:
        for point in result.kpoints.points:
            if isinstance(point.value, tuple):
                parameter_type = 'kpoint_mesh'
                parameter_value = 'x'.join(
                    str(value) for value in point.value
                )
            else:
                parameter_type = 'kpoint_density'
                parameter_value = '{:g}'.format(point.value)

            yield {
                'task': 'kpoints',
                'parameter_type': parameter_type,
                'parameter_value': parameter_value,
                'total_energy_ev': point.total_energy_ev,
                'energy_ev_per_atom': point.energy_ev_per_atom,
            }

    if result.lattice is not None:
        for point in result.lattice.points:
            yield {
                'task': 'lattice',
                'parameter_type': 'lattice_scale',
                'parameter_value': '{:g}'.format(point.scale),
                'cell_volume_angstrom3': _cell_volume(point.cell),
                'total_energy_ev': point.total_energy_ev,
                'energy_ev_per_atom': point.energy_ev_per_atom,
            }


def _save_convergence_plot(
    output_file,
    x_values,
    energies_ev_per_atom,
    *,
    title,
    x_label,
    selected_index=None,
    tick_labels=None,
    reference='last',
    fit_curve=None,
    fit_minimum=None,
):
    """Write one headless relative-energy convergence plot."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    x_values = tuple(x_values)
    energies = tuple(float(value) for value in energies_ev_per_atom)
    if not x_values or len(x_values) != len(energies):
        raise ValueError(
            'Convergence plot values and energies must be non-empty '
            'sequences of equal length.'
        )

    if reference == 'minimum':
        reference_energy = min(energies)
        reference_label = 'minimum'
    else:
        reference_energy = energies[-1]
        reference_label = 'last point'

    relative_energies = tuple(
        (energy - reference_energy) * 1000.0
        for energy in energies
    )

    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)

    figure = Figure(figsize=(7.2, 4.8))
    FigureCanvasAgg(figure)
    axes = figure.subplots()

    try:
        axes.plot(
            x_values,
            relative_energies,
            color='tab:blue',
            marker='o',
            linewidth=1.5,
        )
        axes.axhline(
            0.0,
            color='0.35',
            linewidth=0.8,
            linestyle=':',
        )

        if fit_curve is not None:
            fit_x, fit_energies = fit_curve
            axes.plot(
                fit_x,
                [
                    (float(energy) - reference_energy) * 1000.0
                    for energy in fit_energies
                ],
                color='tab:orange',
                linewidth=1.4,
                label='Quadratic fit',
            )

        if selected_index is not None:
            selected_x = x_values[selected_index]
            selected_energy = relative_energies[selected_index]
            axes.axvline(
                selected_x,
                color='tab:red',
                linewidth=1.0,
                linestyle='--',
                label='Selected',
            )
            axes.scatter(
                [selected_x],
                [selected_energy],
                color='tab:red',
                edgecolor='white',
                linewidth=0.7,
                s=55,
                zorder=3,
            )

        if fit_minimum is not None:
            fit_volume, fit_energy = fit_minimum
            axes.scatter(
                [fit_volume],
                [(float(fit_energy) - reference_energy) * 1000.0],
                color='tab:orange',
                marker='*',
                edgecolor='black',
                linewidth=0.5,
                s=110,
                label='Fit minimum',
                zorder=4,
            )

        if selected_index is not None or fit_curve is not None:
            axes.legend()

        if tick_labels is not None:
            axes.set_xticks(x_values)
            axes.set_xticklabels(tick_labels)

        axes.set_title(title)
        axes.set_xlabel(x_label)
        axes.set_ylabel(
            'Energy - {} (meV/atom)'.format(reference_label)
        )
        axes.grid(True, alpha=0.25)
        figure.tight_layout()
        figure.savefig(
            output_file,
            dpi=300,
            bbox_inches='tight',
        )
    finally:
        figure.clear()

    return output_file


def write_convergence_plots(plan, result, workdir):
    """Write one PNG relative-energy plot for every completed sweep."""
    workdir = Path(workdir)
    artifacts = {}

    if result.cutoff is not None:
        points = result.cutoff.points
        artifacts['cutoff_plot'] = _save_convergence_plot(
            workdir / 'convergence-cutoff.png',
            [point.cutoff_ev for point in points],
            [point.energy_ev_per_atom for point in points],
            title=plan.engine + ' cutoff convergence',
            x_label='Plane-wave cutoff (eV)',
            selected_index=(
                None
                if result.cutoff.selection is None
                else result.cutoff.selection.index
            ),
        )

    if result.kpoints is not None:
        points = result.kpoints.points
        mesh_mode = bool(points) and isinstance(points[0].value, tuple)
        if mesh_mode:
            x_values = tuple(range(len(points)))
            tick_labels = tuple(
                'x'.join(str(value) for value in point.value)
                for point in points
            )
            x_label = 'K-point mesh'
        else:
            x_values = tuple(point.value for point in points)
            tick_labels = None
            x_label = 'K-point density (points per angstrom)'

        artifacts['kpoint_plot'] = _save_convergence_plot(
            workdir / 'convergence-kpoints.png',
            x_values,
            [point.energy_ev_per_atom for point in points],
            title=plan.engine + ' k-point convergence',
            x_label=x_label,
            selected_index=(
                None
                if result.kpoints.selection is None
                else result.kpoints.selection.index
            ),
            tick_labels=tick_labels,
        )

    if result.lattice is not None:
        points = result.lattice.points
        volumes = tuple(_cell_volume(point.cell) for point in points)
        fit = fit_lattice_energy_volume(points)
        fit_curve = None
        fit_minimum = None
        if fit is not None:
            import numpy as np

            fit_volumes = np.linspace(
                min(volumes),
                max(volumes),
                200,
            )
            quadratic, linear, constant = fit['coefficients']
            fit_energies = (
                quadratic * fit_volumes ** 2
                + linear * fit_volumes
                + constant
            )
            fit_curve = (fit_volumes, fit_energies)
            fit_minimum = (
                fit['equilibrium_volume_angstrom3'],
                fit['minimum_energy_ev_per_atom'],
            )

        artifacts['lattice_plot'] = _save_convergence_plot(
            workdir / 'convergence-lattice.png',
            volumes,
            [point.energy_ev_per_atom for point in points],
            title=plan.engine + ' energy-volume convergence',
            x_label='Cell volume (Angstrom^3)',
            selected_index=(
                None
                if result.lattice.selection is None
                else result.lattice.selection.index
            ),
            reference='minimum',
            fit_curve=fit_curve,
            fit_minimum=fit_minimum,
        )

    return artifacts


def write_convergence_results(
    config,
    plan,
    result,
    *,
    structure_writer=None,
    plot_writer=None,
):
    """Persist machine-readable results and the optimized structure."""
    workdir = _resolve_workdir(config, plan)
    workdir.mkdir(parents=True, exist_ok=True)

    summary_file = workdir / 'convergence-results.json'
    summary_file.write_text(
        json.dumps(
            _result_summary(plan, result),
            indent=2,
            sort_keys=True,
        ) + '\n',
        encoding='utf-8',
    )

    csv_file = workdir / 'convergence-results.dat'
    fieldnames = (
        'task',
        'parameter_type',
        'parameter_value',
        'cell_volume_angstrom3',
        'total_energy_ev',
        'energy_ev_per_atom',
    )
    from nanoworks.tableio import DatWriter
    with csv_file.open('w', encoding='utf-8') as fd:
        writer = DatWriter(fd)
        writer.writerow(fieldnames)
        for row in _result_rows(result):
            writer.writerow([row.get(name) for name in fieldnames])

    artifacts = {
        'summary': summary_file,
        'table': csv_file,
    }

    if config.get('Convergence_plot', True):
        if plot_writer is None:
            plot_writer = write_convergence_plots
        artifacts.update(plot_writer(plan, result, workdir))

    if (
        result.lattice is not None
        and result.lattice.selection is not None
        and result.lattice.optimized_atoms is not None
    ):
        if structure_writer is None:
            from ase.io import write

            structure_writer = write

        structure_file = (
            workdir / (plan.geometry_file.stem + '-optimized.cif')
        )
        structure_writer(
            str(structure_file),
            result.lattice.optimized_atoms,
            format='cif',
        )
        artifacts['optimized_structure'] = structure_file

    return artifacts


def format_convergence_result(plan, result, artifacts=None):
    """Render completed convergence sweeps."""
    lines = [
        'Nanoworks dftconverge result',
        'Engine: ' + plan.engine,
    ]

    if result.cutoff is not None:
        lines.append('Cutoff points:')
        lines.extend(
            '  {0:g} eV: {1:.12g} eV ({2:.12g} eV/atom)'.format(
                point.cutoff_ev,
                point.total_energy_ev,
                point.energy_ev_per_atom,
            )
            for point in result.cutoff.points
        )
        if result.cutoff.selection is None:
            lines.append('Selected cutoff: none (tolerance not reached)')
        else:
            lines.append(
                'Selected cutoff: {0:g} eV'.format(
                    result.cutoff.selection.value
                )
            )

    if result.kpoints is not None:
        lines.append('K-point points:')
        for point in result.kpoints.points:
            if isinstance(point.value, tuple):
                label = 'x'.join(str(value) for value in point.value)
            else:
                label = '{:g} density'.format(point.value)
            lines.append(
                '  {0}: {1:.12g} eV ({2:.12g} eV/atom)'.format(
                    label,
                    point.total_energy_ev,
                    point.energy_ev_per_atom,
                )
            )

        if result.kpoints.selection is None:
            lines.append('Selected k-points: none (tolerance not reached)')
        else:
            selected = result.kpoints.selection.value
            if isinstance(selected, tuple):
                selected = 'x'.join(str(value) for value in selected)
            else:
                selected = '{:g} density'.format(selected)
            lines.append('Selected k-points: ' + selected)

    if result.lattice is not None:
        lines.append('Lattice-scale points:')
        lines.extend(
            '  {0:g}: {1:.12g} eV ({2:.12g} eV/atom)'.format(
                point.scale,
                point.total_energy_ev,
                point.energy_ev_per_atom,
            )
            for point in result.lattice.points
        )
        if result.lattice.selection is None:
            lines.append(
                'Selected lattice scale: none '
                '(minimum not bracketed)'
            )
        else:
            lines.append(
                'Selected lattice scale: {0:g}'.format(
                    result.lattice.selection.scale
                )
            )
        lattice_fit = fit_lattice_energy_volume(result.lattice.points)
        if lattice_fit is not None:
            lines.append(
                'Quadratic E(V) fit minimum: '
                '{0:.8g} Angstrom^3 ({1:.12g} eV/atom)'.format(
                    lattice_fit['equilibrium_volume_angstrom3'],
                    lattice_fit['minimum_energy_ev_per_atom'],
                )
            )

    if artifacts:
        lines.append('Artifacts:')
        lines.extend(
            '  {0}: {1}'.format(name, path)
            for name, path in artifacts.items()
        )

    return '\n'.join(lines)


def format_plot_result(summary_file, plan, artifacts):
    """Render a calculation-free plot regeneration result."""
    lines = [
        'Nanoworks dftconverge plots',
        'Engine: ' + plan.engine,
        'Source: ' + str(summary_file),
        'Artifacts:',
    ]
    lines.extend(
        '  {0}: {1}'.format(name, path)
        for name, path in artifacts.items()
    )
    return '\n'.join(lines)


def main(argv=None):
    """Validate or execute a convergence workflow plan."""
    parser = create_parser()
    args = parser.parse_args(argv)

    try:
        if os.environ.get(GPAW_MPI_ENV) == '1':
            validate_gpaw_mpi_world(args.parallel)

        if args.plot_results is not None:
            if args.input is not None or args.geometry is not None:
                raise ValueError(
                    '--plot-results cannot be combined with --input or '
                    '--geometry.'
                )
            if args.check:
                raise ValueError(
                    '--plot-results cannot be combined with --check.'
                )
            if args.parallel != 1:
                raise ValueError(
                    '--parallel is not used with --plot-results.'
                )
            summary_file = Path(args.plot_results).resolve()
            plan, result = load_convergence_results(summary_file)
            artifacts = write_convergence_plots(
                plan,
                result,
                summary_file.parent,
            )
            rendered = format_plot_result(
                summary_file,
                plan,
                artifacts,
            )
        else:
            if args.input is None or args.geometry is None:
                raise ValueError(
                    '--input and --geometry are required unless '
                    '--plot-results is used.'
                )
            config = load_convergence_input(args.input)
            plan = build_convergence_plan(
                config=config,
                input_file=args.input,
                geometry_file=args.geometry,
                parallel_cores=args.parallel,
            )
            if args.check:
                validate_convergence_config(config, plan)
                rendered = format_plan(plan)
            else:
                if (
                    plan.engine == 'GPAW'
                    and plan.parallel_cores > 1
                    and os.environ.get(GPAW_MPI_ENV) != '1'
                ):
                    restart_gpaw_with_mpi(plan.parallel_cores, args)

                rank = _parallel_rank()
                result = execute_with_citations(config, plan, rank)
                if rank == 0:
                    artifacts = write_convergence_results(
                        config,
                        plan,
                        result,
                    )
                    rendered = format_convergence_result(
                        plan,
                        result,
                        artifacts=artifacts,
                    )
                else:
                    rendered = None
    except (
        ImportError,
        NotImplementedError,
        OSError,
        RuntimeError,
        SyntaxError,
        TypeError,
        ValueError,
    ) as exc:
        parser.error(str(exc))

    if rendered is not None:
        print(rendered)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

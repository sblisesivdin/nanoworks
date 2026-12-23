# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

"""Quantum ESPRESSO computation engine helpers."""

from nanoworks.tableio import DatWriter
import math
import operator
import re
import os
import shutil
import subprocess
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from ase.units import Bohr
from ase.io.espresso import label_to_symbol
from ase.data import atomic_masses, atomic_numbers
from ase.calculators.calculator import kptdensity2monkhorstpack
from nanoworks.pseudos import (
    read_upf_atomic_manifolds,
    read_upf_z_valence,
)
from nanoworks.hubbard import normalize_hubbard_u
from nanoworks.optical import (
    validate_optical_table, derive_optical_table, write_optical_table,
    REDUCED_PLANCK_EV_SECONDS, SPEED_OF_LIGHT_CM_PER_SECOND,
)
from nanoworks.cutoffs import (
    validate_cutoff_settings, resolve_qe_cutoff_settings, EV_PER_RYDBERG,
)
from nanoworks.electrostatics import resolve_qe_electrostatic_settings
from nanoworks.hybrids import (
    resolve_hybrid_settings,
    validate_exx_cutoff,
    validate_exx_kpoint_density,
)
from nanoworks.elasticity import (
    analyze_elastic_stability,
    calculate_2d_elastic_properties,
    resolve_elastic_dimensionality,
)

QE_REFERENCE_VERSION = (7, 4, 1)
THERMO_PW_SUPPORTED_VERSION = (2, 1, 0)
THERMO_PW_ELASTIC_DATA_BASENAME = 'nanoworks_elastic_constants.dat'

# CODATA-compatible conversion used by ASE and QE-related workflows.
THZ_PER_CM_MINUS_ONE = 0.0299792458
BOLTZMANN_EV_PER_K = 8.617333262145e-5
EV_PER_THZ = 4.135667696e-3
KJ_PER_MOL_PER_EV = 96.48533212331002


def ev_to_rydberg(value):
    """Convert an energy value from electron-volts to Rydberg."""
    return float(value) / EV_PER_RYDBERG

def rydberg_to_ev(value):
    """Convert an energy value from Rydberg to electron-volts."""
    return float(value) * EV_PER_RYDBERG


def resolve_qe_dispersion_settings(vdw_calc='None'):
    """Translate the portable dispersion choice to QE ``&SYSTEM``."""
    method = str(
        'None' if vdw_calc is None else vdw_calc
    ).strip().upper()

    if method == 'NONE':
        return {}

    if method == 'D3':
        return {
            'vdw_corr': 'grimme-d3',
        }

    raise ValueError(
        "QE vdW_calc must be 'None' or 'D3'."
    )


def build_control_settings(
    calculation='scf',
    prefix='nanoworks',
    pseudo_dir=None,
    outdir=None,
    calculate_stress=False,
    calculate_forces=False,
):
    """Build the QE &CONTROL namelist settings."""
    calculation = str(
        calculation
    ).lower()

    settings = {
        'calculation': calculation,
        'prefix': str(prefix),
        # Spill multi-k-point wavefunctions to disk and retain the saved state.
        'disk_io': 'medium',
    }

    if calculation == 'bands':
        settings['verbosity'] = 'high'

    if calculate_stress:
        settings['tstress'] = True
    if calculate_forces:
        settings['tprnfor'] = True

    if pseudo_dir is not None:
        settings['pseudo_dir'] = str(pseudo_dir)

    if outdir is not None:
        settings['outdir'] = str(outdir)

    return settings


def build_system_settings(
    cutoff_ev,
    nat,
    ntyp,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    xc_calc=None,
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    exx_qpoint_grid=None,
    density_cutoff_ratio=4.0,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Build the basic QE &SYSTEM namelist settings."""
    cutoff_settings = validate_cutoff_settings(
        wavefunction_cutoff=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
    )
    settings = {
        'ibrav': 0,
        'nat': int(nat),
        'ntyp': int(ntyp),
        'ecutwfc': ev_to_rydberg(
            cutoff_settings['wavefunction_ev']
        ),
        'ecutrho': ev_to_rydberg(
            cutoff_settings['density_ev']
        ),
    }
    settings.update(resolve_qe_electrostatic_settings(
        boundary=electrostatic_boundary,
        normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
    ))
    settings.update(
        resolve_qe_dispersion_settings(
            vdw_calc
        )
    )

    xc_settings = None

    if xc_calc is not None:
        xc_settings = resolve_qe_xc_settings(
            xc_calc=xc_calc,
            pseudo_xc=pseudo_xc,
            exx_fraction=exx_fraction,
            omega=omega,
        )

        settings['input_dft'] = xc_settings[
            'input_dft'
        ]

        if xc_settings['hybrid']:
            settings['exx_fraction'] = xc_settings[
                'exx_fraction'
            ]

            if (
                xc_settings['screening_parameter']
                is not None
            ):
                settings['screening_parameter'] = (
                    xc_settings[
                        'screening_parameter'
                    ]
                )

    if exx_qpoint_grid is not None:
        if (
            xc_settings is None
            or not xc_settings['hybrid']
        ):
            raise ValueError(
                "QE EXX q-point grids require a hybrid functional."
            )

        nq1, nq2, nq3 = (
            _normalize_qe_exx_qpoint_grid(
                exx_qpoint_grid
            )
        )

        settings.update({
            'nqx1': nq1,
            'nqx2': nq2,
            'nqx3': nq3,
        })

    if exx_cutoff_ev is not None:
        if (
            xc_settings is None
            or not xc_settings['hybrid']
        ):
            raise ValueError(
                "EXX_cutoff requires a QE hybrid functional."
            )
        exx_cutoff_ev = validate_exx_cutoff(
            exx_cutoff_ev,
            cutoff_settings['wavefunction_ev'],
        )
        settings['ecutfock'] = ev_to_rydberg(exx_cutoff_ev)

    if total_charge != 0.0:
        settings['tot_charge'] = float(total_charge)

    if nbands is not None:
        settings['nbnd'] = int(nbands)

    if spin_orbit:
        settings['noncolin'] = True
        settings['lspinorb'] = True
    elif spinpol:
        settings['nspin'] = 2

    return settings

def build_cell_parameters(atoms):
    """Build QE CELL_PARAMETERS data from an ASE Atoms object."""
    vectors = [
        tuple(float(value) for value in vector)
        for vector in atoms.cell.array
    ]

    return {
        'option': 'angstrom',
        'vectors': vectors,
    }


def build_atomic_positions(atoms):
    """Build QE ATOMIC_POSITIONS data from an ASE Atoms object."""
    positions = []

    for symbol, position in zip(
        atoms.get_chemical_symbols(),
        atoms.get_positions(),
    ):
        positions.append(
            (
                symbol,
                float(position[0]),
                float(position[1]),
                float(position[2]),
            )
        )

    return {
        'option': 'angstrom',
        'positions': positions,
    }


def build_atomic_species(atoms, pseudopotentials):
    """Build QE ATOMIC_SPECIES data from an ASE Atoms object."""
    symbols = list(dict.fromkeys(atoms.get_chemical_symbols()))

    missing = [
        symbol
        for symbol in symbols
        if symbol not in pseudopotentials
    ]

    if missing:
        raise ValueError(
            "Missing pseudopotential mapping for: "
            + ", ".join(missing)
        )

    species = []

    for symbol in symbols:
        atomic_number = atomic_numbers[symbol]
        mass = float(atomic_masses[atomic_number])

        species.append(
            (
                symbol,
                mass,
                str(pseudopotentials[symbol]),
            )
        )

    return species

def build_qe_magnetic_species(
    atoms,
    pseudopotentials,
    pseudo_dir,
    magnetic_moments,
):
    """Build QE species and positions for collinear magnetism."""
    chemical_symbols = (
        atoms.get_chemical_symbols()
    )

    moments = [
        float(value)
        for value in magnetic_moments
    ]

    if len(moments) != len(atoms):
        raise ValueError(
            "QE magnetic moment count must match "
            "the number of atoms."
        )

    if not any(
        abs(moment) > 1.0e-12
        for moment in moments
    ):
        raise ValueError(
            "QE spin-polarized calculations require at least "
            "one non-zero initial magnetic moment."
        )

    missing = sorted({
        symbol
        for symbol in chemical_symbols
        if symbol not in pseudopotentials
    })

    if missing:
        raise ValueError(
            "Missing pseudopotential mapping for: "
            + ", ".join(missing)
        )

    moment_groups = {}
    atom_group_keys = []

    for symbol, moment in zip(
        chemical_symbols,
        moments,
    ):
        groups = moment_groups.setdefault(
            symbol,
            [],
        )

        group_index = None

        for index, existing_moment in enumerate(
            groups
        ):
            if abs(
                existing_moment
                - moment
            ) <= 1.0e-12:
                group_index = index
                break

        if group_index is None:
            groups.append(
                moment
            )

            group_index = (
                len(groups) - 1
            )

        atom_group_keys.append(
            (
                symbol,
                group_index,
            )
        )

    labels = {}

    for symbol, groups in moment_groups.items():
        if len(groups) == 1:
            labels[
                (
                    symbol,
                    0,
                )
            ] = symbol

            continue

        if len(groups) > 9:
            raise ValueError(
                "QE magnetic species labeling supports at most "
                f"nine distinct moments for element {symbol}."
            )

        for group_index in range(
            len(groups)
        ):
            label = (
                f"{symbol}"
                f"{group_index + 1}"
            )

            if len(label) > 3:
                raise ValueError(
                    "QE atomic species labels must not exceed "
                    f"three characters: {label}"
                )

            labels[
                (
                    symbol,
                    group_index,
                )
            ] = label

    z_valence_by_symbol = {}

    for symbol in moment_groups:
        pseudo_file = Path(
            pseudopotentials[symbol]
        )

        if not pseudo_file.is_absolute():
            pseudo_file = (
                Path(pseudo_dir)
                / pseudo_file
            )

        z_valence_by_symbol[
            symbol
        ] = read_upf_z_valence(
            pseudo_file
        )

    species = []
    starting_magnetizations = {}
    seen_group_keys = set()

    for group_key in atom_group_keys:
        if group_key in seen_group_keys:
            continue

        seen_group_keys.add(
            group_key
        )

        symbol, group_index = group_key

        moment = moment_groups[
            symbol
        ][group_index]

        fraction = (
            moment
            / z_valence_by_symbol[symbol]
        )

        if abs(fraction) > 1.0:
            raise ValueError(
                "QE 7.4.1 starting magnetization must be "
                "between -1 and 1. The requested moment is "
                f"too large for species {symbol}."
            )

        atomic_number = atomic_numbers[
            symbol
        ]

        species.append(
            (
                labels[group_key],
                float(
                    atomic_masses[
                        atomic_number
                    ]
                ),
                str(
                    pseudopotentials[
                        symbol
                    ]
                ),
            )
        )

        species_index = len(
            species
        )

        starting_magnetizations[
            f'starting_magnetization({species_index})'
        ] = fraction

    if len(species) > 10:
        raise ValueError(
            "QE 7.4.1 supports at most ten atomic species."
        )

    positions = []

    for group_key, position in zip(
        atom_group_keys,
        atoms.get_positions(),
    ):
        positions.append(
            (
                labels[group_key],
                float(position[0]),
                float(position[1]),
                float(position[2]),
            )
        )

    return {
        'species': species,
        'positions': {
            'option': 'angstrom',
            'positions': positions,
        },
        'starting_magnetizations': (
            starting_magnetizations
        ),
        'species_labels': [
            labels[group_key]
            for group_key in atom_group_keys
        ],
        'magnetic_moments': moments,
        'ntyp': len(species),
    }

def resolve_qe_kpoint_size(
    atoms,
    density=None,
    size=(5, 5, 5),
):
    """Resolve Nanoworks k-point settings to an explicit QE mesh."""
    if density is not None:
        if isinstance(density, (bool, np.bool_)):
            raise ValueError("QE k-point density must be finite and greater than zero.")
        density = float(density)

        if not math.isfinite(density) or density <= 0.0:
            raise ValueError(
                "QE k-point density must be finite and greater than zero."
            )

        mesh = kptdensity2monkhorstpack(
            atoms,
            kptdensity=density,
            even=None,
        )

        return tuple(
            int(value)
            for value in mesh
        )

    values = tuple(size)
    if len(values) != 3:
        raise ValueError("QE k-point mesh must contain exactly 3 values.")

    mesh = []
    for value in values:
        try:
            integer = int(value)
            valid = (not isinstance(value, (bool, np.bool_))
                     and integer > 0 and float(value) == integer)
        except (TypeError, ValueError, OverflowError):
            valid = False
        if not valid:
            raise ValueError("QE k-point mesh values must be positive integers.")
        mesh.append(integer)
    return tuple(mesh)


def resolve_qe_exx_qpoint_grid(atoms, density):
    """Resolve an exact-exchange density to a QE q-point mesh."""
    density = validate_exx_kpoint_density(density)
    if density is None:
        return None

    return resolve_qe_kpoint_size(
        atoms,
        density=density,
        size=None,
    )

def build_kpoint_settings(size, gamma=False):
    """Build a QE automatic K_POINTS mesh.

    Nanoworks ``gamma=True`` means a Gamma-centered mesh, not a
    Gamma-only calculation.
    """
    mesh = resolve_qe_kpoint_size(None, size=size)

    if gamma:
        shifts = (0, 0, 0)
    else:
        shifts = tuple(
            1 if value % 2 == 0 else 0
            for value in mesh
        )

    return {
        'option': 'automatic',
        'size': mesh,
        'shift': shifts,
    }

def build_band_path(atoms, path, npoints):
    """Build an explicit QE band path from an ASE Atoms object."""
    npoints = int(npoints)

    if npoints < 2:
        raise ValueError(
            "QE band path must contain at least 2 k-points."
        )

    if path is not None:
        path = str(path).strip()

        if not path:
            raise ValueError(
                "QE band path must not be empty."
            )

    try:
        band_path = atoms.cell.bandpath(
            path=path,
            npoints=npoints,
        )
    except KeyError as exc:
        automatic_path = atoms.cell.bandpath(npoints=0)
        available = ', '.join(sorted(automatic_path.special_points))
        raise ValueError(
            f"Requested reciprocal-space path {path!r} contains point "
            f"{exc.args[0]!r}, which is unavailable for the current cell. "
            f"Available points: {available}. Geometry optimization can "
            "change the cell and its special points. Choose a path using "
            "these points, or use None for an automatic path "
            f"({automatic_path.path})."
        ) from exc

    distances, special_distances, labels = (
        band_path.get_linear_kpoint_axis()
    )

    kpoints = [
        tuple(float(value) for value in kpoint)
        for kpoint in band_path.kpts
    ]

    return {
        'option': 'crystal',
        'path': band_path.path,
        'kpoints': kpoints,
        'distances': [
            float(value)
            for value in distances
        ],
        'special_distances': [
            float(value)
            for value in special_distances
        ],
        'labels': list(labels),
        'npoints': len(kpoints),
    }

def render_band_kpoints(settings):
    """Render an explicit QE K_POINTS crystal card."""
    option = str(
        settings.get('option', '')
    ).strip().lower()

    if option != 'crystal':
        raise ValueError(
            "QE explicit band k-points must use crystal coordinates."
        )

    kpoints = list(
        settings.get('kpoints', [])
    )

    if not kpoints:
        raise ValueError(
            "QE band path does not contain any k-points."
        )

    declared_npoints = settings.get('npoints')

    if (
        declared_npoints is not None
        and int(declared_npoints) != len(kpoints)
    ):
        raise ValueError(
            "QE band path point count does not match its metadata."
        )

    lines = [
        'K_POINTS crystal',
        str(len(kpoints)),
    ]

    for kpoint in kpoints:
        if len(kpoint) != 3:
            raise ValueError(
                "Each QE band k-point must contain exactly 3 coordinates."
            )

        x, y, z = (
            float(value)
            for value in kpoint
        )

        lines.append(
            f"{x:.12f} {y:.12f} {z:.12f} 1.0"
        )

    return "\n".join(lines)

def _normalize_qe_exx_qpoint_grid(qpoint_grid):
    """Validate and normalize a QE EXX q-point grid."""
    try:
        raw_grid = tuple(qpoint_grid)
    except TypeError as error:
        raise ValueError(
            "QE EXX q-point grid must contain exactly 3 values."
        ) from error

    if len(raw_grid) != 3:
        raise ValueError(
            "QE EXX q-point grid must contain exactly 3 values."
        )

    try:
        grid = tuple(
            int(value)
            for value in raw_grid
        )
    except (TypeError, ValueError) as error:
        raise ValueError(
            "QE EXX q-point grid values must be positive integers."
        ) from error

    if any(
        float(value) != parsed
        for value, parsed in zip(raw_grid, grid)
    ):
        raise ValueError(
            "QE EXX q-point grid values must be positive integers."
        )

    if any(value <= 0 for value in grid):
        raise ValueError(
            "QE EXX q-point grid values must be positive integers."
        )

    return grid


def build_qe_exx_additional_kpoints(
    band_path,
    qpoint_grid,
):
    """Build the ordered hybrid path; QE generates its k+q helper points."""
    band_kpoints = list(
        band_path.get('kpoints', [])
    )

    if not band_kpoints:
        raise ValueError(
            "QE hybrid band path does not contain any k-points."
        )

    declared_npoints = band_path.get(
        'npoints'
    )

    if (
        declared_npoints is not None
        and int(declared_npoints) != len(band_kpoints)
    ):
        raise ValueError(
            "QE hybrid band path point count does not match "
            "its metadata."
        )

    grid = _normalize_qe_exx_qpoint_grid(
        qpoint_grid
    )

    normalized_band_kpoints = []

    for kpoint in band_kpoints:
        if len(kpoint) != 3:
            raise ValueError(
                "Each QE hybrid band k-point must contain exactly "
                "3 coordinates."
            )

        coordinates = tuple(
            float(value)
            for value in kpoint
        )

        if not all(
            math.isfinite(value)
            for value in coordinates
        ):
            raise ValueError(
                "QE hybrid band k-point coordinates must be finite."
            )

        normalized_band_kpoints.append(
            coordinates
        )

    # QE 7.4.1 expands every ADDITIONAL_K_POINTS entry over the nqx grid.
    # Supply only the ordered path; pre-expanding here duplicates that work.
    additional_kpoints = list(normalized_band_kpoints)

    band_point_count = len(
        normalized_band_kpoints
    )

    return {
        'option': 'crystal',
        'kpoints': additional_kpoints,
        'npoints': len(additional_kpoints),
        'band_indices': list(
            range(band_point_count)
        ),
        'helper_indices': list(
            range(
                band_point_count,
                len(additional_kpoints),
            )
        ),
        'qpoint_grid': grid,
    }

def render_qe_exx_additional_kpoints(settings):
    """Render a QE ADDITIONAL_K_POINTS card for a hybrid SCF run."""
    option = str(
        settings.get('option', '')
    ).strip().lower()

    if option != 'crystal':
        raise ValueError(
            "QE EXX additional k-points must use crystal coordinates."
        )

    kpoints = list(
        settings.get('kpoints', [])
    )

    if not kpoints:
        raise ValueError(
            "QE EXX additional k-point list must not be empty."
        )

    declared_npoints = settings.get(
        'npoints'
    )

    if (
        declared_npoints is not None
        and int(declared_npoints) != len(kpoints)
    ):
        raise ValueError(
            "QE EXX additional k-point count does not match "
            "its metadata."
        )

    lines = [
        'ADDITIONAL_K_POINTS crystal',
        str(len(kpoints)),
    ]

    for kpoint in kpoints:
        if len(kpoint) != 3:
            raise ValueError(
                "Each QE EXX additional k-point must contain exactly "
                "3 coordinates."
            )

        x, y, z = (
            float(value)
            for value in kpoint
        )

        if not all(
            math.isfinite(value)
            for value in (x, y, z)
        ):
            raise ValueError(
                "QE EXX additional k-point coordinates must be finite."
            )

        lines.append(
            f"{x:.12f} {y:.12f} {z:.12f} 0.0"
        )

    return "\n".join(lines)

def validate_qe_version(
    version,
    supported=QE_REFERENCE_VERSION,
):
    """Warn when QE differs from the release supported by Nanoworks."""
    if version is None:
        raise ValueError(
            "Quantum ESPRESSO version could not be detected "
            "from the pw.x output."
        )

    version = tuple(
        int(value)
        for value in version
    )

    supported = tuple(
        int(value)
        for value in supported
    )

    if version != supported:
        detected = '.'.join(
            str(value)
            for value in version
        )

        required = '.'.join(
            str(value)
            for value in supported
        )

        warnings.warn(
            "This Nanoworks version supports Quantum ESPRESSO "
            f"{required}; detected Quantum ESPRESSO {detected}. "
            "The calculation will continue, but this QE version "
            "has not been validated.",
            RuntimeWarning,
            stacklevel=2,
        )

    return version


def render_thermo_control():
    """Render elasticity settings that retain the input Cartesian frame."""
    # All generated PW inputs use ibrav=0. Standard strains retain these
    # cell vectors; find_ibrav/advanced can rotate or replace their basis.
    # Continuing with ibrav=0 also supports supercells without identifying
    # them as a different primitive cell before the elastic calculation.
    return (
        "&INPUT_THERMO\n"
        "  what='scf_elastic_constants',\n"
        "  elastic_algorithm='standard',\n"
        "  continue_zero_ibrav=.true.,\n"
        f"  fl_el_cons='{THERMO_PW_ELASTIC_DATA_BASENAME}'\n"
        "/\n"
    )

def resolve_qe_xc_settings(
    xc_calc,
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
):
    """Resolve portable XC names and require a compatible UPF XC reference."""
    xc_name = xc_calc.get('name') if isinstance(xc_calc, dict) else xc_calc
    xc = str(xc_name).strip().lower().replace('_', '').replace('-', '')
    pseudo_xc = str(
        pseudo_xc
    ).strip().lower()

    if xc in ('lda', 'ldapw', 'pw'):
        if pseudo_xc != 'lda':
            raise ValueError(
                "QE LDA-PW requires LDA pseudopotentials. Select Pseudo_family='jth' "
                "for the managed LDA-PW table; PseudoDojo NC remains PBE by default.")
        # QE's 'LDA' alias means PZ, while JTH uses Perdew-Wang (PW92).
        return {'name': 'LDA', 'input_dft': 'PW', 'hybrid': False,
                'exx_fraction': None, 'screening_parameter': None, 'pseudo_xc': 'lda'}

    if pseudo_xc != 'pbe':
        raise ValueError(
            f"QE XC '{xc_calc}' requires the installed "
            f"PBE pseudopotentials, not '{pseudo_xc}'."
        )

    hybrid = resolve_hybrid_settings(
        xc_calc,
        exx_fraction=exx_fraction,
        omega=omega,
        engine='QE',
    )
    if hybrid is None:
        if xc != 'pbe':
            raise ValueError(
                "The current Nanoworks QE backend supports PBE, LDA-PW, "
                "HSE06, HSE03, and PBE0. "
                f"Requested XC: {xc_calc}"
            )
        settings = {
            'name': 'PBE',
            'input_dft': 'PBE',
            'hybrid': False,
            'exx_fraction': None,
            'screening_parameter': None,
        }
    else:
        fraction = hybrid['exx_fraction']
        if fraction is None:
            fraction = hybrid['default_exx_fraction']
        screening = hybrid['omega']
        if screening is None:
            screening = hybrid['default_omega']
        settings = {
            'name': hybrid['name'],
            'input_dft': (
                'HSE' if hybrid['screened'] else hybrid['name']
            ),
            'hybrid': True,
            'exx_fraction': fraction,
            'screening_parameter': screening,
        }

    settings['pseudo_xc'] = pseudo_xc
    return settings


def validate_qe_xc(
    xc_calc,
    pseudo_xc='pbe',
    allow_hybrid=False,
):
    """Validate XC compatibility with the installed QE pseudo set."""
    settings = resolve_qe_xc_settings(
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
    )

    if settings['hybrid'] and not allow_hybrid:
        raise ValueError(
            f"QE hybrid XC '{settings['name']}' is not enabled "
            "for this calculation stage yet."
        )

    return settings['name'].lower()

def resolve_qe_hubbard(
    hubbard_u,
    pseudopotentials,
    pseudo_dir,
):
    """Translate Nanoworks Hubbard_U to QE Hubbard settings."""
    hubbard_u = normalize_hubbard_u(hubbard_u)

    if not hubbard_u:
        return None

    parameters = []
    corrected_elements = set()

    for full_manifold, value_ev in hubbard_u.items():
        symbol, manifold = full_manifold.split('-', 1)

        if symbol in corrected_elements:
            raise ValueError(
                'QE supports one Hubbard_U correction per element: '
                f'{symbol}'
            )

        corrected_elements.add(symbol)

        if symbol not in pseudopotentials:
            raise ValueError(
                "QE Hubbard parameters refer to an element "
                f"without a pseudopotential: {symbol}"
            )

        pseudo_file = Path(
            pseudopotentials[
                symbol
            ]
        )

        if not pseudo_file.is_absolute():
            if pseudo_dir is None:
                raise ValueError(
                    "QE Hubbard manifold resolution requires "
                    "a pseudopotential directory."
                )

            pseudo_file = (
                Path(pseudo_dir)
                / pseudo_file
            )

        available_manifolds = (
            read_upf_atomic_manifolds(
                pseudo_file
            )
        )

        if manifold not in available_manifolds:
            raise ValueError(
                f"QE Hubbard manifold {symbol}-{manifold} "
                "was not found in pseudopotential "
                f"'{pseudo_file}'. Available manifolds: "
                + ", ".join(
                    available_manifolds
                )
            )

        parameters.append({
            'symbol': symbol,
            'manifold': manifold,
            'value_ev': value_ev,
        })

    return {
        'projector': 'ortho-atomic',
        'parameters': parameters,
        'notices': [],
    }


def render_qe_hubbard_card(
    settings,
    species_by_element=None,
):
    """Render a QE 7.4.1 HUBBARD card."""
    if settings is None:
        return ''

    species_by_element = (
        species_by_element
        or {}
    )

    lines = [
        f"! NOTICE: {notice}"
        for notice in settings[
            'notices'
        ]
    ]

    lines.append(
        "HUBBARD "
        f"({settings['projector']})"
    )

    for parameter in settings[
        'parameters'
    ]:
        symbol = parameter[
            'symbol'
        ]

        labels = species_by_element.get(
            symbol,
            [
                symbol,
            ],
        )

        for label in labels:
            lines.append(
                "U "
                f"{label}-{parameter['manifold']} "
                f"{parameter['value_ev']:.12g}"
            )

    return "\n".join(
        lines
    )

def resolve_qe_occupation(occupation):
    """Translate Nanoworks/GPAW-style occupation settings to QE settings."""
    if occupation is None:
        return {
            'occupations': 'fixed',
            'smearing': None,
            'width_ev': None,
        }

    if isinstance(occupation, str):
        name = occupation.strip().lower()
        width = None

    elif isinstance(occupation, dict):
        name = str(
            occupation.get(
                'name',
                'fixed',
            )
        ).strip().lower()

        width = occupation.get(
            'width'
        )

    else:
        raise TypeError(
            "QE occupation settings must be a string, "
            "dictionary, or None."
        )

    fixed_names = {
        'fixed',
    }

    if name in fixed_names:
        return {
            'occupations': 'fixed',
            'smearing': None,
            'width_ev': None,
        }
    
    tetrahedra_names = {
        'tetrahedra': 'tetrahedra',
        'tetrahedra_lin': 'tetrahedra_lin',
        'tetrahedra-lin': 'tetrahedra_lin',
        'tetrahedra_opt': 'tetrahedra_opt',
        'tetrahedra-opt': 'tetrahedra_opt',
    }

    if name in tetrahedra_names:
        return {
            'occupations': tetrahedra_names[name],
            'smearing': None,
            'width_ev': None,
        }

    smearing_aliases = {
        'fermi-dirac': 'fermi-dirac',
        'fermi_dirac': 'fermi-dirac',
        'fd': 'fermi-dirac',

        'gaussian': 'gaussian',
        'gauss': 'gaussian',

        'methfessel-paxton': 'methfessel-paxton',
        'methfessel_paxton': 'methfessel-paxton',
        'mp': 'methfessel-paxton',

        'marzari-vanderbilt': 'marzari-vanderbilt',
        'marzari_vanderbilt': 'marzari-vanderbilt',
        'cold': 'marzari-vanderbilt',
    }

    try:
        smearing = smearing_aliases[name]
    except KeyError:
        raise ValueError(
            f"Unsupported Nanoworks occupation scheme for QE: {name}"
        )

    if width is None:
        raise ValueError(
            f"QE smearing occupation '{name}' requires a width."
        )

    return {
        'occupations': 'smearing',
        'smearing': smearing,
        'width_ev': float(width),
    }

def build_occupation_settings(
    occupations='fixed',
    smearing=None,
    width_ev=None,
):
    """Build QE occupation-related &SYSTEM settings."""
    occupation = str(occupations).strip().lower()

    allowed_occupations = {
        'fixed',
        'smearing',
        'tetrahedra',
        'tetrahedra_lin',
        'tetrahedra_opt',
    }

    if occupation not in allowed_occupations:
        raise ValueError(
            f"Unsupported QE occupation scheme: {occupations}"
        )

    settings = {
        'occupations': occupation,
    }

    if occupation != 'smearing':
        if smearing is not None or width_ev is not None:
            raise ValueError(
                "Smearing type and width can only be used with "
                "occupations='smearing'."
            )

        return settings

    if smearing is None:
        raise ValueError(
            "QE smearing calculations require a smearing type."
        )

    if width_ev is None:
        raise ValueError(
            "QE smearing calculations require a smearing width."
        )

    aliases = {
        'gaussian': 'gaussian',
        'gauss': 'gaussian',

        'methfessel-paxton': 'methfessel-paxton',
        'm-p': 'methfessel-paxton',
        'mp': 'methfessel-paxton',

        'marzari-vanderbilt': 'marzari-vanderbilt',
        'cold': 'marzari-vanderbilt',
        'm-v': 'marzari-vanderbilt',
        'mv': 'marzari-vanderbilt',

        'fermi-dirac': 'fermi-dirac',
        'f-d': 'fermi-dirac',
        'fd': 'fermi-dirac',
    }

    smearing_key = str(smearing).strip().lower()

    try:
        qe_smearing = aliases[smearing_key]
    except KeyError:
        raise ValueError(
            f"Unsupported QE smearing type: {smearing}"
        )

    width_ev = float(width_ev)

    if width_ev <= 0.0:
        raise ValueError(
            "QE smearing width must be greater than zero."
        )

    settings['smearing'] = qe_smearing
    settings['degauss'] = ev_to_rydberg(width_ev)

    return settings

def build_electrons_settings(
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
):
    """Build the QE &ELECTRONS namelist settings."""
    # Bound the charge-history and Davidson workspaces for desktop runs.
    settings = {'mixing_ndim': 4}

    if conv_thr is not None:
        conv_thr = float(conv_thr)

        if conv_thr <= 0.0:
            raise ValueError(
                "QE electronic convergence threshold must be greater than zero."
            )

        settings['conv_thr'] = conv_thr

    if mixing_beta is not None:
        mixing_beta = float(mixing_beta)

        if not 0.0 < mixing_beta <= 1.0:
            raise ValueError(
                "QE mixing_beta must be greater than zero and at most one."
            )

        settings['mixing_beta'] = mixing_beta

    if electron_maxstep is not None:
        electron_maxstep = int(electron_maxstep)

        if electron_maxstep <= 0:
            raise ValueError(
                "QE electron_maxstep must be a positive integer."
            )

        settings['electron_maxstep'] = electron_maxstep

    if diagonalization is not None:
        diagonalization = str(diagonalization).strip().lower()

        allowed = {
            'david',
            'cg',
        }

        if diagonalization not in allowed:
            raise ValueError(
                f"Unsupported QE diagonalization method: {diagonalization}"
            )

        settings['diagonalization'] = diagonalization

    if diagonalization in (None, 'david'):
        settings['diago_david_ndim'] = 2

    return settings

def _qe_cell_axes_are_orthogonal(
    atoms,
    tolerance=1.0e-6,
):
    """Return whether all three cell angles are approximately 90 degrees."""
    angles = atoms.cell.angles()

    return all(
        abs(
            float(angle)
            - 90.0
        ) <= tolerance
        for angle in angles
    )

def resolve_qe_cell_dofree(
    relax_cell,
):
    """Map a Nanoworks strain mask to QE cell_dofree."""
    mask = tuple(
        relax_cell
    )

    if len(mask) != 6:
        raise ValueError(
            "QE Relax_cell must contain exactly six "
            "boolean components."
        )

    if not all(
        isinstance(value, bool)
        for value in mask
    ):
        raise TypeError(
            "QE Relax_cell components must be boolean values."
        )

    mappings = {
        (
            False,
            False,
            False,
            False,
            False,
            False,
        ): None,
        (
            True,
            False,
            False,
            False,
            False,
            False,
        ): 'x',
        (
            False,
            True,
            False,
            False,
            False,
            False,
        ): 'y',
        (
            False,
            False,
            True,
            False,
            False,
            False,
        ): 'z',
        (
            True,
            True,
            False,
            False,
            False,
            False,
        ): 'xy',
        (
            True,
            False,
            True,
            False,
            False,
            False,
        ): 'xz',
        (
            False,
            True,
            True,
            False,
            False,
            False,
        ): 'yz',
        (
            True,
            True,
            True,
            False,
            False,
            False,
        ): 'xyz',
        (
            True,
            True,
            False,
            False,
            False,
            True,
        ): '2Dxy',
        (
            True,
            True,
            True,
            True,
            True,
            True,
        ): 'all',
    }

    try:
        return mappings[
            mask
        ]
    except KeyError:
        raise NotImplementedError(
            "The requested Relax_cell mask cannot be "
            "represented safely by QE cell_dofree."
        )


def resolve_qe_relaxation_settings(
    optimizer,
    max_force,
    max_step,
    relax_cell,
    max_steps=100,
    hydrostatic_pressure=0.0,
    fix_symmetry=False,
    atoms=None,
):
    """Resolve Nanoworks geometry settings to QE namelists."""
    optimizer_key = (
        str(optimizer)
        .strip()
        .lower()
    )

    optimizer_mappings = {
        'default': 'bfgs',
        'quasinewton': 'bfgs',
        'quasi-newton': 'bfgs',
        'lbfgs': 'bfgs',
        'bfgs': 'bfgs',
    }

    try:
        ion_dynamics = optimizer_mappings[
            optimizer_key
        ]
    except KeyError:
        raise NotImplementedError(
            "QE geometry optimization currently supports "
            "default, quasi-newton, and lbfgs only."
        )

    max_force = float(
        max_force
    )

    if max_force <= 0.0:
        raise ValueError(
            "QE geometry force tolerance must be greater than zero."
        )

    max_step = float(
        max_step
    )

    if max_step <= 0.0:
        raise ValueError(
            "QE geometry maximum step must be greater than zero."
        )

    if isinstance(max_steps, bool):
        raise TypeError(
            'QE geometry maximum steps must be a positive integer.'
        )
    normalized_max_steps = int(max_steps)
    if normalized_max_steps != max_steps or normalized_max_steps <= 0:
        raise ValueError(
            'QE geometry maximum steps must be a positive integer.'
        )

    hydrostatic_pressure = float(
        hydrostatic_pressure
    )

    cell_dofree = resolve_qe_cell_dofree(
        relax_cell
    )

    notices = []

    if (
        atoms is not None
        and cell_dofree == 'xyz'
        and not _qe_cell_axes_are_orthogonal(
            atoms
        )
    ):
        cell_dofree = 'all'

        if fix_symmetry:
            notices.append(
                "The normal-strain Relax_cell mask is mapped "
                "to cell_dofree='all' because QE's 'xyz' mode "
                "is unsafe for non-orthogonal cell axes; active "
                "crystal symmetry constrains compatible cell changes."
            )
        else:
            notices.append(
                "The normal-strain Relax_cell mask is mapped "
                "to cell_dofree='all' because QE's 'xyz' mode "
                "is unsafe for non-orthogonal cell axes; this "
                "also enables shear degrees of freedom."
            )

    if (
        cell_dofree is None
        and hydrostatic_pressure != 0.0
    ):
        raise ValueError(
            "QE hydrostatic pressure requires cell relaxation."
        )

    trust_radius_max = (
        max_step
        / Bohr
    )

    settings = {
        'calculation': (
            'vc-relax'
            if cell_dofree is not None
            else 'relax'
        ),
        'notices': notices,
        'control': {
            'forc_conv_thr': ev_to_rydberg(
                max_force
                * Bohr
            ),
            'nstep': normalized_max_steps,
        },
        'system': {
            'nosym': not bool(
                fix_symmetry
            ),
        },
        'ions': {
            'ion_dynamics': ion_dynamics,
            'trust_radius_max': trust_radius_max,
            'trust_radius_ini': min(
                0.5,
                trust_radius_max,
            ),
        },
        'cell': None,
    }

    if cell_dofree is not None:
        settings['cell'] = {
            'cell_dynamics': 'bfgs',
            'cell_dofree': cell_dofree,
            'press': (
                hydrostatic_pressure
                * 10.0
            ),
        }

    return settings

def format_qe_value(value):
    """Format a Python value for a QE namelist."""
    if isinstance(value, bool):
        return '.true.' if value else '.false.'

    if isinstance(value, str):
        escaped = value.replace("'", "''")
        return f"'{escaped}'"

    if isinstance(value, int):
        return str(value)

    if isinstance(value, float):
        return f"{value:.12g}"

    raise TypeError(
        f"Unsupported QE namelist value type: {type(value).__name__}"
    )

def render_namelist(name, settings):
    """Render one QE namelist."""
    lines = [f"&{str(name).upper()}"]

    for key, value in settings.items():
        lines.append(
            f"  {key} = {format_qe_value(value)},"
        )

    lines.append("/")

    return "\n".join(lines)


def resolve_qe_phonon_qpoint_grid(supercell):
    """Map a diagonal phonon supercell to a QE DFPT q-point grid."""
    if isinstance(supercell, (str, bytes)):
        raise TypeError(
            "Phonon_supercell must be a three-value sequence or "
            "a 3x3 diagonal matrix."
        )

    try:
        outer = tuple(supercell)
    except TypeError as exc:
        raise TypeError(
            "Phonon_supercell must be a three-value sequence or "
            "a 3x3 diagonal matrix."
        ) from exc

    if len(outer) != 3:
        raise ValueError(
            "Phonon_supercell must contain exactly three values "
            "or three matrix rows."
        )

    scalar_input = all(
        not hasattr(value, '__iter__')
        or isinstance(value, (str, bytes))
        for value in outer
    )

    if scalar_input:
        diagonal = outer
    else:
        rows = []

        for row in outer:
            if isinstance(row, (str, bytes)):
                raise TypeError(
                    "Phonon_supercell matrix rows must contain "
                    "three integers."
                )

            try:
                row = tuple(row)
            except TypeError as exc:
                raise TypeError(
                    "Phonon_supercell must not mix scalar values "
                    "and matrix rows."
                ) from exc

            if len(row) != 3:
                raise ValueError(
                    "Phonon_supercell matrix must have shape 3x3."
                )

            rows.append(row)

        for row_index, row in enumerate(rows):
            for column_index, value in enumerate(row):
                if isinstance(value, bool):
                    raise TypeError(
                        "Phonon_supercell matrix values must be integers."
                    )

                try:
                    integer_value = operator.index(value)
                except TypeError as exc:
                    raise TypeError(
                        "Phonon_supercell matrix values must be integers."
                    ) from exc

                if (
                    row_index != column_index
                    and integer_value != 0
                ):
                    raise ValueError(
                        "Native QE phonons currently require a diagonal "
                        "Phonon_supercell matrix; non-diagonal matrices "
                        "cannot be mapped safely to nq1, nq2, nq3."
                    )

        diagonal = tuple(
            rows[index][index]
            for index in range(3)
        )

    if any(isinstance(value, bool) for value in diagonal):
        raise TypeError(
            "Phonon_supercell diagonal values must be integers."
        )

    try:
        grid = tuple(
            operator.index(value)
            for value in diagonal
        )
    except TypeError as exc:
        raise TypeError(
            "Phonon_supercell diagonal values must be integers."
        ) from exc

    if any(value <= 0 for value in grid):
        raise ValueError(
            "Phonon_supercell diagonal values must be positive integers."
        )

    return grid


def build_ph_settings(
    prefix,
    outdir,
    fildyn,
    qpoint_grid,
    tr2_ph=1.0e-12,
):
    """Build the QE ph.x &INPUTPH namelist settings."""
    for name, value in (
        ('prefix', prefix),
        ('outdir', outdir),
        ('fildyn', fildyn),
    ):
        if value is None or not str(value).strip():
            raise ValueError(
                f"QE phonon {name} must not be empty."
            )

    prefix = str(prefix).strip()
    outdir = str(outdir).strip()
    fildyn = str(fildyn).strip()

    try:
        qpoint_grid = tuple(qpoint_grid)
    except TypeError as exc:
        raise TypeError(
            "QE phonon q-point grid must be an iterable "
            "of three positive integers."
        ) from exc

    if len(qpoint_grid) != 3:
        raise ValueError(
            "QE phonon q-point grid must contain exactly 3 values."
        )

    if any(isinstance(value, bool) for value in qpoint_grid):
        raise TypeError(
            "QE phonon q-point grid values must be integers."
        )

    try:
        qpoint_grid = tuple(
            operator.index(value)
            for value in qpoint_grid
        )
    except TypeError as exc:
        raise TypeError(
            "QE phonon q-point grid values must be integers."
        ) from exc

    if any(value <= 0 for value in qpoint_grid):
        raise ValueError(
            "QE phonon q-point grid values must be positive integers."
        )

    try:
        tr2_ph = float(tr2_ph)
    except (TypeError, ValueError) as exc:
        raise TypeError(
            "QE phonon convergence threshold must be a real number."
        ) from exc

    if not math.isfinite(tr2_ph) or tr2_ph <= 0.0:
        raise ValueError(
            "QE phonon convergence threshold must be a positive "
            "finite value."
        )

    nq1, nq2, nq3 = qpoint_grid

    return {
        'prefix': prefix,
        'outdir': outdir,
        'fildyn': fildyn,
        'tr2_ph': tr2_ph,
        'ldisp': True,
        'nq1': nq1,
        'nq2': nq2,
        'nq3': nq3,
    }


def render_ph_input(
    prefix,
    outdir,
    fildyn,
    qpoint_grid,
    tr2_ph=1.0e-12,
    title='Nanoworks native QE phonon calculation',
):
    """Render a complete QE ph.x input for a regular q-point grid."""
    if title is None:
        raise ValueError(
            "QE phonon title must be one non-empty line."
        )

    title = str(title).strip()

    if not title or '\n' in title or '\r' in title:
        raise ValueError(
            "QE phonon title must be one non-empty line."
        )

    settings = build_ph_settings(
        prefix=prefix,
        outdir=outdir,
        fildyn=fildyn,
        qpoint_grid=qpoint_grid,
        tr2_ph=tr2_ph,
    )

    return "\n".join([
        title,
        render_namelist(
            'INPUTPH',
            settings,
        ),
        '',
    ])


def build_q2r_settings(
    fildyn,
    flfrc,
    zasr='no',
):
    """Build the QE q2r.x &INPUT namelist settings."""
    for name, value in (
        ('fildyn', fildyn),
        ('flfrc', flfrc),
    ):
        if value is None or not str(value).strip():
            raise ValueError(
                f"QE q2r {name} must not be empty."
            )

    fildyn = str(fildyn).strip()
    flfrc = str(flfrc).strip()

    if zasr is None:
        raise ValueError(
            "QE q2r zasr must not be empty."
        )

    zasr = str(zasr).strip().lower()

    allowed_zasr = {
        'no',
        'simple',
        'crystal',
        'one-dim',
        'zero-dim',
    }

    if zasr not in allowed_zasr:
        raise ValueError(
            "Unsupported QE q2r zasr setting: "
            f"{zasr!r}. Supported values are: "
            + ", ".join(sorted(allowed_zasr))
            + "."
        )

    return {
        'fildyn': fildyn,
        'flfrc': flfrc,
        'zasr': zasr,
    }


def render_q2r_input(
    fildyn,
    flfrc,
    zasr='no',
):
    """Render a complete QE q2r.x input."""
    settings = build_q2r_settings(
        fildyn=fildyn,
        flfrc=flfrc,
        zasr=zasr,
    )

    return (
        render_namelist(
            'INPUT',
            settings,
        )
        + '\n'
    )


def build_matdyn_band_settings(
    flfrc,
    flfrq,
    acoustic_sum_rule=True,
):
    """Build QE matdyn.x settings for a phonon band path."""
    for name, value in (
        ('flfrc', flfrc),
        ('flfrq', flfrq),
    ):
        if value is None or not str(value).strip():
            raise ValueError(
                f"QE matdyn {name} must not be empty."
            )

    if not isinstance(acoustic_sum_rule, bool):
        raise TypeError(
            "QE matdyn acoustic sum rule setting must be boolean."
        )

    return {
        'flfrc': str(flfrc).strip(),
        'asr': (
            'crystal'
            if acoustic_sum_rule
            else 'no'
        ),
        'dos': False,
        'flfrq': str(flfrq).strip(),
        'q_in_band_form': False,
        'q_in_cryst_coord': True,
    }


def render_matdyn_qpoints(band_path):
    """Render explicit crystalline q-points for matdyn.x."""
    if not isinstance(band_path, dict):
        raise TypeError(
            "QE matdyn band path must be a mapping."
        )

    option = str(
        band_path.get('option', '')
    ).strip().lower()

    if option != 'crystal':
        raise ValueError(
            "QE matdyn band path must use crystal coordinates."
        )

    qpoints = list(
        band_path.get('kpoints', [])
    )

    if not qpoints:
        raise ValueError(
            "QE matdyn band path does not contain any q-points."
        )

    declared_npoints = band_path.get('npoints')

    if (
        declared_npoints is not None
        and int(declared_npoints) != len(qpoints)
    ):
        raise ValueError(
            "QE matdyn band path point count does not match "
            "its metadata."
        )

    lines = [
        str(len(qpoints)),
    ]

    for qpoint in qpoints:
        if len(qpoint) != 3:
            raise ValueError(
                "Each QE matdyn q-point must contain exactly "
                "3 coordinates."
            )

        try:
            x, y, z = (
                float(value)
                for value in qpoint
            )
        except (TypeError, ValueError) as exc:
            raise TypeError(
                "QE matdyn q-point coordinates must be real numbers."
            ) from exc

        if not all(
            math.isfinite(value)
            for value in (x, y, z)
        ):
            raise ValueError(
                "QE matdyn q-point coordinates must be finite."
            )

        lines.append(
            f"{x:.12f} {y:.12f} {z:.12f}"
        )

    return "\n".join(lines)


def render_matdyn_band_input(
    flfrc,
    flfrq,
    band_path,
    acoustic_sum_rule=True,
):
    """Render a QE matdyn.x input for phonon dispersion."""
    settings = build_matdyn_band_settings(
        flfrc=flfrc,
        flfrq=flfrq,
        acoustic_sum_rule=acoustic_sum_rule,
    )

    qpoint_card = render_matdyn_qpoints(
        band_path
    )

    return "\n".join([
        render_namelist(
            'INPUT',
            settings,
        ),
        qpoint_card,
        '',
    ])


def build_matdyn_dos_settings(
    flfrc,
    fldos,
    qpoint_grid,
    acoustic_sum_rule=True,
):
    """Build QE matdyn.x settings for phonon DOS."""
    for name, value in (
        ('flfrc', flfrc),
        ('fldos', fldos),
    ):
        if value is None or not str(value).strip():
            raise ValueError(
                f"QE matdyn {name} must not be empty."
            )

    if not isinstance(acoustic_sum_rule, bool):
        raise TypeError(
            "QE matdyn acoustic sum rule setting must be boolean."
        )

    try:
        qpoint_grid = tuple(qpoint_grid)
    except TypeError as exc:
        raise TypeError(
            "QE matdyn DOS q-point grid must be an iterable "
            "of three positive integers."
        ) from exc

    if len(qpoint_grid) != 3:
        raise ValueError(
            "QE matdyn DOS q-point grid must contain exactly "
            "3 values."
        )

    if any(isinstance(value, bool) for value in qpoint_grid):
        raise TypeError(
            "QE matdyn DOS q-point grid values must be integers."
        )

    try:
        qpoint_grid = tuple(
            operator.index(value)
            for value in qpoint_grid
        )
    except TypeError as exc:
        raise TypeError(
            "QE matdyn DOS q-point grid values must be integers."
        ) from exc

    if any(value <= 0 for value in qpoint_grid):
        raise ValueError(
            "QE matdyn DOS q-point grid values must be positive "
            "integers."
        )

    nk1, nk2, nk3 = qpoint_grid

    return {
        'flfrc': str(flfrc).strip(),
        'asr': (
            'crystal'
            if acoustic_sum_rule
            else 'no'
        ),
        'dos': True,
        'nk1': nk1,
        'nk2': nk2,
        'nk3': nk3,
        'fldos': str(fldos).strip(),
    }


def render_matdyn_dos_input(
    flfrc,
    fldos,
    qpoint_grid,
    acoustic_sum_rule=True,
):
    """Render a QE matdyn.x input for phonon DOS."""
    settings = build_matdyn_dos_settings(
        flfrc=flfrc,
        fldos=fldos,
        qpoint_grid=qpoint_grid,
        acoustic_sum_rule=acoustic_sum_rule,
    )

    return (
        render_namelist(
            'INPUT',
            settings,
        )
        + '\n'
    )

def render_pw_input(
    calculation,
    atoms,
    pseudopotentials,
    cutoff_ev,
    kpoint_size,
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupations='fixed',
    smearing=None,
    width_ev=None,
    prefix='nanoworks',
    pseudo_dir=None,
    outdir=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    nosym=False,
    band_path=None,
    exx_additional_kpoints=None,
    relaxation_settings=None,
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
    calculate_stress=False,
    calculate_forces=False,
    noinv=False,
):
    """Render a complete QE pw.x input."""

    calculation = str(
        calculation
    ).strip().lower()

    allowed_calculations = {
        'scf',
        'nscf',
        'bands',
        'relax',
        'vc-relax',
    }

    if calculation not in allowed_calculations:
        raise ValueError(
            f"Unsupported QE pw.x calculation type: {calculation}"
        )

    xc_settings = resolve_qe_xc_settings(
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
    )

    if (
        xc_settings['hybrid']
        and calculation in {
            'nscf',
            'bands',
        }
    ):
        raise NotImplementedError(
            "QE does not support separate NSCF or bands "
            "calculations with hybrid functionals."
        )

    exx_additional_card = None
    exx_qpoint_grid = None

    if exx_kpoint_density is not None:
        if not xc_settings['hybrid']:
            raise ValueError(
                "EXX_kpoint_density requires a QE hybrid functional."
            )
        exx_qpoint_grid = resolve_qe_exx_qpoint_grid(
            atoms,
            exx_kpoint_density,
        )

    if exx_additional_kpoints is not None:
        if calculation != 'scf':
            raise ValueError(
                "QE EXX additional k-points can only be used "
                "with calculation='scf'."
            )

        if not xc_settings['hybrid']:
            raise ValueError(
                "QE EXX additional k-points require a hybrid "
                "functional."
            )

        exx_additional_card = (
            render_qe_exx_additional_kpoints(
                exx_additional_kpoints
            )
        )
        additional_qpoint_grid = (
            exx_additional_kpoints.get(
                'qpoint_grid'
            )
        )
        if (
            exx_qpoint_grid is not None
            and tuple(additional_qpoint_grid) != exx_qpoint_grid
        ):
            raise ValueError(
                "QE hybrid helper k-points must use the resolved "
                "EXX_kpoint_density q-grid."
            )
        exx_qpoint_grid = additional_qpoint_grid

    relaxation_calculations = {
        'relax',
        'vc-relax',
    }

    if calculation in relaxation_calculations:
        if relaxation_settings is None:
            raise ValueError(
                f"QE {calculation} calculation requires "
                "relaxation settings."
            )

        resolved_calculation = str(
            relaxation_settings.get(
                'calculation',
                '',
            )
        ).strip().lower()

        if resolved_calculation != calculation:
            raise ValueError(
                "QE relaxation calculation type does not match "
                "the resolved relaxation settings."
            )

    elif relaxation_settings is not None:
        raise ValueError(
            "QE relaxation settings can only be used with "
            "calculation='relax' or calculation='vc-relax'."
        )

    if spinpol:
        if magnetic_moments is None:
            raise ValueError(
                "QE spin-polarized input requires "
                "initial magnetic moments."
            )

        magnetic_model = (
            build_qe_magnetic_species(
                atoms=atoms,
                pseudopotentials=pseudopotentials,
                pseudo_dir=pseudo_dir,
                magnetic_moments=magnetic_moments,
            )
        )

        species = magnetic_model[
            'species'
        ]

        positions = magnetic_model[
            'positions'
        ]

        starting_magnetizations = (
            magnetic_model[
                'starting_magnetizations'
            ]
        )

    else:
        if magnetic_moments is not None:
            raise ValueError(
                "QE initial magnetic moments require "
                "spinpol=True."
            )

        species = build_atomic_species(
            atoms,
            pseudopotentials,
        )

        positions = build_atomic_positions(
            atoms
        )

        starting_magnetizations = {}

    species_by_element = {}

    for element, position in zip(
        atoms.get_chemical_symbols(),
        positions['positions'],
    ):
        species_label = position[0]

        labels = species_by_element.setdefault(
            element,
            [],
        )

        if species_label not in labels:
            labels.append(
                species_label
            )

    hubbard_settings = resolve_qe_hubbard(
        hubbard_u=hubbard_u,
        pseudopotentials=pseudopotentials,
        pseudo_dir=pseudo_dir,
    )

    hubbard_card = render_qe_hubbard_card(
        hubbard_settings,
        species_by_element=species_by_element,
    )

    control = build_control_settings(
        calculation=calculation,
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=outdir,
        calculate_stress=calculate_stress,
        calculate_forces=calculate_forces,
    )

    cutoff_settings = resolve_qe_cutoff_settings(
        cutoff_ev,
        {symbol: pseudopotentials[symbol] for symbol in
         set(atoms.get_chemical_symbols())},
        pseudo_dir=pseudo_dir,
        density_cutoff_ratio=density_cutoff_ratio,
    )
    for notice in cutoff_settings['notices']:
        warnings.warn(notice, UserWarning, stacklevel=2)

    system = build_system_settings(
        cutoff_ev=cutoff_ev,
        nat=len(atoms),
        ntyp=len(species),
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        exx_qpoint_grid=exx_qpoint_grid,
        density_cutoff_ratio=cutoff_settings['density_ratio'],
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
    )
    
    system.update(
        starting_magnetizations
    )
    
    system.update(
        build_occupation_settings(
            occupations=occupations,
            smearing=smearing,
            width_ev=width_ev,
        )
    )

    if nosym:
        system['nosym'] = True
    if noinv:
        system['noinv'] = True

    electrons = build_electrons_settings(
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
    )

    ions = None
    cell_dynamics = None

    if relaxation_settings is not None:
        control.update(
            relaxation_settings['control']
        )

        system.update(
            relaxation_settings['system']
        )

        ions = relaxation_settings['ions']
        cell_dynamics = relaxation_settings['cell']

        if (
            calculation == 'relax'
            and cell_dynamics is not None
        ):
            raise ValueError(
                "QE atomic relaxation cannot contain CELL settings."
            )

        if (
            calculation == 'vc-relax'
            and cell_dynamics is None
        ):
            raise ValueError(
                "QE variable-cell relaxation requires CELL settings."
            )

    cell = build_cell_parameters(atoms)

    if calculation == 'bands':
        if band_path is None:
            raise ValueError(
                "QE bands calculation requires an explicit band path."
            )

        kpoint_card = render_band_kpoints(
            band_path
        )

    else:
        if band_path is not None:
            raise ValueError(
                "QE band paths can only be used with "
                "calculation='bands'."
            )

        kpoints = build_kpoint_settings(
            kpoint_size,
            gamma=gamma,
        )

        nk1, nk2, nk3 = kpoints['size']
        sk1, sk2, sk3 = kpoints['shift']

        kpoint_card = "\n".join([
            f"K_POINTS {kpoints['option']}",
            f"{nk1} {nk2} {nk3} {sk1} {sk2} {sk3}",
        ])

    lines = [
        render_namelist('CONTROL', control),
        render_namelist('SYSTEM', system),
        render_namelist('ELECTRONS', electrons),
        f'! Nanoworks cutoffs (eV): wavefunction={cutoff_settings["wavefunction_ev"]:g}, '
        f'density={cutoff_settings["density_ev"]:g}, '
        f'ratio={cutoff_settings["density_ratio"]:g} ({cutoff_settings["source"]})',
    ]
    lines.extend(f'! CUTOFF WARNING: {notice}' for notice in cutoff_settings['notices'])

    if ions is not None:
        lines.append(
            render_namelist(
                'IONS',
                ions,
            )
        )

    if cell_dynamics is not None:
        lines.append(
            render_namelist(
                'CELL',
                cell_dynamics,
            )
        )

    if relaxation_settings is not None:
        for notice in relaxation_settings.get(
            'notices',
            [],
        ):
            lines.append(
                f"! NOTICE: {notice}"
            )

    lines.extend([
        '',
        'ATOMIC_SPECIES',
    ])

    for symbol, mass, pseudo in species:
        lines.append(
            f"{symbol} {mass:.8f} {pseudo}"
        )

    lines.extend([
        '',
        f"ATOMIC_POSITIONS {positions['option']}",
    ])

    for symbol, x, y, z in positions['positions']:
        lines.append(
            f"{symbol} {x:.12f} {y:.12f} {z:.12f}"
        )

    lines.extend([
        '',
        kpoint_card,
    ])

    if exx_additional_card is not None:
        lines.extend([
            '',
            exx_additional_card,
        ])

    lines.extend([
        '',
        f"CELL_PARAMETERS {cell['option']}",
    ])

    for x, y, z in cell['vectors']:
        lines.append(
            f"{x:.12f} {y:.12f} {z:.12f}"
        )

    if hubbard_card:
        lines.extend([
            '',
            hubbard_card,
        ])

    return "\n".join(lines) + "\n"

def render_scf_input(
    atoms,
    pseudopotentials,
    cutoff_ev,
    kpoint_size,
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupations='fixed',
    smearing=None,
    width_ev=None,
    prefix='nanoworks',
    pseudo_dir=None,
    outdir=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    exx_additional_kpoints=None,
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
    calculate_stress=False,
    calculate_forces=False,
):
    """Render a complete QE pw.x SCF input."""
    return render_pw_input(
        calculation='scf',
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        calculate_stress=calculate_stress,
        calculate_forces=calculate_forces,
        kpoint_size=kpoint_size,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        exx_additional_kpoints=exx_additional_kpoints,
        occupations=occupations,
        smearing=smearing,
        width_ev=width_ev,
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=outdir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
    )

def render_nscf_input(
    atoms,
    pseudopotentials,
    cutoff_ev,
    kpoint_size,
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupations='fixed',
    smearing=None,
    width_ev=None,
    prefix='nanoworks',
    pseudo_dir=None,
    outdir=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    nosym=False,
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
    noinv=False,
):
    """Render a complete QE pw.x NSCF input."""
    return render_pw_input(
        calculation='nscf',
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_size=kpoint_size,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupations,
        smearing=smearing,
        width_ev=width_ev,
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=outdir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
        nosym=nosym,
        noinv=noinv,
    )

def render_relax_input(
    atoms,
    pseudopotentials,
    cutoff_ev,
    kpoint_size,
    optimizer,
    max_force,
    max_step,
    relax_cell,
    max_steps=100,
    hydrostatic_pressure=0.0,
    fix_symmetry=False,
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupations='fixed',
    smearing=None,
    width_ev=None,
    prefix='nanoworks',
    pseudo_dir=None,
    outdir=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Render a complete QE pw.x relaxation input."""
    relaxation_settings = resolve_qe_relaxation_settings(
        optimizer=optimizer,
        max_force=max_force,
        max_step=max_step,
        relax_cell=relax_cell,
        max_steps=max_steps,
        hydrostatic_pressure=hydrostatic_pressure,
        fix_symmetry=fix_symmetry,
        atoms=atoms,
    )

    return render_pw_input(
        calculation=relaxation_settings['calculation'],
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_size=kpoint_size,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupations,
        smearing=smearing,
        width_ev=width_ev,
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=outdir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
        relaxation_settings=relaxation_settings,
    )

def render_bands_input(
    atoms,
    pseudopotentials,
    cutoff_ev,
    band_path,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupations='fixed',
    smearing=None,
    width_ev=None,
    prefix='nanoworks',
    pseudo_dir=None,
    outdir=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Render a complete QE pw.x bands input."""
    return render_pw_input(
        calculation='bands',
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_size=None,
        gamma=False,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupations,
        smearing=smearing,
        width_ev=width_ev,
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=outdir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
        band_path=band_path,
    )

def render_bands_postprocess_input(
    prefix='nanoworks',
    outdir=None,
    filband='nanoworks.bands',
    lsym=False,
):
    """Render a complete Quantum ESPRESSO bands.x input."""
    if filband is None or not str(filband).strip():
        raise ValueError(
            "QE bands.x output file must not be empty."
        )

    settings = {
        'prefix': str(prefix),
        'filband': str(filband),
        'lsym': bool(lsym),
    }

    if outdir is not None:
        settings['outdir'] = str(outdir)

    return (
        render_namelist(
            'BANDS',
            settings,
        )
        + '\n'
    )

def render_dos_input(
    prefix='nanoworks',
    outdir=None,
    fildos='nanoworks.dos',
    bz_sum=None,
    emin=None,
    emax=None,
    delta_e=None,
    degauss=None,
    ngauss=None,
):
    """Render a complete Quantum ESPRESSO dos.x input."""
    settings = {
        'prefix': str(prefix),
    }

    if outdir is not None:
        settings['outdir'] = str(outdir)

    if bz_sum is not None:
        bz_sum = str(
            bz_sum
        ).strip().lower()

        allowed_bz_sum = {
            'smearing',
            'tetrahedra',
            'tetrahedra_lin',
            'tetrahedra_opt',
        }

        if bz_sum not in allowed_bz_sum:
            raise ValueError(
                f"Unsupported QE DOS BZ summation method: {bz_sum}"
            )

        settings['bz_sum'] = bz_sum

    if emin is not None:
        settings['Emin'] = float(
            emin
        )

    if emax is not None:
        settings['Emax'] = float(
            emax
        )

    if (
        emin is not None
        and emax is not None
        and float(emax) <= float(emin)
    ):
        raise ValueError(
            "QE DOS Emax must be greater than Emin."
        )

    if delta_e is not None:
        delta_e = float(
            delta_e
        )

        if delta_e <= 0.0:
            raise ValueError(
                "QE DOS energy step must be greater than zero."
            )

        settings['DeltaE'] = delta_e

    if degauss is not None:
        degauss = float(
            degauss
        )

        if degauss <= 0.0:
            raise ValueError(
                "QE DOS degauss must be greater than zero."
            )

        settings['degauss'] = degauss

    if ngauss is not None:
        settings['ngauss'] = int(
            ngauss
        )

    settings['fildos'] = str(
        fildos
    )

    return (
        render_namelist(
            'DOS',
            settings,
        )
        + '\n'
    )

def render_epsilon_input(
    prefix='nanoworks',
    outdir=None,
    calculation='eps',
    smeartype='gauss',
    intersmear=0.136,
    intrasmear=0.0,
    wmin=0.0,
    wmax=30.0,
    nw=600,
    nbndmin=None,
    nbndmax=None,
    shift=0.0,
):
    """Render a complete Quantum ESPRESSO epsilon.x input."""
    calculation = str(
        calculation
    ).strip().lower()

    allowed_calculations = {
        'eps',
        'jdos',
        'offdiag',
    }

    if calculation not in allowed_calculations:
        raise ValueError(
            "Unsupported QE epsilon.x calculation: "
            f"{calculation}"
        )

    smeartype = str(
        smeartype
    ).strip().lower()

    if smeartype not in {
        'gauss',
        'lorentz',
    }:
        raise ValueError(
            "QE epsilon.x smeartype must be gauss or lorentz."
        )

    intersmear = float(
        intersmear
    )
    intrasmear = float(
        intrasmear
    )
    wmin = float(
        wmin
    )
    wmax = float(
        wmax
    )
    nw = int(
        nw
    )
    shift = float(
        shift
    )

    if intersmear <= 0.0:
        raise ValueError(
            "QE epsilon.x intersmear must be greater than zero."
        )

    if intrasmear < 0.0:
        raise ValueError(
            "QE epsilon.x intrasmear must not be negative."
        )

    if wmax <= wmin:
        raise ValueError(
            "QE epsilon.x wmax must be greater than wmin."
        )

    if nw < 2:
        raise ValueError(
            "QE epsilon.x frequency grid requires at least two points."
        )

    energy_settings = {
        'smeartype': smeartype,
        'intersmear': intersmear,
        'intrasmear': intrasmear,
        'wmax': wmax,
        'wmin': wmin,
        'nw': nw,
        'shift': shift,
    }

    if nbndmin is not None:
        nbndmin = int(
            nbndmin
        )

        if nbndmin < 1:
            raise ValueError(
                "QE epsilon.x nbndmin must be at least one."
            )

        energy_settings['nbndmin'] = nbndmin

    if nbndmax is not None:
        nbndmax = int(
            nbndmax
        )

        if nbndmax < 1:
            raise ValueError(
                "QE epsilon.x nbndmax must be at least one."
            )

        energy_settings['nbndmax'] = nbndmax

    if (
        nbndmin is not None
        and nbndmax is not None
        and nbndmax < nbndmin
    ):
        raise ValueError(
            "QE epsilon.x nbndmax must not be smaller than nbndmin."
        )

    input_settings = {
        'prefix': str(prefix),
        'calculation': calculation,
    }

    if outdir is not None:
        input_settings['outdir'] = str(outdir)

    return (
        render_namelist(
            'INPUTPP',
            input_settings,
        )
        + '\n'
        + render_namelist(
            'ENERGY_GRID',
            energy_settings,
        )
        + '\n'
    )

def render_projwfc_input(
    prefix='nanoworks',
    outdir=None,
    filpdos='nanoworks',
    filproj=None,
    emin=None,
    emax=None,
    delta_e=None,
    degauss=None,
    ngauss=None,
    lsym=True,
    diag_basis=False,
):
    """Render a complete Quantum ESPRESSO projwfc.x input."""
    settings = {
        'prefix': str(prefix),
    }

    if outdir is not None:
        settings['outdir'] = str(outdir)

    if emin is not None:
        settings['Emin'] = float(
            emin
        )

    if emax is not None:
        settings['Emax'] = float(
            emax
        )

    if (
        emin is not None
        and emax is not None
        and float(emax) <= float(emin)
    ):
        raise ValueError(
            "QE PDOS Emax must be greater than Emin."
        )

    if delta_e is not None:
        delta_e = float(
            delta_e
        )

        if delta_e <= 0.0:
            raise ValueError(
                "QE PDOS energy step must be greater than zero."
            )

        settings['DeltaE'] = delta_e

    if degauss is not None:
        degauss = float(
            degauss
        )

        if degauss <= 0.0:
            raise ValueError(
                "QE PDOS degauss must be greater than zero."
            )

        settings['degauss'] = degauss

    if ngauss is not None:
        settings['ngauss'] = int(
            ngauss
        )

    settings['lsym'] = bool(
        lsym
    )

    settings['diag_basis'] = bool(
        diag_basis
    )

    settings['filpdos'] = str(
        filpdos
    )

    if filproj is not None:
        settings['filproj'] = str(
            filproj
        )

    return (
        render_namelist(
            'PROJWFC',
            settings,
        )
        + '\n'
    )

def render_pp_input(
    prefix='nanoworks',
    outdir=None,
    filplot='nanoworks.pp',
    fileout='nanoworks.cube',
    plot_num=0,
    spin_component=None,
):
    """Render a QE pp.x input for three-dimensional density data."""
    plot_num = int(
        plot_num
    )

    if plot_num not in {
        0,
        6,
    }:
        raise ValueError(
            "Unsupported QE density plot number: "
            f"{plot_num}"
        )

    input_settings = {
        'prefix': str(prefix),
        'filplot': str(filplot),
        'plot_num': plot_num,
    }

    if outdir is not None:
        input_settings[
            'outdir'
        ] = str(
            outdir
        )

    if spin_component is not None:
        if plot_num != 0:
            raise ValueError(
                "QE spin_component is supported only "
                "for total charge-density output."
            )

        spin_component = int(
            spin_component
        )

        if spin_component not in {
            0,
            1,
            2,
        }:
            raise ValueError(
                "QE charge-density spin_component "
                "must be 0, 1, or 2."
            )

        input_settings[
            'spin_component'
        ] = spin_component

    plot_settings = {
        'nfile': 1,
        'filepp(1)': str(
            filplot
        ),
        'weight(1)': 1.0,
        'iflag': 3,
        'output_format': 6,
        'fileout': str(
            fileout
        ),
    }

    return (
        render_namelist(
            'INPUTPP',
            input_settings,
        )
        + '\n'
        + render_namelist(
            'PLOT',
            plot_settings,
        )
        + '\n'
    )

def build_qe_launcher(
    parallel_cores=1,
):
    """Build the MPI launcher for a Quantum ESPRESSO calculation."""
    parallel_cores = int(
        parallel_cores
    )

    if parallel_cores <= 0:
        raise ValueError(
            "QE parallel core count must be a positive integer."
        )

    if parallel_cores == 1:
        return None

    mpi_exe = (
        shutil.which('mpiexec')
        or shutil.which('mpirun')
        or shutil.which('srun')
    )

    if mpi_exe is None:
        raise FileNotFoundError(
            "mpiexec, mpirun, or srun was not found "
            "for QE parallel execution."
        )

    if 'srun' in Path(mpi_exe).name:
        flag = '-n'
    else:
        flag = '-np'

    return [
        mpi_exe,
        flag,
        str(parallel_cores),
    ]

def has_qe_state(
    state_dir,
    prefix='nanoworks',
):
    """Return True when a usable QE saved state is present."""
    state_dir = Path(
        state_dir
    )

    save_dir = (
        state_dir
        / f'{prefix}.save'
    )

    if not save_dir.is_dir():
        return False

    schema_file = (
        save_dir
        / 'data-file-schema.xml'
    )

    if not schema_file.is_file():
        return False

    return True


def _read_qe_state_version(state_dir, prefix='nanoworks'):
    """Read the PWSCF producer version, if available, without running QE."""
    schema = Path(state_dir) / f'{prefix}.save' / 'data-file-schema.xml'
    try:
        root = ET.parse(schema).getroot()
    except (OSError, ET.ParseError):
        # This is optional provenance, not a replacement for state validation.
        return None
    for info in root:
        if info.tag.rsplit('}', 1)[-1] != 'general_info':
            continue
        for creator in info:
            if creator.tag.rsplit('}', 1)[-1] != 'creator':
                continue
            if creator.get('NAME', '').strip().upper() != 'PWSCF':
                continue
            version = creator.get('VERSION', '').strip()
            if re.fullmatch(r'\d+\.\d+(?:\.\d+)?', version):
                return tuple(map(int, version.split('.')))
    return None


def _record_qe_state_version(metadata, state_version, output):
    """Report mixed producer/consumer versions without assuming incompatibility."""
    metadata['state_qe_version'] = state_version
    program_version = metadata.get('qe_version')
    if state_version is None or program_version is None:
        return
    # A missing patch component is equivalent to zero, not a different build.
    if tuple(state_version) + (0,) * (3 - len(state_version)) != (
        tuple(program_version) + (0,) * (3 - len(program_version))
    ):
        producer = '.'.join(map(str, state_version))
        consumer = '.'.join(map(str, program_version))
        warnings.warn(
            f"QE saved state was produced by PWSCF {producer}, but "
            f"{metadata['program']} reports QE {consumer}. "
            "Use matching QE executables or regenerate the saved state; "
            f"mixed-version compatibility is not established. See '{output}'.",
            RuntimeWarning,
            stacklevel=2,
        )


def resolve_qe_stage_nbands(nbands=None, state_dir=None, prefix='nanoworks',
                            ground_nbands=None):
    """Reuse a saved ground-state band count unless a stage count is explicit.

    Only output metadata describe the bands actually computed. Input nbnd
    can be absent or differ from the final allocation. Without output band
    metadata, retain an explicit planned ground count or QE's native default.
    """
    if nbands is not None:
        return nbands
    if state_dir is not None:
        schema = Path(state_dir) / f'{prefix}.save' / 'data-file-schema.xml'
        if schema.is_file():
            try:
                root = ET.parse(schema).getroot()
            except ET.ParseError as exc:
                raise ValueError(f'QE state schema is not valid XML: {schema}') from exc
            counts = []
            for output in root.iter():
                if str(output.tag).rsplit('}', 1)[-1] != 'output':
                    continue
                for element in output.iter():
                    if str(element.tag).rsplit('}', 1)[-1] not in ('nbnd', 'nbnd_up', 'nbnd_dw'):
                        continue
                    text = (element.text or '').strip()
                    if not text.isdigit() or int(text) < 1:
                        raise ValueError(f'QE saved band count must be a positive integer: {schema}')
                    counts.append(int(text))
            if counts:
                return max(counts)
    return ground_nbands


def read_qe_state_spin_settings(
    state_dir,
    prefix='nanoworks',
):
    """Read noncollinear and spin-orbit flags from a QE saved state."""
    schema_file = (
        Path(state_dir)
        / f'{prefix}.save'
        / 'data-file-schema.xml'
    )

    if not schema_file.is_file():
        raise FileNotFoundError(
            f"QE state schema file was not found: {schema_file}"
        )

    try:
        root = ET.parse(schema_file).getroot()
    except ET.ParseError as exc:
        raise ValueError(
            f"QE state schema is not valid XML: {schema_file}"
        ) from exc

    values = {
        'noncollinear': None,
        'spin_orbit': None,
    }
    tag_names = {
        'noncolin': 'noncollinear',
        'spinorbit': 'spin_orbit',
    }

    for element in root.iter():
        local_name = str(element.tag).rsplit('}', 1)[-1].lower()

        if local_name not in tag_names:
            continue

        text = str(element.text or '').strip().lower().strip('.')

        if text in {'true', 't', '1', 'yes'}:
            value = True
        elif text in {'false', 'f', '0', 'no'}:
            value = False
        else:
            raise ValueError(
                f"QE state schema has an invalid {local_name} value "
                f"in '{schema_file}': {element.text}"
            )

        values[tag_names[local_name]] = value

    return {
        'schema_file': schema_file.resolve(),
        **values,
    }


def validate_qe_state_spin_orbit(
    state_dir,
    expected,
    prefix='nanoworks',
):
    """Ensure a saved QE state matches the requested SOC workflow."""
    settings = read_qe_state_spin_settings(
        state_dir,
        prefix=prefix,
    )
    expected = bool(expected)

    if expected:
        if not (
            settings['noncollinear'] is True
            and settings['spin_orbit'] is True
        ):
            raise RuntimeError(
                'QE SOC post-processing requires a saved state with '
                'noncolin=true and spinorbit=true. Rerun Ground_calc with '
                'SOC_calc = True. State schema: '
                f"{settings['schema_file']}"
            )
    elif settings['spin_orbit'] is True:
        raise RuntimeError(
            'The saved QE state contains spin-orbit wavefunctions, but the '
            'current input has SOC_calc = False. Use SOC_calc = True or '
            'rerun the ground state without SOC. State schema: '
            f"{settings['schema_file']}"
        )

    return settings

def resolve_qe_executable(
    executable='pw.x',
):
    """Resolve a Quantum ESPRESSO executable."""
    executable = str(executable)

    path = Path(executable).expanduser()

    if path.parent != Path('.'):
        if not path.exists():
            raise FileNotFoundError(
                f"Quantum ESPRESSO executable was not found: {path}"
            )

        if not path.is_file():
            raise FileNotFoundError(
                f"Quantum ESPRESSO executable is not a file: {path}"
            )

        return str(path.resolve())

    resolved = shutil.which(executable)

    if resolved is None:
        raise FileNotFoundError(
            f"Quantum ESPRESSO executable '{executable}' "
            "was not found in PATH."
        )

    return resolved

def build_qe_command(
    input_file,
    executable='pw.x',
    launcher=None,
):
    """Build a Quantum ESPRESSO execution command."""
    executable = resolve_qe_executable(
        executable
    )

    command = []

    if launcher is not None:
        if isinstance(launcher, str):
            raise TypeError(
                "QE launcher must be a sequence of command arguments, "
                "not a shell command string."
            )

        command.extend(
            str(value)
            for value in launcher
        )

    command.extend([
        executable,
        '-i',
        str(input_file),
    ])

    return command

def run_qe_program(
    input_file,
    output_file,
    executable='pw.x',
    launcher=None,
    cwd=None,
):
    """Run a Quantum ESPRESSO program and write its output to a file."""
    input_file = Path(
        input_file
    ).expanduser()

    output_file = Path(
        output_file
    ).expanduser()

    if not input_file.exists():
        raise FileNotFoundError(
            f"QE input file was not found: {input_file}"
        )

    if cwd is not None:
        cwd = Path(
            cwd
        ).expanduser()

    command = build_qe_command(
        input_file=input_file,
        executable=executable,
        launcher=launcher,
    )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    child_env = os.environ.copy()

    # Prevent MPI ranks from spawning additional BLAS/OpenMP threads.
    child_env['OMP_NUM_THREADS'] = '1'
    child_env['OPENBLAS_NUM_THREADS'] = '1'
    child_env['MKL_NUM_THREADS'] = '1'
    child_env['VECLIB_MAXIMUM_THREADS'] = '1'
    child_env['NUMEXPR_NUM_THREADS'] = '1'
    child_env['OMP_DYNAMIC'] = 'FALSE'

    with output_file.open(
        'w',
        encoding='utf-8',
    ) as fd:
        result = subprocess.run(
            command,
            cwd=cwd,
            stdout=fd,
            stderr=subprocess.STDOUT,
            check=False,
            text=True,
            env=child_env,
        )

    if result.returncode != 0:
        raise RuntimeError(
            "Quantum ESPRESSO calculation failed with "
            f"return code {result.returncode}. "
            f"See '{output_file}'."
        )

    return {
        'command': command,
        'returncode': result.returncode,
        'output_file': output_file,
    }


def extract_qe_error_message(text):
    """Return the raw diagnostic from a QE-style error block, if present."""
    block = re.search(
        r'%{10,}\s*(.*?)\s*%{10,}',
        str(text),
        flags=re.DOTALL,
    )

    if block is None:
        return None

    lines = [
        line.strip()
        for line in block.group(1).splitlines()
        if line.strip()
    ]

    return ' | '.join(lines) if lines else None


def find_thermo_pw_elastic_data_files(work_dir):
    """Find the canonical elastic-constant files written by thermo_pw."""
    data_dir = Path(work_dir) / 'elastic_constants'

    if not data_dir.is_dir():
        return ()

    return tuple(sorted(
        path.resolve()
        for path in data_dir.glob(
            THERMO_PW_ELASTIC_DATA_BASENAME + '.g*'
        )
        if path.is_file() and path.stat().st_size > 0
    ))


def run_thermo_pw_program(
    input_file,
    output_file,
    executable='thermo_pw.x',
    launcher=None,
    cwd=None,
):
    """Run thermo_pw with its QE input connected to standard input."""
    input_file = Path(input_file).expanduser().resolve()
    output_file = Path(output_file).expanduser().resolve()

    if not input_file.is_file():
        raise FileNotFoundError(
            f"thermo_pw input file was not found: {input_file}"
        )

    executable = resolve_qe_executable(executable)
    command = []

    if launcher is not None:
        if isinstance(launcher, str):
            raise TypeError(
                "QE launcher must be a sequence of command arguments, "
                "not a shell command string."
            )
        command.extend(str(value) for value in launcher)

    command.append(executable)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    child_env = os.environ.copy()

    for variable in (
        'OMP_NUM_THREADS',
        'OPENBLAS_NUM_THREADS',
        'MKL_NUM_THREADS',
        'VECLIB_MAXIMUM_THREADS',
        'NUMEXPR_NUM_THREADS',
    ):
        child_env[variable] = '1'
    child_env['OMP_DYNAMIC'] = 'FALSE'

    with (
        input_file.open('r', encoding='utf-8') as input_fd,
        output_file.open('w', encoding='utf-8') as output_fd,
    ):
        result = subprocess.run(
            command,
            cwd=(Path(cwd).expanduser().resolve() if cwd else None),
            stdin=input_fd,
            stdout=output_fd,
            stderr=subprocess.STDOUT,
            check=False,
            text=True,
            env=child_env,
        )

    if result.returncode != 0:
        diagnostic = extract_qe_error_message(
            output_file.read_text(encoding='utf-8', errors='replace')
        )
        raise RuntimeError(
            "thermo_pw elastic calculation failed with "
            f"return code {result.returncode}."
            + (f" Diagnostic: {diagnostic}." if diagnostic else '')
            + f" See '{output_file}'."
        )

    return {
        'command': command,
        'returncode': result.returncode,
        'output_file': output_file,
    }


def parse_thermo_pw_elastic_output(output):
    """Parse completion metadata and the final thermo_pw elastic tensor.

    The THERMO_PW banner reports the underlying QE version, not the
    thermo_pw release. Do not infer the latter from the former.
    """
    output = Path(output)

    if not output.is_file():
        raise FileNotFoundError(
            f"thermo_pw output was not found: {output}"
        )

    text = output.read_text(encoding='utf-8', errors='replace')
    version_match = re.search(
        r'Program\s+THERMO_PW\s+v\.(\d+)\.(\d+)(?:\.(\d+))?',
        text,
        flags=re.IGNORECASE,
    )
    qe_version = None

    if version_match is not None:
        qe_version = tuple(
            int(value)
            for value in version_match.groups()
            if value is not None
        )

    tensor_match = None
    for match in re.finditer(
        r'Elastic constants C_ij \(kbar\)\s*\n'
        r'\s*i j=\s*1\s+2\s+3\s+4\s+5\s+6\s*\n'
        r'((?:\s*[1-6](?:\s+[-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?){6}\s*\n?){6})',
        text,
        flags=re.IGNORECASE,
    ):
        tensor_match = match

    tensor_kbar = None
    tensor_gpa = None
    elastic_moduli = {}

    if tensor_match is not None:
        rows = []
        for line in tensor_match.group(1).splitlines():
            values = line.split()
            if len(values) == 7:
                rows.append([
                    float(value.replace('D', 'E').replace('d', 'e'))
                    for value in values[1:]
                ])
        if len(rows) == 6:
            tensor_kbar = np.asarray(rows, dtype=float)
            tensor_gpa = tensor_kbar / 10.0

        result_text = text[tensor_match.end():]
        next_tensor = re.search(
            r'Elastic constants C_ij \(kbar\)',
            result_text,
            flags=re.IGNORECASE,
        )
        if next_tensor is not None:
            result_text = result_text[:next_tensor.start()]

        number = r'([-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?)'
        global_bulk = re.search(
            r'Bulk modulus\s+B\s*=\s*' + number + r'\s+kbar',
            result_text,
            flags=re.IGNORECASE,
        )
        global_bulk_kbar = (
            float(global_bulk.group(1).replace('D', 'E').replace('d', 'e'))
            if global_bulk is not None
            else None
        )
        approximation_headers = (
            ('voigt', r'Voigt approximation:'),
            ('reuss', r'Reuss approximation:'),
            (
                'hill',
                r'Voigt-Reuss-Hill average of the two approximations:',
            ),
        )

        for index, (name, header) in enumerate(approximation_headers):
            block_match = re.search(
                header,
                result_text,
                flags=re.IGNORECASE,
            )
            if block_match is None:
                continue

            block_end = len(result_text)
            for _, later_header in approximation_headers[index + 1:]:
                later_match = re.search(
                    later_header,
                    result_text[block_match.end():],
                    flags=re.IGNORECASE,
                )
                if later_match is not None:
                    block_end = (
                        block_match.end()
                        + later_match.start()
                    )
                    break

            block = result_text[block_match.end():block_end]

            def find_value(pattern):
                match = re.search(
                    pattern + number,
                    block,
                    flags=re.IGNORECASE,
                )
                if match is None:
                    return None
                return float(
                    match.group(1).replace('D', 'E').replace('d', 'e')
                )

            bulk_kbar = find_value(r'Bulk modulus\s+B\s*=\s*')
            if bulk_kbar is None:
                bulk_kbar = global_bulk_kbar

            young_kbar = find_value(r'Young modulus\s+E\s*=\s*')
            shear_kbar = find_value(r'Shear modulus\s+G\s*=\s*')
            poisson_ratio = find_value(r'Poisson Ratio\s+n\s*=\s*')

            if any(
                value is not None
                for value in (
                    bulk_kbar,
                    young_kbar,
                    shear_kbar,
                    poisson_ratio,
                )
            ):
                elastic_moduli[name] = {
                    'bulk_modulus_gpa': (
                        bulk_kbar / 10.0
                        if bulk_kbar is not None
                        else None
                    ),
                    'young_modulus_gpa': (
                        young_kbar / 10.0
                        if young_kbar is not None
                        else None
                    ),
                    'shear_modulus_gpa': (
                        shear_kbar / 10.0
                        if shear_kbar is not None
                        else None
                    ),
                    'poisson_ratio': poisson_ratio,
                }

    required_moduli = (
        'bulk_modulus_gpa',
        'young_modulus_gpa',
        'shear_modulus_gpa',
        'poisson_ratio',
    )
    incomplete_moduli = tuple(
        approximation
        for approximation in ('voigt', 'reuss', 'hill')
        if any(
            elastic_moduli.get(approximation, {}).get(key) is None
            for key in required_moduli
        )
    )

    return {
        'qe_version': qe_version,
        'thermo_pw_version': None,
        'job_done': bool(re.search(r'\bJOB DONE\.', text)),
        'error_message': extract_qe_error_message(text),
        'elastic_tensor_kbar': tensor_kbar,
        'elastic_tensor_gpa': tensor_gpa,
        'elastic_moduli': elastic_moduli,
        'moduli_complete': not incomplete_moduli,
        'incomplete_moduli': incomplete_moduli,
    }


def parse_qe_auxiliary_output(
    output,
    expected_program=None,
):
    """Parse common completion metadata from a QE program output."""
    output = Path(
        output
    )

    if not output.is_file():
        raise FileNotFoundError(
            f"Quantum ESPRESSO output was not found: {output}"
        )

    text = output.read_text(
        encoding='utf-8',
        errors='replace',
    )

    program_match = re.search(
        r'Program\s+([A-Za-z0-9_.+-]+)\s+'
        r'v\.(\d+)\.(\d+)(?:\.(\d+))?',
        text,
        flags=re.IGNORECASE,
    )

    program = None
    qe_version = None

    if program_match:
        program = program_match.group(1).upper()
        qe_version = tuple(
            int(value)
            for value in program_match.groups()[1:]
            if value is not None
        )

    if expected_program is not None:
        expected_program = str(
            expected_program
        ).strip().upper()

        if not expected_program:
            raise ValueError(
                "Expected QE program name must not be empty."
            )

        if program is None:
            raise ValueError(
                "Quantum ESPRESSO program and version could not "
                f"be detected in '{output}'."
            )

        if program != expected_program:
            raise ValueError(
                "Unexpected Quantum ESPRESSO program in output: "
                f"expected {expected_program}, found {program}."
            )

    return {
        'program': program,
        'qe_version': qe_version,
        'job_done': 'JOB DONE.' in text,
    }


def _read_qe_postprocessor_output(output, expected_program):
    """Collect companion-program metadata without requiring a legacy banner."""
    metadata = parse_qe_auxiliary_output(output)
    if metadata['job_done'] and metadata['program'] is not None:
        if metadata['program'] != expected_program:
            raise RuntimeError(
                'Unexpected Quantum ESPRESSO program in output: '
                f"expected {expected_program}, found {metadata['program']}. "
                f"See '{output}'."
            )
        validate_qe_version(metadata['qe_version'])
    return metadata


def parse_epsilon_data_file(
    data_file,
    expected_components=None,
):
    """Parse one numeric spectrum written by Quantum ESPRESSO epsilon.x."""
    data_file = Path(
        data_file
    )

    if not data_file.is_file():
        raise FileNotFoundError(
            "QE epsilon.x data file was not found: "
            f"{data_file}"
        )

    if expected_components is not None:
        expected_components = int(
            expected_components
        )

        if expected_components <= 0:
            raise ValueError(
                "Expected epsilon component count must be positive."
            )

    rows = []
    component_count = None

    with data_file.open(
        'r',
        encoding='utf-8',
        errors='replace',
    ) as fd:
        for line_number, line in enumerate(fd, start=1):
            stripped = line.strip()

            if not stripped or stripped.startswith('#'):
                continue

            try:
                values = [
                    float(
                        value
                        .replace('D', 'E')
                        .replace('d', 'e')
                    )
                    for value in stripped.split()
                ]
            except ValueError as exc:
                raise ValueError(
                    "QE epsilon.x data row could not be parsed "
                    f"at line {line_number} in '{data_file}'."
                ) from exc

            if len(values) < 2:
                raise ValueError(
                    "QE epsilon.x data rows must contain energy and "
                    f"at least one component in '{data_file}'."
                )

            row_component_count = len(values) - 1

            if component_count is None:
                component_count = row_component_count
            elif row_component_count != component_count:
                raise ValueError(
                    "QE epsilon.x data contains inconsistent "
                    f"column counts in '{data_file}'."
                )

            rows.append(values)

    if not rows:
        raise ValueError(
            "No QE epsilon.x data could be parsed from "
            f"'{data_file}'."
        )

    if (
        expected_components is not None
        and component_count != expected_components
    ):
        raise ValueError(
            "QE epsilon.x data component count does not match "
            f"the expected value: expected {expected_components}, "
            f"found {component_count}."
        )

    energies_ev = [
        row[0]
        for row in rows
    ]

    if any(
        second <= first
        for first, second in zip(
            energies_ev,
            energies_ev[1:],
        )
    ):
        raise ValueError(
            "QE epsilon.x energy grid must be strictly increasing "
            f"in '{data_file}'."
        )

    components = [
        [
            row[component_index + 1]
            for row in rows
        ]
        for component_index in range(component_count)
    ]

    return {
        'energies_ev': energies_ev,
        'components': components,
        'npoints': len(rows),
        'ncomponents': component_count,
    }


def prepare_epsilon_optical_data(
    real_file,
    imaginary_file,
):
    """Combine diagonal epsilon spectra and derive standard optical data."""
    real = parse_epsilon_data_file(
        real_file,
        expected_components=3,
    )
    imaginary = parse_epsilon_data_file(
        imaginary_file,
        expected_components=3,
    )

    if real['npoints'] != imaginary['npoints'] or not np.allclose(
        real['energies_ev'],
        imaginary['energies_ev'],
        rtol=0.0,
        atol=1.0e-9,
    ):
        raise ValueError(
            "QE epsilon real and imaginary spectra use different "
            "energy grids."
        )

    energies_ev = real['energies_ev']
    directions = {}

    for component_index, direction in enumerate('xyz'):
        epsilon_real = real['components'][
            component_index
        ]
        epsilon_imaginary = imaginary['components'][
            component_index
        ]
        table = derive_optical_table(energies_ev, epsilon_real, epsilon_imaginary)
        directions[direction] = {
            'epsilon_real': table[:, 1].tolist(),
            'epsilon_imaginary': table[:, 2].tolist(),
            'refractive_index': table[:, 3].tolist(),
            'extinction_coefficient': table[:, 4].tolist(),
            'absorption_cm_inverse': table[:, 5].tolist(),
            'reflectivity': table[:, 6].tolist(),
        }

    return {
        'energies_ev': energies_ev,
        'directions': directions,
        'npoints': real['npoints'],
    }


def write_epsilon_optical_data(
    optical_data,
    output_prefix,
):
    """Write GPAW-compatible seven-column optical tables for x, y, and z."""
    output_prefix = Path(
        output_prefix
    ).expanduser()
    energies_ev = optical_data[
        'energies_ev'
    ]
    directions = optical_data[
        'directions'
    ]
    field_names = (
        'epsilon_real',
        'epsilon_imaginary',
        'refractive_index',
        'extinction_coefficient',
        'absorption_cm_inverse',
        'reflectivity',
    )
    tables = {}
    for direction in 'xyz':
        try:
            direction_data = directions[direction]
            table = np.column_stack([energies_ev, *[direction_data[name] for name in field_names]])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError('QE optical data columns must use a common length for all three directions.') from exc
        tables[direction] = validate_optical_table(table)

    # Validate every direction before replacing any previously completed table.
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    output_files = {}
    for direction, table in tables.items():
        output_file = Path(
            f"{output_prefix}-AllData_{direction}direction.dat"
        )

        write_optical_table(output_file, table)

        output_files[direction] = output_file

    return output_files


def parse_matdyn_frequency_file(frequency_file):
    """Parse q-points and phonon frequencies written by matdyn.x."""
    frequency_file = Path(
        frequency_file
    )

    if not frequency_file.is_file():
        raise FileNotFoundError(
            "QE matdyn frequency file was not found: "
            f"{frequency_file}"
        )

    text = frequency_file.read_text(
        encoding='utf-8',
        errors='replace',
    )

    header_match = re.search(
        r'&plot\s+nbnd\s*=\s*(\d+)\s*,\s*'
        r'nks\s*=\s*(\d+)\s*/',
        text,
        flags=re.IGNORECASE,
    )

    if header_match is None:
        raise ValueError(
            "QE matdyn frequency header could not be parsed "
            f"from '{frequency_file}'."
        )

    nmodes = int(
        header_match.group(1)
    )
    nqpoints = int(
        header_match.group(2)
    )

    if nmodes <= 0 or nqpoints <= 0:
        raise ValueError(
            "QE matdyn frequency header contains non-positive "
            "mode or q-point counts."
        )

    number_pattern = re.compile(
        r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)'
        r'(?:[EeDd][+-]?\d+)?'
    )

    data_text = text[
        header_match.end():
    ]

    rows = []
    for line in data_text.splitlines():
        if not line.strip():
            continue
        # Frequencies use fixed-width fields; negative values can touch.
        if number_pattern.sub('', line).strip():
            raise ValueError(
                "QE matdyn frequency data contains an invalid numeric field."
            )
        row = [
            float(value.replace('D', 'E').replace('d', 'e'))
            for value in number_pattern.findall(line)
        ]
        if not all(math.isfinite(value) for value in row):
            raise ValueError("QE matdyn frequency data must be finite.")
        rows.append(row)

    qpoints = []
    frequencies_cm1 = []

    row_index = 0
    for index in range(nqpoints):
        if row_index >= len(rows) or len(rows[row_index]) not in (3, 4):
            raise ValueError(
                "QE matdyn frequency data count does not match the header: "
                f"missing or malformed q-point {index + 1}."
            )
        # QE 7.4+ appends a q-point weight. It is not a phonon mode.
        qpoints.append(tuple(rows[row_index][:3]))
        row_index += 1
        modes = []
        while len(modes) < nmodes and row_index < len(rows):
            modes.extend(rows[row_index])
            row_index += 1
        if len(modes) != nmodes:
            raise ValueError(
                "QE matdyn frequency data count does not match the header: "
                f"q-point {index + 1} requires {nmodes} modes, found {len(modes)}."
            )
        frequencies_cm1.append(modes)

    if row_index != len(rows):
        raise ValueError(
            "QE matdyn frequency data count does not match the header: "
            "unexpected trailing records."
        )

    frequencies_thz = [
        [
            value * THZ_PER_CM_MINUS_ONE
            for value in row
        ]
        for row in frequencies_cm1
    ]

    return {
        'qpoints': qpoints,
        'frequencies_cm1': frequencies_cm1,
        'frequencies_thz': frequencies_thz,
        'nqpoints': nqpoints,
        'nmodes': nmodes,
    }


def parse_matdyn_dos_file(dos_file):
    """Parse total and atom-projected phonon DOS from matdyn.x."""
    dos_file = Path(
        dos_file
    )

    if not dos_file.is_file():
        raise FileNotFoundError(
            "QE matdyn DOS file was not found: "
            f"{dos_file}"
        )

    number_pattern = re.compile(
        r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)'
        r'(?:[EeDd][+-]?\d+)?'
    )

    rows = []
    column_count = None

    with dos_file.open(
        'r',
        encoding='utf-8',
        errors='replace',
    ) as fd:
        for line_number, line in enumerate(fd, start=1):
            stripped = line.strip()

            if not stripped or stripped.startswith('#'):
                continue

            matches = number_pattern.findall(stripped)
            remainder = number_pattern.sub('', stripped)

            if not matches or remainder.strip():
                raise ValueError(
                    "QE matdyn DOS row could not be parsed "
                    f"at line {line_number} in '{dos_file}'."
                )

            values = [
                float(
                    value.replace('D', 'E').replace('d', 'e')
                )
                for value in matches
            ]

            if len(values) < 3:
                raise ValueError(
                    "QE matdyn DOS rows must contain frequency, "
                    "total DOS, and at least one projected DOS "
                    f"column in '{dos_file}'."
                )

            if column_count is None:
                column_count = len(values)
            elif len(values) != column_count:
                raise ValueError(
                    "QE matdyn DOS data contains inconsistent "
                    f"column counts in '{dos_file}'."
                )

            rows.append(values)

    if not rows:
        raise ValueError(
            "No QE matdyn DOS data could be parsed from "
            f"'{dos_file}'."
        )

    frequencies_cm1 = [
        row[0]
        for row in rows
    ]
    frequencies_thz = [
        value * THZ_PER_CM_MINUS_ONE
        for value in frequencies_cm1
    ]
    dos = [
        row[1]
        for row in rows
    ]
    natoms = column_count - 2
    atom_projected_dos = [
        [
            row[atom_index + 2]
            for row in rows
        ]
        for atom_index in range(natoms)
    ]

    return {
        'frequencies_cm1': frequencies_cm1,
        'frequencies_thz': frequencies_thz,
        'dos': dos,
        'atom_projected_dos': atom_projected_dos,
        'npoints': len(rows),
        'natoms': natoms,
    }


def write_matdyn_band_data(output_file, band_path, frequencies):
    """Write parsed QE phonon bands as a plot-ready THz table."""
    output_file = Path(
        output_file
    )

    if not isinstance(band_path, dict):
        raise TypeError(
            "QE phonon band path must be a mapping."
        )

    distances = list(
        band_path.get('distances', [])
    )
    qpoints = list(
        frequencies.get('qpoints', [])
    )
    frequency_rows = list(
        frequencies.get('frequencies_thz', [])
    )
    nqpoints = frequencies.get('nqpoints')
    nmodes = frequencies.get('nmodes')

    if not distances or not qpoints or not frequency_rows:
        raise ValueError(
            "QE phonon band data is incomplete."
        )

    row_count = len(distances)

    if not (
        len(qpoints) == row_count
        and len(frequency_rows) == row_count
        and nqpoints == row_count
    ):
        raise ValueError(
            "QE phonon band distances, q-points, and frequency "
            "counts do not match."
        )

    if not isinstance(nmodes, int) or nmodes <= 0:
        raise ValueError(
            "QE phonon band mode count must be a positive integer."
        )

    if any(len(qpoint) != 3 for qpoint in qpoints):
        raise ValueError(
            "Each QE phonon band q-point must contain 3 values."
        )

    if any(len(row) != nmodes for row in frequency_rows):
        raise ValueError(
            "QE phonon band rows do not match the mode count."
        )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_file.open(
        'w',
        encoding='utf-8',
    ) as fd:
        mode_columns = ' '.join(
            f"Frequency_{index + 1}(THz)"
            for index in range(nmodes)
        )
        print(
            "Distance(1/Angstrom) qx(1) qy(1) qz(1) "
            + mode_columns,
            file=fd,
        )

        for distance, qpoint, row in zip(
            distances,
            qpoints,
            frequency_rows,
        ):
            values = (
                float(distance),
                *(float(value) for value in qpoint),
                *(float(value) for value in row),
            )
            print(
                ' '.join(
                    f"{value:.10f}"
                    for value in values
                ),
                file=fd,
            )

    return output_file


def write_matdyn_dos_data(output_file, dos_data):
    """Write parsed QE phonon DOS with THz frequencies and units."""
    output_file = Path(
        output_file
    )

    frequencies = list(
        dos_data.get('frequencies_thz', [])
    )
    total_dos_cm1 = list(
        dos_data.get('dos', [])
    )
    projected_dos_cm1 = list(
        dos_data.get('atom_projected_dos', [])
    )
    npoints = dos_data.get('npoints')
    natoms = dos_data.get('natoms')

    if not frequencies or not total_dos_cm1:
        raise ValueError(
            "QE phonon DOS data is incomplete."
        )

    if not (
        len(frequencies) == len(total_dos_cm1)
        and npoints == len(frequencies)
    ):
        raise ValueError(
            "QE phonon DOS frequency and value counts do not match."
        )

    if not isinstance(natoms, int) or natoms <= 0:
        raise ValueError(
            "QE phonon DOS atom count must be a positive integer."
        )

    if (
        len(projected_dos_cm1) != natoms
        or any(
            len(values) != npoints
            for values in projected_dos_cm1
        )
    ):
        raise ValueError(
            "QE atom-projected phonon DOS dimensions do not match."
        )

    total_dos_thz = [
        value / THZ_PER_CM_MINUS_ONE
        for value in total_dos_cm1
    ]
    projected_dos_thz = [
        [
            value / THZ_PER_CM_MINUS_ONE
            for value in atom_values
        ]
        for atom_values in projected_dos_cm1
    ]

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_file.open(
        'w',
        encoding='utf-8',
    ) as fd:
        projected_columns = ' '.join(
            f"Atom_{index + 1}_PDOS(1/THz)"
            for index in range(natoms)
        )
        print(
            "Frequency(THz) DOS(1/THz) "
            + projected_columns,
            file=fd,
        )

        for point_index, frequency in enumerate(frequencies):
            values = (
                float(frequency),
                float(total_dos_thz[point_index]),
                *(
                    float(atom_values[point_index])
                    for atom_values in projected_dos_thz
                ),
            )
            print(
                ' '.join(
                    f"{value:.10f}"
                    for value in values
                ),
                file=fd,
            )

    return output_file


def calculate_phonon_thermal_properties(
    dos_data,
    t_min=0.0,
    t_max=1000.0,
    t_step=10.0,
    cutoff_frequency_thz=0.0,
):
    """Integrate harmonic thermal properties over a QE phonon DOS."""
    try:
        t_min = float(t_min)
        t_max = float(t_max)
        t_step = float(t_step)
        cutoff_frequency_thz = float(
            cutoff_frequency_thz
        )
    except (TypeError, ValueError) as exc:
        raise TypeError(
            "QE phonon thermal settings must be real numbers."
        ) from exc

    if not all(
        math.isfinite(value)
        for value in (
            t_min,
            t_max,
            t_step,
            cutoff_frequency_thz,
        )
    ):
        raise ValueError(
            "QE phonon thermal settings must be finite."
        )

    if t_min < 0.0 or t_max < t_min or t_step <= 0.0:
        raise ValueError(
            "QE phonon temperatures require 0 <= t_min <= "
            "t_max and t_step > 0."
        )

    if cutoff_frequency_thz < 0.0:
        raise ValueError(
            "QE phonon thermal cutoff frequency must not be negative."
        )

    frequencies = np.asarray(
        dos_data.get('frequencies_thz', []),
        dtype=float,
    )
    dos_cm1 = np.asarray(
        dos_data.get('dos', []),
        dtype=float,
    )

    if (
        frequencies.ndim != 1
        or dos_cm1.ndim != 1
        or frequencies.size < 2
        or frequencies.size != dos_cm1.size
    ):
        raise ValueError(
            "QE phonon DOS data dimensions are inconsistent."
        )

    if not (
        np.all(np.isfinite(frequencies))
        and np.all(np.isfinite(dos_cm1))
    ):
        raise ValueError(
            "QE phonon DOS data must contain only finite values."
        )

    if np.any(np.diff(frequencies) <= 0.0):
        raise ValueError(
            "QE phonon DOS frequencies must be strictly increasing."
        )

    negative_tolerance = max(
        1.0,
        float(np.max(np.abs(dos_cm1))),
    ) * 1.0e-12

    if np.any(dos_cm1 < -negative_tolerance):
        raise ValueError(
            "QE phonon DOS values must not be negative."
        )

    dos_thz = np.maximum(
        dos_cm1,
        0.0,
    ) / THZ_PER_CM_MINUS_ONE
    positive_mask = (
        frequencies > cutoff_frequency_thz
    )

    if np.count_nonzero(positive_mask) < 2:
        raise ValueError(
            "QE phonon DOS does not contain enough positive "
            "frequency points for thermal integration."
        )

    positive_frequencies = frequencies[
        positive_mask
    ]
    positive_dos = dos_thz[
        positive_mask
    ]
    mode_energies = (
        positive_frequencies
        * EV_PER_THZ
    )

    total_mode_weight = float(
        np.trapezoid(
            dos_thz,
            frequencies,
        )
    )
    integrated_mode_weight = float(
        np.trapezoid(
            positive_dos,
            positive_frequencies,
        )
    )
    excluded_mode_weight = max(
        0.0,
        total_mode_weight - integrated_mode_weight,
    )
    zero_point_energy_ev = float(
        np.trapezoid(
            0.5 * mode_energies * positive_dos,
            positive_frequencies,
        )
    )

    temperatures = np.arange(
        t_min,
        t_max + t_step / 2.0,
        t_step,
        dtype=float,
    )
    free_energy_ev = np.empty_like(
        temperatures
    )
    internal_energy_ev = np.empty_like(
        temperatures
    )
    entropy_ev_per_k = np.empty_like(
        temperatures
    )
    heat_capacity_ev_per_k = np.empty_like(
        temperatures
    )

    for index, temperature in enumerate(temperatures):
        if temperature <= 0.0:
            free_energy_ev[index] = zero_point_energy_ev
            internal_energy_ev[index] = zero_point_energy_ev
            entropy_ev_per_k[index] = 0.0
            heat_capacity_ev_per_k[index] = 0.0
            continue

        x = mode_energies / (
            BOLTZMANN_EV_PER_K * temperature
        )
        exp_negative_x = np.exp(-x)
        one_minus_exp_negative_x = -np.expm1(-x)
        occupation = (
            exp_negative_x
            / one_minus_exp_negative_x
        )
        log_bose_factor = np.log(
            one_minus_exp_negative_x
        )

        free_energy_integrand = positive_dos * (
            0.5 * mode_energies
            + BOLTZMANN_EV_PER_K
            * temperature
            * log_bose_factor
        )
        internal_energy_integrand = positive_dos * (
            0.5 * mode_energies
            + mode_energies * occupation
        )
        entropy_integrand = (
            positive_dos
            * BOLTZMANN_EV_PER_K
            * (
                x * occupation
                - log_bose_factor
            )
        )
        heat_capacity_integrand = (
            positive_dos
            * BOLTZMANN_EV_PER_K
            * x ** 2
            * exp_negative_x
            / one_minus_exp_negative_x ** 2
        )

        free_energy_ev[index] = np.trapezoid(
            free_energy_integrand,
            positive_frequencies,
        )
        internal_energy_ev[index] = np.trapezoid(
            internal_energy_integrand,
            positive_frequencies,
        )
        entropy_ev_per_k[index] = np.trapezoid(
            entropy_integrand,
            positive_frequencies,
        )
        heat_capacity_ev_per_k[index] = np.trapezoid(
            heat_capacity_integrand,
            positive_frequencies,
        )

    energy_conversion = KJ_PER_MOL_PER_EV
    entropy_conversion = (
        KJ_PER_MOL_PER_EV * 1000.0
    )

    return {
        'temperatures_k': temperatures.tolist(),
        'free_energy_kj_mol': (
            free_energy_ev * energy_conversion
        ).tolist(),
        'internal_energy_kj_mol': (
            internal_energy_ev * energy_conversion
        ).tolist(),
        'entropy_j_k_mol': (
            entropy_ev_per_k * entropy_conversion
        ).tolist(),
        'heat_capacity_j_k_mol': (
            heat_capacity_ev_per_k * entropy_conversion
        ).tolist(),
        'zero_point_energy_kj_mol': (
            zero_point_energy_ev * energy_conversion
        ),
        'integrated_mode_weight': integrated_mode_weight,
        'excluded_mode_weight': excluded_mode_weight,
        'cutoff_frequency_thz': cutoff_frequency_thz,
    }


def write_phonon_thermal_properties(output_file, thermal_data):
    """Write QE harmonic phonon thermal properties to DAT."""
    output_file = Path(
        output_file
    )
    columns = (
        thermal_data.get('temperatures_k', []),
        thermal_data.get('free_energy_kj_mol', []),
        thermal_data.get('internal_energy_kj_mol', []),
        thermal_data.get('entropy_j_k_mol', []),
        thermal_data.get('heat_capacity_j_k_mol', []),
    )
    lengths = {
        len(column)
        for column in columns
    }

    if lengths == {0} or len(lengths) != 1:
        raise ValueError(
            "QE phonon thermal property columns do not match."
        )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_file.open(
        'w',
        encoding='utf-8',
    ) as fd:
        print(
            "T(K) Free_Energy(kJ/mol) Internal_Energy(kJ/mol) "
            "Entropy(J/K/mol) Cv(J/K/mol)",
            file=fd,
        )

        for row in zip(*columns):
            print(
                ' '.join(
                    f"{float(value):.10f}"
                    for value in row
                ),
                file=fd,
            )

    return output_file


def parse_pw_stress(text):
    """Parse the final raw QE stress tensor and pressure in kbar."""
    number_pattern = (
        r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)'
        r'(?:[EeDd][-+]?\d+)?'
    )
    header_pattern = re.compile(
        r'total\s+stress\s*'
        r'\(\s*Ry/bohr(?:\*\*|\^)3\s*\)'
        r'.*?\(\s*kbar\s*\)'
        r'.*?P\s*=\s*('
        + number_pattern
        + r')',
        flags=re.IGNORECASE,
    )
    stress_results = []
    lines = str(text).splitlines()

    for line_index, line in enumerate(lines):
        header_match = header_pattern.search(line)

        if header_match is None:
            continue

        rows = []

        for row in lines[line_index + 1:]:
            values = re.findall(
                number_pattern,
                row,
            )

            if len(values) < 6:
                if rows and row.strip():
                    break
                continue

            rows.append([
                float(
                    value
                    .replace('D', 'E')
                    .replace('d', 'e')
                )
                for value in values[-3:]
            ])

            if len(rows) == 3:
                break

        if len(rows) != 3:
            continue

        pressure = float(
            header_match.group(1)
            .replace('D', 'E')
            .replace('d', 'e')
        )
        stress_results.append({
            'pressure_kbar': pressure,
            'stress_tensor_kbar': rows,
        })

    if not stress_results:
        return None

    return stress_results[-1]


def parse_pw_forces(text, natoms):
    """Read the final complete force block and convert Ry/Bohr to eV/Å."""
    blocks = re.split(r'Forces acting on atoms[^\n]*', text, flags=re.IGNORECASE)
    if len(blocks) < 2:
        raise ValueError('QE output does not contain atomic forces.')
    headers = re.findall(r'Forces acting on atoms[^\n]*', text, flags=re.IGNORECASE)
    if not re.search(r'Ry\s*/\s*(?:au|Bohr)', headers[-1], re.IGNORECASE):
        raise ValueError('QE atomic force units must be Ry/Bohr (Ry/au).')
    number = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'
    pattern = rf'atom\s+(\d+)\s+type\s+\d+\s+force\s*=\s*({number})\s+({number})\s+({number})'
    rows = re.findall(pattern, blocks[-1], flags=re.IGNORECASE)
    if len(rows) != natoms or [int(row[0]) for row in rows] != list(range(1, natoms + 1)):
        raise ValueError('The final QE force block is incomplete or has invalid atom indices.')
    forces = np.array([[float(v.replace('D', 'E').replace('d', 'e'))
                        for v in row[1:]] for row in rows])
    if not np.isfinite(forces).all():
        raise ValueError('QE forces must be finite.')
    return forces * EV_PER_RYDBERG / Bohr


def read_pw_force_result(output_file, natoms):
    """Require a completed, converged SCF before accepting its forces."""
    result = parse_pw_output(output_file)
    validate_qe_version(result['qe_version'])
    text = Path(output_file).read_text(encoding='utf-8', errors='replace')
    if (not result['job_done'] or result['total_energy_ev'] is None
            or not re.search(r'convergence has been achieved', text, re.IGNORECASE)
            or re.search(r'convergence NOT achieved', text, re.IGNORECASE)):
        raise RuntimeError(f'QE force SCF did not converge and finish successfully: {output_file}')
    return parse_pw_forces(text, natoms)


def validate_relaxed_final_forces(text, natoms, max_force):
    """Check the last force evaluation, including the post-vc-relax SCF.

    QE's forc_conv_thr applies to each Cartesian force component. A BFGS
    convergence marker can precede a final SCF with a regenerated PW basis;
    its recalculated forces must still meet the requested threshold.
    """
    convergence = list(re.finditer(
        r'convergence\s+(has\s+been\s+achieved|NOT\s+achieved)',
        text, flags=re.IGNORECASE,
    ))
    if not convergence or convergence[-1].group(1).upper().startswith('NOT'):
        raise RuntimeError('QE final geometry SCF did not report convergence.')
    try:
        forces = parse_pw_forces(text[convergence[-1].end():], natoms)
    except ValueError as exc:
        raise RuntimeError(f'Cannot verify QE final geometry forces: {exc}') from exc
    maximum = float(np.max(np.abs(forces)))
    # Allow rounding of QE's printed Ry/Bohr force components.
    if maximum > max_force + 1e-6:
        raise RuntimeError(
            f'QE final geometry force component {maximum:.6g} eV/Angstrom '
            f'exceeds the requested {max_force:.6g} eV/Angstrom, despite '
            'the earlier BFGS convergence message. Inspect the final SCF, '
            'stress and plane-wave cutoff before using the structure.'
        )
    return maximum


def validate_relaxed_final_stress(text, target_pressure_kbar=0.0, tolerance_kbar=0.5):
    """Recheck the post-BFGS stress for fully variable QE cells.

    The QE 7.4.x default press_conv_thr is 0.5 kbar. A final SCF may
    recalculate plane waves and produce a drastically different stress
    even after the earlier BFGS convergence marker. Check every Cartesian
    component, relative to the requested hydrostatic target pressure.
    Other constrained cell_dofree modes are deliberately excluded by the
    caller because their fixed stress components need not vanish.
    """
    target = float(target_pressure_kbar)
    tolerance = float(tolerance_kbar)
    if not np.isfinite(target) or not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('QE final stress target and tolerance must be finite.')

    convergence = list(re.finditer(
        r'convergence\s+(has\s+been\s+achieved|NOT\s+achieved)',
        text, flags=re.IGNORECASE,
    ))
    if not convergence or convergence[-1].group(1).upper().startswith('NOT'):
        raise RuntimeError('QE final geometry SCF did not report convergence.')
    stress = parse_pw_stress(text[convergence[-1].end():])
    if stress is None:
        raise RuntimeError(
            'Cannot verify QE final variable-cell stress after the last SCF.'
        )
    tensor = np.asarray(stress['stress_tensor_kbar'], dtype=float)
    if tensor.shape != (3, 3) or not np.isfinite(tensor).all():
        raise RuntimeError('QE final stress tensor must be finite and 3x3.')
    deviation = float(np.max(np.abs(tensor + target * np.eye(3))))
    # QE prints the kbar stress to two decimal places.
    if deviation > tolerance + 0.01:
        raise RuntimeError(
            f'QE final variable-cell stress deviation {deviation:.6g} kbar '
            f'exceeds {tolerance:.6g} kbar, despite the earlier BFGS '
            'convergence message. Recheck the plane-wave and density '
            'cutoffs, k-points, and the post-relaxation SCF before using '
            'the relaxed structure.'
        )
    return deviation


def run_pw_forces(input_file, output_file, input_text, natoms, parallel_cores=1):
    """Execute a rendered force SCF in an isolated supercell state directory."""
    input_file, output_file = Path(input_file), Path(output_file)
    input_file.parent.mkdir(parents=True, exist_ok=True)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    input_file.write_text(input_text, encoding='utf-8')
    run_qe_program(input_file=input_file, output_file=output_file,
                   executable='pw.x', launcher=build_qe_launcher(parallel_cores=parallel_cores))
    return read_pw_force_result(output_file, natoms)


def parse_pw_output(output):
    """Parse basic results from pw.x output."""
    output = Path(
        output
    )

    if not output.exists():
        raise FileNotFoundError(
            f"QE output file was not found: {output}"
        )

    text = output.read_text(
        encoding='utf-8',
        errors='replace',
    )
    
    version_match = re.search(
        r'Program\s+PWSCF\s+v\.'
        r'(\d+)\.(\d+)(?:\.(\d+))?',
        text,
        flags=re.IGNORECASE,
    )

    qe_version = None

    if version_match:
        qe_version = tuple(
            int(value)
            for value in version_match.groups()
            if value is not None
        )

    energy_matches = re.findall(
        r'!\s+total energy\s*=\s*'
        r'([-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?)'
        r'\s+Ry',
        text,
        flags=re.IGNORECASE,
    )

    total_energy_ry = None
    total_energy_ev = None

    if energy_matches:
        value = (
            energy_matches[-1]
            .replace('D', 'E')
            .replace('d', 'e')
        )

        total_energy_ry = float(
            value
        )

        total_energy_ev = rydberg_to_ev(
            total_energy_ry
        )
    
    fermi_matches = re.findall(
        r'the\s+Fermi\s+energy\s+is\s+'
        r'([-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?)'
        r'\s+ev',
        text,
        flags=re.IGNORECASE,
    )

    fermi_energy_ev = None

    if fermi_matches:
        value = (
            fermi_matches[-1]
            .replace('D', 'E')
            .replace('d', 'e')
        )

        fermi_energy_ev = float(
            value
        )

    number_pattern = (
        r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)'
        r'(?:[EeDd][-+]?\d+)?'
    )

    band_edge_matches = re.findall(
        r'highest\s+occupied\s*,\s*'
        r'lowest\s+unoccupied\s+level\s*'
        r'\(\s*ev\s*\)\s*:\s*'
        rf'({number_pattern})\s+'
        rf'({number_pattern})',
        text,
        flags=re.IGNORECASE,
    )

    highest_occupied_matches = re.findall(
        r'highest\s+occupied\s+level\s*'
        r'\(\s*ev\s*\)\s*:\s*'
        rf'({number_pattern})',
        text,
        flags=re.IGNORECASE,
    )

    highest_occupied_ev = None
    lowest_unoccupied_ev = None

    if band_edge_matches:
        highest, lowest = (
            band_edge_matches[-1]
        )

        highest_occupied_ev = float(
            highest
            .replace('D', 'E')
            .replace('d', 'e')
        )

        lowest_unoccupied_ev = float(
            lowest
            .replace('D', 'E')
            .replace('d', 'e')
        )

    elif highest_occupied_matches:
        highest = (
            highest_occupied_matches[-1]
        )

        highest_occupied_ev = float(
            highest
            .replace('D', 'E')
            .replace('d', 'e')
        )

    job_done = (
        'JOB DONE.' in text
    )
    stress = parse_pw_stress(
        text
    )

    return {
        'job_done': job_done,
        'qe_version': qe_version,
        'total_energy_ry': total_energy_ry,
        'total_energy_ev': total_energy_ev,
        'fermi_energy_ev': fermi_energy_ev,
        'highest_occupied_ev': highest_occupied_ev,
        'lowest_unoccupied_ev': lowest_unoccupied_ev,
        'pressure_kbar': (
            None
            if stress is None
            else stress['pressure_kbar']
        ),
        'stress_tensor_kbar': (
            None
            if stress is None
            else stress['stress_tensor_kbar']
        ),
    }

def parse_pw_relaxed_structure(
    output,
    reference_atoms,
):
    """Read the final relaxed structure from QE pw.x output."""
    output = Path(
        output
    )

    if not output.exists():
        raise FileNotFoundError(
            f"QE output file was not found: {output}"
        )

    text = output.read_text(
        encoding='utf-8',
        errors='replace',
    )

    coordinate_blocks = re.findall(
        r'Begin\s+final\s+coordinates'
        r'(.*?)'
        r'End\s+final\s+coordinates',
        text,
        flags=(
            re.IGNORECASE
            | re.DOTALL
        ),
    )

    if not coordinate_blocks:
        raise ValueError(
            "No final relaxed coordinates were found "
            f"in the QE output file: {output}"
        )

    block = coordinate_blocks[-1]

    alat_matches = re.findall(
        r'lattice\s+parameter\s+\(alat\)\s*=\s*'
        r'([-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?)'
        r'\s*a\.u\.',
        text,
        flags=re.IGNORECASE,
    )

    alat_angstrom = None

    if alat_matches:
        alat_angstrom = (
            float(
                alat_matches[-1]
                .replace('D', 'E')
                .replace('d', 'e')
            )
            * Bohr
        )

    def find_card(name):
        match = re.search(
            rf'{name}\s*'
            r'(?:\(\s*([^)]+?)\s*\)|([A-Za-z_]+))?'
            r'[^\n]*\n',
            block,
            flags=re.IGNORECASE,
        )

        if match is None:
            return None

        option = (
            match.group(1)
            or match.group(2)
            or 'alat'
        )

        return (
            option.strip().lower(),
            block[match.end():],
        )

    def read_rows(card_text, count):
        rows = []

        for line in card_text.splitlines():
            fields = line.split()

            if not fields:
                continue

            if len(fields) < 4:
                break

            try:
                values = [
                    float(
                        value
                        .replace('D', 'E')
                        .replace('d', 'e')
                    )
                    for value in fields[1:4]
                ]
            except ValueError:
                break

            rows.append(
                (
                    fields[0],
                    values,
                )
            )

            if len(rows) == count:
                break

        if len(rows) != count:
            raise ValueError(
                "QE final coordinate block does not contain "
                f"{count} atomic positions."
            )

        return rows

    atoms = reference_atoms.copy()
    natoms = len(atoms)

    cell_card = find_card(
        'CELL_PARAMETERS'
    )

    if cell_card is not None:
        cell_option, cell_text = cell_card
        cell_rows = []

        for line in cell_text.splitlines():
            fields = line.split()

            if not fields:
                continue

            if len(fields) < 3:
                break

            try:
                row = [
                    float(
                        value
                        .replace('D', 'E')
                        .replace('d', 'e')
                    )
                    for value in fields[:3]
                ]
            except ValueError:
                break

            cell_rows.append(
                row
            )

            if len(cell_rows) == 3:
                break

        if len(cell_rows) != 3:
            raise ValueError(
                "QE final coordinate block does not contain "
                "three cell vectors."
            )

        if cell_option == 'angstrom':
            cell_scale = 1.0

        elif cell_option == 'bohr':
            cell_scale = Bohr

        elif cell_option == 'alat':
            if alat_angstrom is None:
                raise ValueError(
                    "QE alat could not be determined for "
                    "the final cell parameters."
                )

            cell_scale = alat_angstrom

        else:
            raise ValueError(
                "Unsupported QE final cell unit: "
                f"{cell_option}"
            )

        atoms.set_cell(
            [
                [
                    value * cell_scale
                    for value in row
                ]
                for row in cell_rows
            ],
            scale_atoms=False,
        )

    position_card = find_card(
        'ATOMIC_POSITIONS'
    )

    if position_card is None:
        raise ValueError(
            "No ATOMIC_POSITIONS card was found in "
            "the QE final coordinate block."
        )

    position_option, position_text = position_card

    position_rows = read_rows(
        position_text,
        natoms,
    )

    # QE distinguishes magnetic species (e.g. Ag1/Ag2) while ASE Atoms
    # stores chemical elements. Preserve row order and normalize labels only.
    try:
        symbols = [label_to_symbol(label) for label, values in position_rows]
    except KeyError as exc:
        raise ValueError(
            'QE final coordinates contain an invalid atomic species label.'
        ) from exc

    if symbols != atoms.get_chemical_symbols():
        raise ValueError(
            "QE final atom ordering does not match "
            "the input structure."
        )

    coordinates = [
        values
        for symbol, values in position_rows
    ]

    if position_option == 'crystal':
        atoms.set_scaled_positions(
            coordinates
        )

    elif position_option == 'angstrom':
        atoms.set_positions(
            coordinates
        )

    elif position_option == 'bohr':
        atoms.set_positions([
            [
                value * Bohr
                for value in position
            ]
            for position in coordinates
        ])

    elif position_option == 'alat':
        if alat_angstrom is None:
            raise ValueError(
                "QE alat could not be determined for "
                "the final atomic positions."
            )

        atoms.set_positions([
            [
                value * alat_angstrom
                for value in position
            ]
            for position in coordinates
        ])

    else:
        raise ValueError(
            "Unsupported QE final position unit: "
            f"{position_option}"
        )

    return atoms

def resolve_qe_band_reference(result):
    """Resolve the shared energy reference for QE DOS and band outputs."""
    fermi_energy = result.get(
        'fermi_energy_ev'
    )

    if fermi_energy is not None:
        return {
            'energy_ev': float(
                fermi_energy
            ),
            'source': 'fermi',
        }

    highest_occupied = result.get(
        'highest_occupied_ev'
    )

    lowest_unoccupied = result.get(
        'lowest_unoccupied_ev'
    )

    if (
        highest_occupied is not None
        and lowest_unoccupied is not None
    ):
        highest_occupied = float(
            highest_occupied
        )

        lowest_unoccupied = float(
            lowest_unoccupied
        )

        if lowest_unoccupied < highest_occupied:
            raise ValueError(
                "QE lowest unoccupied level is below "
                "the highest occupied level."
            )

        return {
            'energy_ev': (
                highest_occupied
                + lowest_unoccupied
            ) / 2.0,
            'source': 'midgap',
        }

    if highest_occupied is not None:
        return {
            'energy_ev': float(
                highest_occupied
            ),
            'source': 'highest_occupied',
        }

    raise ValueError(
        "QE band reference energy could not be resolved."
    )

def parse_pw_bands_output(output):
    """Parse non-spin or collinear-spin eigenvalues from QE pw.x output."""
    output = Path(
        output
    )

    if not output.exists():
        raise FileNotFoundError(
            f"QE bands output file was not found: {output}"
        )

    text = output.read_text(
        encoding='utf-8',
        errors='replace',
    )

    number_pattern = (
        r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)'
        r'(?:[EeDd][-+]?\d+)?'
    )

    kpoint_pattern = re.compile(
        r'^\s*k\s*=\s*'
        rf'({number_pattern})\s*'
        rf'({number_pattern})\s*'
        rf'({number_pattern})(?=\s|\()',
        flags=re.IGNORECASE,
    )

    bands_pattern = re.compile(
        r'bands\s*\(\s*ev\s*\)\s*:',
        flags=re.IGNORECASE,
    )

    number_line_pattern = re.compile(
        rf'^(?:\s*{number_pattern})+\s*$'
    )

    number_regex = re.compile(
        number_pattern
    )

    def parse_eigenvalue_line(line):
        return [
            float(
                value
                .replace('D', 'E')
                .replace('d', 'e')
            )
            for value in number_regex.findall(
                line
            )
        ]

    def parse_channel(channel_text):
        kpoints = []
        eigenvalues = []

        current_kpoint = None
        current_eigenvalues = None

        for line in channel_text.splitlines():
            kpoint_match = kpoint_pattern.match(
                line
            )

            if kpoint_match:
                if (
                    current_kpoint is not None
                    and current_eigenvalues
                ):
                    kpoints.append(
                        current_kpoint
                    )
                    eigenvalues.append(
                        current_eigenvalues
                    )

                current_kpoint = tuple(
                    float(
                        value
                        .replace('D', 'E')
                        .replace('d', 'e')
                    )
                    for value in kpoint_match.groups()
                )

                current_eigenvalues = None

            bands_match = bands_pattern.search(
                line
            )

            if (
                bands_match
                and current_kpoint is not None
            ):
                current_eigenvalues = []

                remainder = line[
                    bands_match.end():
                ].strip()

                if remainder:
                    current_eigenvalues.extend(
                        parse_eigenvalue_line(
                            remainder
                        )
                    )

                continue

            if current_eigenvalues is None:
                continue

            stripped = line.strip()

            if not stripped:
                if current_eigenvalues:
                    kpoints.append(
                        current_kpoint
                    )
                    eigenvalues.append(
                        current_eigenvalues
                    )

                    current_kpoint = None
                    current_eigenvalues = None

                continue

            if number_line_pattern.fullmatch(
                line
            ):
                current_eigenvalues.extend(
                    parse_eigenvalue_line(
                        stripped
                    )
                )

                continue

            if current_eigenvalues:
                kpoints.append(
                    current_kpoint
                )
                eigenvalues.append(
                    current_eigenvalues
                )

            current_kpoint = None
            current_eigenvalues = None

        if (
            current_kpoint is not None
            and current_eigenvalues
        ):
            kpoints.append(
                current_kpoint
            )
            eigenvalues.append(
                current_eigenvalues
            )

        if not eigenvalues:
            raise ValueError(
                "No QE band eigenvalues were found in "
                f"the output file: {output}"
            )

        band_counts = {
            len(values)
            for values in eigenvalues
        }

        if len(band_counts) != 1:
            raise ValueError(
                "QE band output contains inconsistent "
                "numbers of bands between k-points."
            )

        return {
            'kpoints': kpoints,
            'eigenvalues_ev': eigenvalues,
            'nkpoints': len(kpoints),
            'nbands': len(eigenvalues[0]),
        }

    spin_pattern = re.compile(
        r'^\s*[-=]*\s*SPIN\s+(UP|DOWN)\s*[-=]*\s*$',
        flags=(
            re.IGNORECASE
            | re.MULTILINE
        ),
    )

    spin_markers = list(
        spin_pattern.finditer(
            text
        )
    )

    if not spin_markers:
        channel = parse_channel(
            text
        )

        return {
            'spin_polarized': False,
            'nspins': 1,
            'nkpoints': channel['nkpoints'],
            'nbands': channel['nbands'],
            'kpoints': channel['kpoints'],
            'eigenvalues_ev': [
                channel['eigenvalues_ev']
            ],
        }

    channels = {}

    for index, marker in enumerate(
        spin_markers
    ):
        spin_name = (
            marker.group(1)
            .strip()
            .lower()
        )

        if spin_name in channels:
            raise ValueError(
                "QE band output contains duplicate "
                f"SPIN {spin_name.upper()} sections."
            )

        section_end = (
            spin_markers[index + 1].start()
            if index + 1 < len(spin_markers)
            else len(text)
        )

        channels[spin_name] = parse_channel(
            text[
                marker.end():
                section_end
            ]
        )

    if set(channels) != {
        'up',
        'down',
    }:
        raise ValueError(
            "Spin-polarized QE band output must contain "
            "both SPIN UP and SPIN DOWN sections."
        )

    up = channels['up']
    down = channels['down']

    if up['nkpoints'] != down['nkpoints']:
        raise ValueError(
            "QE spin channels contain different "
            "numbers of k-points."
        )

    if up['nbands'] != down['nbands']:
        raise ValueError(
            "QE spin channels contain different "
            "numbers of bands."
        )

    for up_kpoint, down_kpoint in zip(
        up['kpoints'],
        down['kpoints'],
    ):
        if any(
            abs(up_value - down_value) > 1.0e-10
            for up_value, down_value in zip(
                up_kpoint,
                down_kpoint,
            )
        ):
            raise ValueError(
                "QE spin channels use different "
                "k-point grids."
            )

    return {
        'spin_polarized': True,
        'nspins': 2,
        'nkpoints': up['nkpoints'],
        'nbands': up['nbands'],
        'kpoints': up['kpoints'],
        'eigenvalues_ev': [
            up['eigenvalues_ev'],
            down['eigenvalues_ev'],
        ],
    }

def parse_bands_x_output(
    band_file,
    kpoint_indices=None,
):
    """Parse a non-spin bands.x filband file."""
    band_file = Path(
        band_file
    )

    if not band_file.is_file():
        raise FileNotFoundError(
            f"QE bands.x data file was not found: {band_file}"
        )

    text = band_file.read_text(
        encoding='utf-8',
        errors='replace',
    )

    number_pattern = (
        r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)'
        r'(?:[EeDd][-+]?\d+)?'
    )
    header_pattern = re.compile(
        rf'nbnd\s*=\s*({number_pattern})\s*,?\s*'
        rf'nks\s*=\s*({number_pattern})',
        flags=re.IGNORECASE,
    )

    header_match = header_pattern.search(
        text
    )

    if header_match is None:
        raise ValueError(
            "QE bands.x data file does not contain an "
            "nbnd/nks header."
        )

    try:
        nbands = int(
            float(
                header_match.group(1)
            )
        )
        nkpoints = int(
            float(
                header_match.group(2)
            )
        )
    except (TypeError, ValueError) as error:
        raise ValueError(
            "QE bands.x data file has an invalid nbnd/nks header."
        ) from error

    if nbands <= 0 or nkpoints <= 0:
        raise ValueError(
            "QE bands.x data file must contain positive nbnd and nks."
        )

    number_regex = re.compile(
        number_pattern
    )
    body = text[
        header_match.end():
    ]
    values = [
        float(
            value.replace('D', 'E').replace('d', 'e')
        )
        for value in number_regex.findall(body)
    ]
    values_per_kpoint = 3 + nbands
    expected_values = nkpoints * values_per_kpoint

    if len(values) != expected_values:
        raise ValueError(
            "QE bands.x data file contains "
            f"{len(values)} numeric values, expected "
            f"{expected_values}."
        )

    all_kpoints = []
    all_eigenvalues = []
    cursor = 0

    for _ in range(nkpoints):
        all_kpoints.append(
            tuple(
                values[cursor:cursor + 3]
            )
        )
        cursor += 3
        all_eigenvalues.append(
            values[cursor:cursor + nbands]
        )
        cursor += nbands

    if kpoint_indices is None:
        selected_indices = list(
            range(nkpoints)
        )
    else:
        selected_indices = [
            int(index)
            for index in kpoint_indices
        ]

        if not selected_indices:
            raise ValueError(
                "QE bands.x k-point selection must not be empty."
            )

        if any(
            index < 0 or index >= nkpoints
            for index in selected_indices
        ):
            raise ValueError(
                "QE bands.x k-point selection is out of range."
            )

    return {
        'spin_polarized': False,
        'nspins': 1,
        'nkpoints': len(selected_indices),
        'nbands': nbands,
        'kpoints': [
            all_kpoints[index]
            for index in selected_indices
        ],
        'eigenvalues_ev': [[
            all_eigenvalues[index]
            for index in selected_indices
        ]],
    }

def parse_projwfc_band_file(
    projection_file,
    kpoint_indices=None,
):
    """Parse one QE projwfc.x band-projection file."""
    projection_file = Path(
        projection_file
    )

    if not projection_file.is_file():
        raise FileNotFoundError(
            "QE band projection file was not found: "
            f"{projection_file}"
        )

    lines = projection_file.read_text(
        encoding='utf-8',
        errors='replace',
    ).splitlines()

    line_index = 0

    def next_fields(description):
        nonlocal line_index

        while (
            line_index < len(lines)
            and not lines[line_index].strip()
        ):
            line_index += 1

        if line_index >= len(lines):
            raise ValueError(
                "Unexpected end of QE band projection file "
                f"while reading {description}: "
                f"{projection_file}"
            )

        fields = lines[
            line_index
        ].split()

        line_index += 1

        return fields

    def parse_integer(value):
        return int(
            float(
                value
                .replace('D', 'E')
                .replace('d', 'e')
            )
        )

    def parse_float(value):
        return float(
            value
            .replace('D', 'E')
            .replace('d', 'e')
        )

    def parse_logical(value):
        return (
            value
            .strip()
            .strip('.')
            .upper()
            .startswith('T')
        )

    try:
        grid_fields = next_fields(
            'FFT-grid dimensions'
        )

        if len(grid_fields) < 8:
            raise ValueError(
                "The FFT-grid header must contain "
                "eight integer values."
            )

        natoms = parse_integer(
            grid_fields[6]
        )

        ntypes = parse_integer(
            grid_fields[7]
        )

        lattice_fields = next_fields(
            'lattice information'
        )

        if len(lattice_fields) < 7:
            raise ValueError(
                "The lattice header must contain "
                "ibrav and six celldm values."
            )

        ibrav = parse_integer(
            lattice_fields[0]
        )

        if ibrav == 0:
            for vector_index in range(3):
                vector_fields = next_fields(
                    'lattice vector'
                )

                if len(vector_fields) < 3:
                    raise ValueError(
                        "A QE lattice vector must contain "
                        "three values."
                    )

                for value in vector_fields[:3]:
                    parse_float(
                        value
                    )

        cutoff_fields = next_fields(
            'cutoff information'
        )

        if len(cutoff_fields) < 4:
            raise ValueError(
                "The QE cutoff header is incomplete."
            )

        species = {}

        for species_index in range(
            ntypes
        ):
            species_fields = next_fields(
                'atomic species'
            )

            if len(species_fields) < 2:
                raise ValueError(
                    "A QE atomic-species row is incomplete."
                )

            qe_species_index = parse_integer(
                species_fields[0]
            )

            species[
                qe_species_index
            ] = species_fields[1]

        atom_species = {}

        for atom_index in range(
            natoms
        ):
            atom_fields = next_fields(
                'atomic position'
            )

            if len(atom_fields) < 5:
                raise ValueError(
                    "A QE atomic-position row is incomplete."
                )

            qe_atom_index = parse_integer(
                atom_fields[0]
            )

            qe_species_index = parse_integer(
                atom_fields[4]
            )

            if qe_species_index not in species:
                raise ValueError(
                    "QE band projection file references "
                    "an unknown atomic species."
                )

            atom_species[
                qe_atom_index
            ] = species[
                qe_species_index
            ]

        dimension_fields = next_fields(
            'projection dimensions'
        )

        if len(dimension_fields) < 3:
            raise ValueError(
                "The QE projection-dimension header "
                "is incomplete."
            )

        natomic_states = parse_integer(
            dimension_fields[0]
        )

        nkpoints = parse_integer(
            dimension_fields[1]
        )

        nbands = parse_integer(
            dimension_fields[2]
        )

        if (
            natomic_states <= 0
            or nkpoints <= 0
            or nbands <= 0
        ):
            raise ValueError(
                "QE band projection dimensions "
                "must be positive."
            )

        spin_fields = next_fields(
            'spin flags'
        )

        if len(spin_fields) < 2:
            raise ValueError(
                "The QE projection spin header "
                "is incomplete."
            )

        noncollinear = parse_logical(
            spin_fields[0]
        )

        spin_orbit = parse_logical(
            spin_fields[1]
        )

    except (TypeError, ValueError) as exc:
        if isinstance(exc, ValueError) and str(
            exc
        ).startswith(
            (
                'Unexpected end',
                'The ',
                'A QE ',
                'QE band ',
            )
        ):
            raise

        raise ValueError(
            "Invalid QE band projection header in "
            f"{projection_file}: {exc}"
        ) from exc

    if noncollinear and not spin_orbit:
        raise NotImplementedError(
            "Noncollinear QE band projections without spin-orbit "
            "coupling are not supported."
        )

    orbital_names = {
        0: 's',
        1: 'p',
        2: 'd',
        3: 'f',
    }

    states = []

    for expected_state in range(
        1,
        natomic_states + 1,
    ):
        state_fields = next_fields(
            'atomic-state header'
        )

        expected_state_fields = (
            8
            if spin_orbit
            else 7
        )

        if len(state_fields) < expected_state_fields:
            raise ValueError(
                "A QE atomic-state header must contain at least "
                f"{expected_state_fields} fields."
            )

        try:
            state_index = parse_integer(
                state_fields[0]
            )

            qe_atom_index = parse_integer(
                state_fields[1]
            )

            wfc_index = parse_integer(
                state_fields[4]
            )

            angular_momentum = parse_integer(
                state_fields[5]
            )

            if spin_orbit:
                total_angular_momentum = parse_float(
                    state_fields[6]
                )
                magnetic_component = parse_float(
                    state_fields[7]
                )
            else:
                total_angular_momentum = None
                magnetic_component = parse_integer(
                    state_fields[6]
                )

        except ValueError as exc:
            raise ValueError(
                "Invalid QE atomic-state header in "
                f"{projection_file}: {exc}"
            ) from exc

        if state_index != expected_state:
            raise ValueError(
                "Unexpected QE atomic-state index "
                f"{state_index}; expected {expected_state}."
            )

        if qe_atom_index not in atom_species:
            raise ValueError(
                "QE band projection state references "
                f"unknown atom index {qe_atom_index}."
            )

        if spin_orbit:
            allowed_j = {
                angular_momentum + 0.5,
                abs(angular_momentum - 0.5),
            }

            if not any(
                abs(total_angular_momentum - value) < 1.0e-8
                for value in allowed_j
            ):
                raise ValueError(
                    "QE spin-orbit band projection contains an "
                    "incompatible l and j pair: "
                    f"l={angular_momentum}, "
                    f"j={total_angular_momentum}."
                )

            if (
                not math.isfinite(magnetic_component)
                or abs(magnetic_component)
                > total_angular_momentum + 1.0e-8
                or abs(
                    total_angular_momentum - magnetic_component
                    - round(total_angular_momentum - magnetic_component)
                ) > 1.0e-8
            ):
                raise ValueError(
                    "QE spin-orbit band projection contains an "
                    "invalid m_j value: "
                    f"j={total_angular_momentum}, "
                    f"m_j={magnetic_component}."
                )

        weights = [
            [
                None
                for band_index in range(
                    nbands
                )
            ]
            for kpoint_index in range(
                nkpoints
            )
        ]

        for value_index in range(
            nkpoints * nbands
        ):
            value_fields = next_fields(
                'projection weight'
            )

            if len(value_fields) < 3:
                raise ValueError(
                    "A QE projection-weight row must "
                    "contain three values."
                )

            try:
                raw_kpoint_index = parse_integer(
                    value_fields[0]
                )

                band_index = (
                    parse_integer(
                        value_fields[1]
                    )
                    - 1
                )

                weight = parse_float(
                    value_fields[2]
                )

            except ValueError as exc:
                raise ValueError(
                    "Invalid QE projection weight in "
                    f"{projection_file}: {exc}"
                ) from exc

            if (
                1
                <= raw_kpoint_index
                <= nkpoints
            ):
                kpoint_index = (
                    raw_kpoint_index
                    - 1
                )

            elif (
                nkpoints + 1
                <= raw_kpoint_index
                <= 2 * nkpoints
            ):
                kpoint_index = (
                    raw_kpoint_index
                    - nkpoints
                    - 1
                )

            else:
                raise ValueError(
                    "QE projection k-point index is "
                    f"out of range: {raw_kpoint_index}"
                )

            if not (
                0
                <= band_index
                < nbands
            ):
                raise ValueError(
                    "QE projection band index is "
                    f"out of range: {band_index + 1}"
                )

            if weights[
                kpoint_index
            ][band_index] is not None:
                raise ValueError(
                    "Duplicate QE projection weight for "
                    f"k-point {raw_kpoint_index}, "
                    f"band {band_index + 1}."
                )

            if not math.isfinite(weight) or weight < 0.0:
                raise ValueError(
                    "QE band projection weights must be finite and "
                    "nonnegative."
                )

            weights[
                kpoint_index
            ][band_index] = weight

        if any(
            weight is None
            for kpoint_weights in weights
            for weight in kpoint_weights
        ):
            raise ValueError(
                "QE band projection file contains "
                "incomplete projection weights."
            )

        states.append({
            'state_index': state_index,
            'atom_index': (
                qe_atom_index
                - 1
            ),
            'qe_atom_index': qe_atom_index,
            'symbol': state_fields[2],
            'species': atom_species[
                qe_atom_index
            ],
            'orbital_label': state_fields[3],
            'wfc_index': wfc_index,
            'l': angular_momentum,
            'm': magnetic_component,
            'j': total_angular_momentum,
            'm_j': (
                magnetic_component
                if spin_orbit
                else None
            ),
            'orbital': orbital_names.get(
                angular_momentum,
                f'l={angular_momentum}',
            ),
            'weights': weights,
        })

    if kpoint_indices is None:
        selected_kpoint_indices = list(
            range(nkpoints)
        )
    else:
        try:
            selected_kpoint_indices = [
                int(index)
                for index in kpoint_indices
            ]
        except (TypeError, ValueError) as exc:
            raise TypeError(
                "QE band projection k-point selection must be "
                "an iterable of integer indices."
            ) from exc

        if not selected_kpoint_indices:
            raise ValueError(
                "QE band projection k-point selection must not be empty."
            )

        if any(
            index < 0 or index >= nkpoints
            for index in selected_kpoint_indices
        ):
            raise ValueError(
                "QE band projection k-point selection is out of range."
            )

        for state in states:
            state['weights'] = [
                state['weights'][index]
                for index in selected_kpoint_indices
            ]

        nkpoints = len(
            selected_kpoint_indices
        )

    return {
        'file': projection_file,
        'natoms': natoms,
        'ntypes': ntypes,
        'natomic_states': natomic_states,
        'nkpoints': nkpoints,
        'nbands': nbands,
        'noncollinear': noncollinear,
        'spin_orbit': spin_orbit,
        'kpoint_indices': selected_kpoint_indices,
        'states': states,
    }

def prepare_qe_band_projection_data(
    projection_result,
    projections=None,
):
    """Aggregate QE atomic-state weights for requested projections."""
    natoms = projection_result[
        'natoms'
    ]

    nkpoints = projection_result[
        'nkpoints'
    ]

    nbands = projection_result[
        'nbands'
    ]

    states = projection_result[
        'states'
    ]

    spin_orbit = bool(
        projection_result.get(
            'spin_orbit',
            False,
        )
    )

    if not projections:
        projections = [{
            'atoms': list(
                range(natoms)
            ),
            'orbital': None,
            'color': 'blue',
            'label': 'Total Contribution',
        }]

    allowed_orbitals = {
        's',
        'p',
        'd',
        'f',
    }

    prepared = []

    for projection_index, projection in enumerate(
        projections
    ):
        if not isinstance(
            projection,
            dict,
        ):
            raise TypeError(
                "Each QE band projection must be "
                "a dictionary."
            )

        atom_indices = projection.get(
            'atoms',
            [],
        )

        if not isinstance(
            atom_indices,
            (
                list,
                tuple,
                set,
                range,
            ),
        ):
            raise TypeError(
                "QE band projection 'atoms' must "
                "be a sequence of zero-based indices."
            )

        atom_indices = list(
            atom_indices
        )

        for atom_index in atom_indices:
            if (
                isinstance(
                    atom_index,
                    bool,
                )
                or not isinstance(
                    atom_index,
                    int,
                )
            ):
                raise TypeError(
                    "QE band projection atom indices "
                    "must be integers."
                )

            if not (
                0
                <= atom_index
                < natoms
            ):
                raise ValueError(
                    "QE band projection atom index "
                    f"{atom_index} is out of range for "
                    f"a structure containing {natoms} atoms."
                )

        orbital = projection.get(
            'orbital'
        )

        total_angular_momentum = projection.get(
            'j'
        )

        if orbital is not None:
            if not isinstance(
                orbital,
                str,
            ):
                raise TypeError(
                    "QE band projection 'orbital' must "
                    "be s, p, d, f, or None."
                )

            orbital = orbital.lower()

            if orbital not in allowed_orbitals:
                raise ValueError(
                    "Unsupported QE band projection "
                    f"orbital: {orbital}"
                )

        if total_angular_momentum is not None:
            if isinstance(total_angular_momentum, bool):
                raise TypeError(
                    "QE band projection 'j' must be a half-integer."
                )

            try:
                total_angular_momentum = float(
                    total_angular_momentum
                )
            except (TypeError, ValueError) as exc:
                raise TypeError(
                    "QE band projection 'j' must be a half-integer."
                ) from exc

            if not spin_orbit:
                raise ValueError(
                    "QE band projection 'j' requires SOC_calc = True."
                )

            if orbital is None:
                raise ValueError(
                    "QE band projection 'j' also requires an orbital."
                )

            angular_momentum = 'spdf'.index(
                orbital
            )
            allowed_j = {
                angular_momentum + 0.5,
                abs(angular_momentum - 0.5),
            }

            if not any(
                abs(total_angular_momentum - value) < 1.0e-8
                for value in allowed_j
            ):
                raise ValueError(
                    "Unsupported QE band projection total angular "
                    f"momentum for {orbital}: "
                    f"j={total_angular_momentum}."
                )

        color = projection.get(
            'color',
            'blue',
        )

        label = projection.get(
            'label',
            f"Atoms: {atom_indices}",
        )

        weights = [
            [
                0.0
                for band_index in range(
                    nbands
                )
            ]
            for kpoint_index in range(
                nkpoints
            )
        ]

        selected_state_count = 0
        atom_index_set = set(
            atom_indices
        )

        for state in states:
            state_weights = state[
                'weights'
            ]

            if len(
                state_weights
            ) != nkpoints:
                raise ValueError(
                    "QE band projection state has "
                    "an inconsistent number of k-points."
                )

            if state[
                'atom_index'
            ] not in atom_index_set:
                continue

            if (
                orbital is not None
                and state['orbital'] != orbital
            ):
                continue

            if (
                total_angular_momentum is not None
                and (
                    state.get('j') is None
                    or abs(
                        state['j']
                        - total_angular_momentum
                    ) >= 1.0e-8
                )
            ):
                continue

            selected_state_count += 1

            for kpoint_index in range(
                nkpoints
            ):
                if len(
                    state_weights[
                        kpoint_index
                    ]
                ) != nbands:
                    raise ValueError(
                        "QE band projection state has "
                        "an inconsistent number of bands."
                    )

                for band_index in range(
                    nbands
                ):
                    weights[
                        kpoint_index
                    ][
                        band_index
                    ] += state_weights[
                        kpoint_index
                    ][
                        band_index
                    ]

        if selected_state_count == 0:
            warnings.warn(
                f"QE band projection {projection_index} ({label!r}) matches "
                "no atomic states in projwfc.x output; its weights are zero. "
                "Check the selected atoms, orbital, j, and pseudopotentials.",
                RuntimeWarning,
                stacklevel=2,
            )

        prepared.append({
            'index': projection_index,
            'atoms': atom_indices,
            'orbital': orbital,
            'j': total_angular_momentum,
            'color': color,
            'label': label,
            'selected_state_count': (
                selected_state_count
            ),
            'weights': weights,
        })

    return {
        'natoms': natoms,
        'nkpoints': nkpoints,
        'nbands': nbands,
        'spin_orbit': spin_orbit,
        'projection_basis': (
            'total-angular-momentum'
            if spin_orbit
            else 'orbital'
        ),
        'projections': prepared,
    }

def write_qe_band_projection_csv(
    output_file,
    distances,
    eigenvalues,
    projection_data,
):
    """Export referenced energies and selected weights in long DAT form."""
    nkpoints = projection_data['nkpoints']
    nbands = projection_data['nbands']
    energies = np.asarray(eigenvalues, dtype=float)
    xvalues = np.asarray(distances, dtype=float)
    selections = projection_data['projections']
    weights = [
        np.asarray(selection['weights'], dtype=float)
        for selection in selections
    ]
    if energies.shape != (nkpoints, nbands) or xvalues.shape != (nkpoints,):
        raise ValueError('QE projected-band DAT dimensions are inconsistent.')
    if any(values.shape != energies.shape for values in weights):
        raise ValueError('QE projected-band DAT weight dimensions are inconsistent.')
    if (
        not np.isfinite(energies).all()
        or not np.isfinite(xvalues).all()
        or any(not np.isfinite(values).all() or (values < 0).any()
               for values in weights)
    ):
        raise ValueError('QE projected-band DAT data must be finite with nonnegative weights.')

    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_file.with_name(output_file.name + '.tmp')
    try:
        with temporary.open('w', encoding='utf-8', newline='') as stream:
            writer = DatWriter(stream)
            writer.writerow([
                'kpoint_index', 'band_index', 'distance', 'energy_ev',
                'projection_index', 'label', 'atoms', 'orbital', 'j',
                'projection_basis', 'selected_state_count', 'weight',
            ])
            for kpoint in range(nkpoints):
                for band in range(nbands):
                    for index, selection in enumerate(selections):
                        writer.writerow([
                            kpoint, band, xvalues[kpoint], energies[kpoint, band],
                            selection['index'], selection['label'],
                            ';'.join(str(atom) for atom in selection['atoms']),
                            selection['orbital'], selection.get('j'),
                            projection_data.get('projection_basis', 'orbital'),
                            selection.get('selected_state_count'),
                            weights[index][kpoint, band],
                        ])
        temporary.replace(output_file)
    finally:
        temporary.unlink(missing_ok=True)
    return output_file


def prepare_qe_band_data(
    bands,
    band_path,
    reference_energy,
):
    """Prepare non-spin or collinear-spin QE band data."""
    spin_polarized = bool(
        bands.get(
            'spin_polarized',
            False,
        )
    )

    nspins = int(
        bands.get(
            'nspins',
            0,
        )
    )

    expected_nspins = (
        2
        if spin_polarized
        else 1
    )

    if nspins != expected_nspins:
        raise ValueError(
            "QE band spin metadata is inconsistent."
        )

    nkpoints = int(
        bands['nkpoints']
    )

    nbands = int(
        bands['nbands']
    )

    eigenvalues_by_spin = bands[
        'eigenvalues_ev'
    ]

    if len(eigenvalues_by_spin) != nspins:
        raise ValueError(
            "QE band data does not contain the reported "
            "number of spin channels."
        )

    for eigenvalues in eigenvalues_by_spin:
        if len(eigenvalues) != nkpoints:
            raise ValueError(
                "QE band eigenvalue count does not match "
                "the reported number of k-points."
            )

        if any(
            len(values) != nbands
            for values in eigenvalues
        ):
            raise ValueError(
                "QE band eigenvalue rows do not match "
                "the reported number of bands."
            )

    distances = [
        float(value)
        for value in band_path[
            'distances'
        ]
    ]

    if len(distances) != nkpoints:
        raise ValueError(
            "QE band-path distances do not match "
            "the number of parsed k-points."
        )

    special_distances = [
        float(value)
        for value in band_path[
            'special_distances'
        ]
    ]

    labels = list(
        band_path[
            'labels'
        ]
    )

    if len(special_distances) != len(labels):
        raise ValueError(
            "QE band-path labels and special-point "
            "distances do not match."
        )

    reference_energy = float(
        reference_energy
    )

    shifted_by_spin = [
        [
            [
                float(value)
                - reference_energy
                for value in values
            ]
            for values in eigenvalues
        ]
        for eigenvalues in eigenvalues_by_spin
    ]

    return {
        'spin_polarized': spin_polarized,
        'nspins': nspins,
        'nkpoints': nkpoints,
        'nbands': nbands,
        'distances': distances,
        'special_distances': special_distances,
        'labels': labels,
        'reference_energy_ev': reference_energy,
        'eigenvalues_by_spin_ev': shifted_by_spin,
        'eigenvalues_ev': (
            shifted_by_spin[0]
            if not spin_polarized
            else None
        ),
        'eigenvalues_up_ev': (
            shifted_by_spin[0]
            if spin_polarized
            else None
        ),
        'eigenvalues_down_ev': (
            shifted_by_spin[1]
            if spin_polarized
            else None
        ),
    }

def parse_dos_output(dos_file):
    """Parse non-spin or collinear-spin QE dos.x data."""
    dos_file = Path(
        dos_file
    )

    if not dos_file.is_file():
        raise FileNotFoundError(
            f"QE DOS data file was not found: {dos_file}"
        )

    energies = []
    dos_values = []
    dos_up = []
    dos_down = []
    integrated_dos = []

    spin_polarized = None

    with dos_file.open(
        'r',
        encoding='utf-8',
        errors='replace',
    ) as fd:
        for line in fd:
            stripped = line.strip()

            if not stripped:
                continue

            if stripped.startswith('#'):
                continue

            parts = stripped.split()

            if len(parts) < 3:
                continue

            try:
                values = [
                    float(
                        value
                        .replace('D', 'E')
                        .replace('d', 'e')
                    )
                    for value in parts
                ]
            except ValueError:
                continue

            row_is_spin_polarized = (
                len(values) >= 4
            )

            if spin_polarized is None:
                spin_polarized = (
                    row_is_spin_polarized
                )

            elif (
                row_is_spin_polarized
                != spin_polarized
            ):
                raise ValueError(
                    "QE DOS data contains inconsistent "
                    "spin column counts."
                )

            energies.append(
                values[0]
            )

            if spin_polarized:
                up_value = values[1]
                down_value = values[2]

                dos_up.append(
                    up_value
                )

                dos_down.append(
                    down_value
                )

                dos_values.append(
                    up_value
                    + down_value
                )

                integrated_dos.append(
                    values[3]
                )

            else:
                dos_values.append(
                    values[1]
                )

                integrated_dos.append(
                    values[2]
                )

    if not energies:
        raise ValueError(
            f"No DOS data could be parsed from '{dos_file}'."
        )

    return {
        'energies_ev': energies,
        'dos': dos_values,
        'dos_up': (
            dos_up
            if spin_polarized
            else None
        ),
        'dos_down': (
            dos_down
            if spin_polarized
            else None
        ),
        'integrated_dos': integrated_dos,
        'spin_polarized': spin_polarized,
        'npoints': len(energies),
    }

def parse_projwfc_pdos_file(pdos_file):
    """Parse one scalar, collinear-spin, or spin-orbit QE PDOS file."""
    pdos_file = Path(
        pdos_file
    )

    if not pdos_file.is_file():
        raise FileNotFoundError(
            f"QE PDOS data file was not found: {pdos_file}"
        )

    name = pdos_file.name

    match = re.search(
        r'\.pdos_atm#(\d+)\(([^)]+)\)_wfc#(\d+)'
        r'\(([spdf])(?:_j(\d+(?:\.\d+)?))?\)$',
        name,
    )

    if match is None:
        raise ValueError(
            f"Unsupported QE PDOS filename: {name}"
        )

    atom_index = int(
        match.group(1)
    )

    symbol = match.group(2)

    wfc_index = int(
        match.group(3)
    )

    orbital = match.group(4)

    total_angular_momentum = (
        float(match.group(5))
        if match.group(5) is not None
        else None
    )

    spin_orbit = total_angular_momentum is not None

    component_names = {
        's': [
            's',
        ],
        'p': [
            'pz',
            'px',
            'py',
        ],
        'd': [
            'd3z2_r2',
            'dxz',
            'dyz',
            'dx2_y2',
            'dxy',
        ],
    }

    if spin_orbit:
        angular_momentum = 'spdf'.index(orbital)
        allowed_j = {
            angular_momentum + 0.5,
            abs(angular_momentum - 0.5),
        }

        if not any(
            abs(total_angular_momentum - value) < 1.0e-8
            for value in allowed_j
        ):
            raise ValueError(
                'QE SOC PDOS filename contains an invalid total '
                f'angular momentum: {name}'
            )

        component_count = int(
            round(2.0 * total_angular_momentum + 1.0)
        )
        names = [
            f'j_component_{index}'
            for index in range(1, component_count + 1)
        ]

    elif orbital not in component_names:
        raise NotImplementedError(
            "QE PDOS parsing currently supports "
            "s, p, and d orbitals only."
        )

    else:
        names = component_names[
            orbital
        ]

    nonspin_columns = (
        2
        + len(names)
    )

    spin_columns = (
        3
        + 2 * len(names)
    )

    energies = []
    ldos = []
    ldos_up = []
    ldos_down = []

    components = {
        name: []
        for name in names
    }

    components_up = {
        name: []
        for name in names
    }

    components_down = {
        name: []
        for name in names
    }

    spin_polarized = None

    with pdos_file.open(
        'r',
        encoding='utf-8',
        errors='replace',
    ) as fd:
        for line in fd:
            stripped = line.strip()

            if not stripped:
                continue

            if stripped.startswith('#'):
                continue

            parts = stripped.split()

            try:
                values = [
                    float(
                        value
                        .replace('D', 'E')
                        .replace('d', 'e')
                    )
                    for value in parts
                ]
            except ValueError:
                continue

            if spin_orbit and len(values) == nonspin_columns:
                row_is_spin_polarized = False

            elif spin_orbit:
                continue

            elif len(values) == nonspin_columns:
                row_is_spin_polarized = False

            elif len(values) == spin_columns:
                row_is_spin_polarized = True

            else:
                continue

            if spin_polarized is None:
                spin_polarized = (
                    row_is_spin_polarized
                )

            elif (
                row_is_spin_polarized
                != spin_polarized
            ):
                raise ValueError(
                    "QE PDOS data contains inconsistent "
                    "spin column counts."
                )

            energies.append(
                values[0]
            )

            if spin_polarized:
                up_value = values[1]
                down_value = values[2]

                ldos_up.append(
                    up_value
                )

                ldos_down.append(
                    down_value
                )

                ldos.append(
                    up_value
                    + down_value
                )

                for index, component_name in enumerate(
                    names
                ):
                    component_up = values[
                        3 + 2 * index
                    ]

                    component_down = values[
                        4 + 2 * index
                    ]

                    components_up[
                        component_name
                    ].append(
                        component_up
                    )

                    components_down[
                        component_name
                    ].append(
                        component_down
                    )

                    components[
                        component_name
                    ].append(
                        component_up
                        + component_down
                    )

            else:
                ldos.append(
                    values[1]
                )

                for index, component_name in enumerate(
                    names
                ):
                    components[
                        component_name
                    ].append(
                        values[index + 2]
                    )

    if not energies:
        raise ValueError(
            f"No PDOS data could be parsed from '{pdos_file}'."
        )

    return {
        'atom_index': atom_index,
        'symbol': symbol,
        'wfc_index': wfc_index,
        'orbital': orbital,
        'spin_orbit': spin_orbit,
        'total_angular_momentum': total_angular_momentum,
        'energies_ev': energies,
        'ldos': ldos,
        'ldos_up': (
            ldos_up
            if spin_polarized
            else None
        ),
        'ldos_down': (
            ldos_down
            if spin_polarized
            else None
        ),
        'components': components,
        'components_up': (
            components_up
            if spin_polarized
            else None
        ),
        'components_down': (
            components_down
            if spin_polarized
            else None
        ),
        'spin_polarized': spin_polarized,
        'npoints': len(energies),
    }

def aggregate_projwfc_pdos(pdos_prefix):
    """Aggregate scalar, collinear-spin, or spin-orbit QE PDOS files."""
    pdos_prefix = Path(
        pdos_prefix
    )

    pattern = (
        pdos_prefix.name
        + '.pdos_atm#*'
    )

    pdos_files = sorted(
        pdos_prefix.parent.glob(
            pattern
        )
    )

    if not pdos_files:
        raise FileNotFoundError(
            "No Quantum ESPRESSO orbital PDOS files were found "
            f"for prefix: {pdos_prefix}"
        )

    energies = None

    totals = {
        's': None,
        'p': None,
        'd': None,
        'f': None,
    }

    components = {
        'pz': None,
        'px': None,
        'py': None,
        'd3z2_r2': None,
        'dxz': None,
        'dyz': None,
        'dx2_y2': None,
        'dxy': None,
    }

    j_totals = {}

    parsed_files = []

    for pdos_file in pdos_files:
        parsed = parse_projwfc_pdos_file(
            pdos_file
        )

        parsed_files.append(
            parsed
        )

        file_energies = parsed[
            'energies_ev'
        ]

        if energies is None:
            energies = list(
                file_energies
            )

            npoints = len(
                energies
            )

            for orbital in totals:
                totals[orbital] = [
                    0.0
                ] * npoints

            for component in components:
                components[component] = [
                    0.0
                ] * npoints

        else:
            if len(file_energies) != len(energies):
                raise ValueError(
                    "QE PDOS files do not use the same "
                    "number of energy points."
                )

            for reference, value in zip(
                energies,
                file_energies,
            ):
                if abs(reference - value) > 1.0e-8:
                    raise ValueError(
                        "QE PDOS files do not use the same "
                        "energy grid."
                    )

        orbital = parsed[
            'orbital'
        ]

        if orbital == 'f' and not parsed['spin_orbit']:
            raise NotImplementedError(
                "QE f-orbital PDOS aggregation is not "
                "implemented yet."
            )

        for index, value in enumerate(
            parsed['ldos']
        ):
            totals[
                orbital
            ][index] += value

        if parsed['spin_orbit']:
            j_label = (
                f"{orbital}_j"
                f"{parsed['total_angular_momentum']:.1f}"
            )
            if j_label not in j_totals:
                j_totals[j_label] = [
                    0.0
                ] * len(energies)

            for index, value in enumerate(parsed['ldos']):
                j_totals[j_label][index] += value

        for component_name, values in (
            parsed['components'].items()
        ):
            if parsed['spin_orbit']:
                continue

            if orbital == 's' and component_name == 's':
                continue

            if component_name not in components:
                raise ValueError(
                    "Unexpected QE PDOS component: "
                    f"{component_name}"
                )

            for index, value in enumerate(
                values
            ):
                components[
                    component_name
                ][index] += value

    total_projected = []

    for index in range(
        len(energies)
    ):
        total_projected.append(
            totals['s'][index]
            + totals['p'][index]
            + totals['d'][index]
            + totals['f'][index]
        )
    
    spin_modes = {
        parsed['spin_polarized']
        for parsed in parsed_files
    }

    if len(spin_modes) != 1:
        raise ValueError(
            "QE PDOS files contain inconsistent "
            "spin configurations."
        )

    spin_polarized = (
        spin_modes.pop()
    )

    spin_orbit_modes = {
        parsed['spin_orbit']
        for parsed in parsed_files
    }

    if len(spin_orbit_modes) != 1:
        raise ValueError(
            'QE PDOS files mix scalar and spin-orbit projections.'
        )

    spin_orbit = spin_orbit_modes.pop()

    if spin_orbit and spin_polarized:
        raise ValueError(
            'QE spin-orbit PDOS cannot contain collinear spin channels.'
        )

    spin_up = None
    spin_down = None

    if spin_polarized:
        spin_totals_up = {
            orbital: [0.0] * len(energies)
            for orbital in totals
        }

        spin_totals_down = {
            orbital: [0.0] * len(energies)
            for orbital in totals
        }

        spin_components_up = {
            component: [0.0] * len(energies)
            for component in components
        }

        spin_components_down = {
            component: [0.0] * len(energies)
            for component in components
        }

        for parsed in parsed_files:
            orbital = parsed[
                'orbital'
            ]

            for index, value in enumerate(
                parsed['ldos_up']
            ):
                spin_totals_up[
                    orbital
                ][index] += value

            for index, value in enumerate(
                parsed['ldos_down']
            ):
                spin_totals_down[
                    orbital
                ][index] += value

            channel_components = (
                (
                    parsed['components_up'],
                    spin_components_up,
                ),
                (
                    parsed['components_down'],
                    spin_components_down,
                ),
            )

            for source, target in channel_components:
                for component_name, values in (
                    source.items()
                ):
                    if (
                        orbital == 's'
                        and component_name == 's'
                    ):
                        continue

                    if component_name not in target:
                        raise ValueError(
                            "Unexpected QE PDOS component: "
                            f"{component_name}"
                        )

                    for index, value in enumerate(
                        values
                    ):
                        target[
                            component_name
                        ][index] += value

        def build_spin_projection(
            spin_totals,
            spin_components,
        ):
            projected = []

            for index in range(
                len(energies)
            ):
                projected.append(
                    spin_totals['s'][index]
                    + spin_totals['p'][index]
                    + spin_totals['d'][index]
                    + spin_totals['f'][index]
                )

            return {
                's_total': spin_totals['s'],
                'p_total': spin_totals['p'],
                'pz': spin_components['pz'],
                'px': spin_components['px'],
                'py': spin_components['py'],
                'd_total': spin_totals['d'],
                'd3z2_r2': spin_components[
                    'd3z2_r2'
                ],
                'dxz': spin_components['dxz'],
                'dyz': spin_components['dyz'],
                'dx2_y2': spin_components[
                    'dx2_y2'
                ],
                'dxy': spin_components['dxy'],
                'f_total': spin_totals['f'],
                'total': projected,
            }

        spin_up = build_spin_projection(
            spin_totals_up,
            spin_components_up,
        )

        spin_down = build_spin_projection(
            spin_totals_down,
            spin_components_down,
        )

    return {
        'energies_ev': energies,
        's_total': totals['s'],
        'p_total': totals['p'],
        'pz': components['pz'],
        'px': components['px'],
        'py': components['py'],
        'd_total': totals['d'],
        'd3z2_r2': components['d3z2_r2'],
        'dxz': components['dxz'],
        'dyz': components['dyz'],
        'dx2_y2': components['dx2_y2'],
        'dxy': components['dxy'],
        'f_total': totals['f'],
        'total': total_projected,
        'files': pdos_files,
        'parsed_files': parsed_files,
        'npoints': len(energies),
        'spin_polarized': spin_polarized,
        'spin_orbit': spin_orbit,
        'j_totals': j_totals,
        'spin_up': spin_up,
        'spin_down': spin_down,
    }

def run_ph(
    input_file,
    output_file,
    state_dir,
    fildyn,
    qpoint_grid,
    tr2_ph=1.0e-12,
    parallel_cores=1,
    executable='ph.x',
    prefix='nanoworks',
):
    """Render, execute, and validate one QE ph.x grid calculation."""
    input_file = Path(input_file)
    output_file = Path(output_file)
    state_dir = Path(state_dir)
    fildyn = Path(fildyn)

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE ground-state directory is required "
            f"for ph.x: {state_dir}"
        )

    # Check the actual restart as well as the input configuration. A user
    # can disable Hubbard_U in the input while retaining an older U state.
    schema_file = state_dir / f'{prefix}.save' / 'data-file-schema.xml'
    try:
        root = ET.parse(schema_file).getroot()
    except ET.ParseError as exc:
        raise ValueError(f'QE state schema is not valid XML: {schema_file}') from exc
    for element in root.iter():
        if str(element.tag).rsplit('}', 1)[-1].lower() == 'dftu':
            raise NotImplementedError(
                'Nanoworks QE phonons do not support Hubbard-U saved states: '
                'QE 7.4.1 ph.x requires atomic projectors, while Nanoworks '
                'uses ortho-atomic projectors. Use GPAW phonons with U.'
            )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_ph_input(
        prefix=prefix,
        outdir=state_dir,
        fildyn=fildyn,
        qpoint_grid=qpoint_grid,
        tr2_ph=tr2_ph,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    fildyn.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_qe_auxiliary_output(
        output_file,
        expected_program='PHONON',
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO ph.x finished without a "
            f"'JOB DONE.' marker. See '{output_file}'."
        )

    grid_file = Path(
        str(fildyn) + '0'
    )

    if not grid_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO ph.x did not produce the q-grid "
            f"metadata file: {grid_file}"
        )

    dynamical_matrix_files = sorted(
        path
        for path in fildyn.parent.glob(
            fildyn.name + '*'
        )
        if path.is_file() and path != grid_file
    )

    if not dynamical_matrix_files:
        raise RuntimeError(
            "Quantum ESPRESSO ph.x did not produce any "
            "dynamical-matrix files for the requested q-grid."
        )

    _record_qe_state_version(result, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'fildyn': fildyn,
        'grid_file': grid_file,
        'dynamical_matrix_files': dynamical_matrix_files,
        'execution': execution,
        'result': result,
    }


def run_q2r(
    input_file,
    output_file,
    fildyn,
    flfrc,
    zasr='no',
    parallel_cores=1,
    executable='q2r.x',
):
    """Render, execute, and validate one QE q2r.x calculation."""
    input_file = Path(input_file)
    output_file = Path(output_file)
    fildyn = Path(fildyn)
    flfrc = Path(flfrc)

    grid_file = Path(
        str(fildyn) + '0'
    )

    if not grid_file.is_file():
        raise FileNotFoundError(
            "QE q2r.x requires the ph.x q-grid metadata file: "
            f"{grid_file}"
        )

    input_text = render_q2r_input(
        fildyn=fildyn,
        flfrc=flfrc,
        zasr=zasr,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    flfrc.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_qe_auxiliary_output(
        output_file,
        expected_program='Q2R',
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO q2r.x finished without a "
            f"'JOB DONE.' marker. See '{output_file}'."
        )

    if not flfrc.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO q2r.x did not produce the "
            f"real-space force-constant file: {flfrc}"
        )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'fildyn': fildyn,
        'grid_file': grid_file,
        'flfrc': flfrc,
        'execution': execution,
        'result': result,
    }


def run_matdyn_band(
    input_file,
    output_file,
    flfrc,
    flfrq,
    band_path,
    acoustic_sum_rule=True,
    parallel_cores=1,
    executable='matdyn.x',
):
    """Render, execute, and validate a QE phonon band calculation."""
    input_file = Path(input_file)
    output_file = Path(output_file)
    flfrc = Path(flfrc)
    flfrq = Path(flfrq)

    if not flfrc.is_file():
        raise FileNotFoundError(
            "QE matdyn.x requires a real-space force-constant "
            f"file: {flfrc}"
        )

    input_text = render_matdyn_band_input(
        flfrc=flfrc,
        flfrq=flfrq,
        band_path=band_path,
        acoustic_sum_rule=acoustic_sum_rule,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    flfrq.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_qe_auxiliary_output(
        output_file,
        expected_program='MATDYN',
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO matdyn.x phonon band calculation "
            "finished without a 'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    if not flfrq.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO matdyn.x did not produce the "
            f"phonon frequency file: {flfrq}"
        )

    frequencies = parse_matdyn_frequency_file(
        flfrq
    )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'flfrc': flfrc,
        'flfrq': flfrq,
        'band_path': band_path,
        'frequencies': frequencies,
        'execution': execution,
        'result': result,
    }


def run_matdyn_dos(
    input_file,
    output_file,
    flfrc,
    fldos,
    qpoint_grid,
    acoustic_sum_rule=True,
    parallel_cores=1,
    executable='matdyn.x',
):
    """Render, execute, and validate a QE phonon DOS calculation."""
    input_file = Path(input_file)
    output_file = Path(output_file)
    flfrc = Path(flfrc)
    fldos = Path(fldos)
    qpoint_grid = tuple(qpoint_grid)

    if not flfrc.is_file():
        raise FileNotFoundError(
            "QE matdyn.x requires a real-space force-constant "
            f"file: {flfrc}"
        )

    input_text = render_matdyn_dos_input(
        flfrc=flfrc,
        fldos=fldos,
        qpoint_grid=qpoint_grid,
        acoustic_sum_rule=acoustic_sum_rule,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    fldos.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_qe_auxiliary_output(
        output_file,
        expected_program='MATDYN',
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO matdyn.x phonon DOS calculation "
            "finished without a 'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    if not fldos.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO matdyn.x did not produce the "
            f"phonon DOS file: {fldos}"
        )

    dos = parse_matdyn_dos_file(
        fldos
    )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'flfrc': flfrc,
        'fldos': fldos,
        'qpoint_grid': qpoint_grid,
        'dos': dos,
        'execution': execution,
        'result': result,
    }


def run_thermo_pw_elastic(
    atoms,
    input_file,
    output_file,
    work_dir,
    state_dir,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    kpoint_density=None,
    kpoint_size=(5, 5, 5),
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    parallel_cores=1,
    executable='thermo_pw.x',
    prefix='nanoworks',
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
    elastic_dimensionality='auto',
    elastic_normal_axis='z',
):
    """Render and run the supported thermo_pw elastic workflow."""
    input_file = Path(input_file).expanduser().resolve()
    output_file = Path(output_file).expanduser().resolve()
    work_dir = Path(work_dir).expanduser().resolve()
    state_dir = Path(state_dir).expanduser().resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    state_dir.mkdir(parents=True, exist_ok=True)

    mesh = resolve_qe_kpoint_size(
        atoms,
        density=kpoint_density,
        size=kpoint_size,
    )
    occupation_settings = resolve_qe_occupation(occupation)
    input_text = render_scf_input(
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_size=mesh,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupation_settings['occupations'],
        smearing=occupation_settings['smearing'],
        width_ev=occupation_settings['width_ev'],
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=state_dir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
    )
    input_file.parent.mkdir(parents=True, exist_ok=True)
    input_file.write_text(input_text, encoding='utf-8')
    control_file = work_dir / 'thermo_control'
    control_file.write_text(render_thermo_control(), encoding='utf-8')

    execution = run_thermo_pw_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=build_qe_launcher(parallel_cores=parallel_cores),
        cwd=work_dir,
    )
    result = parse_thermo_pw_elastic_output(output_file)

    try:
        validate_qe_version(result['qe_version'])
    except ValueError as exc:
        raise RuntimeError(f"{exc} See '{output_file}'.") from exc

    if not result['job_done']:
        raise RuntimeError(
            "thermo_pw finished without a 'JOB DONE.' marker. "
            + (
                f"Diagnostic: {result['error_message']}. "
                if result['error_message']
                else ''
            )
            + f"See '{output_file}'."
        )
    if result['elastic_tensor_gpa'] is None:
        raise RuntimeError(
            "thermo_pw did not print a complete 6x6 elastic tensor. "
            f"See '{output_file}'."
        )

    if not result['moduli_complete']:
        warnings.warn(
            'thermo_pw did not print complete elastic moduli for: '
            + ', '.join(result['incomplete_moduli'])
            + '. The elastic tensor and available properties will be '
            'retained.',
            RuntimeWarning,
            stacklevel=2,
        )

    elastic_data_files = find_thermo_pw_elastic_data_files(work_dir)

    if not elastic_data_files:
        raise RuntimeError(
            'thermo_pw did not create its canonical elastic-constant '
            f"data file under '{work_dir / 'elastic_constants'}'. "
            f"See '{output_file}'."
        )

    dimensionality = resolve_elastic_dimensionality(
        atoms,
        dimensionality=elastic_dimensionality,
        normal_axis=elastic_normal_axis,
    )
    two_dimensional_properties = None

    if dimensionality['resolved'] == '2D':
        two_dimensional_properties = calculate_2d_elastic_properties(
            result['elastic_tensor_gpa'],
            dimensionality['cell_length_angstrom'],
            normal_axis=dimensionality['normal_axis'],
        )

    stability = analyze_elastic_stability(
        result['elastic_tensor_gpa'],
        dimensionality=dimensionality['resolved'],
        stiffness_2d_n_per_m=(
            two_dimensional_properties['stiffness_n_per_m']
            if two_dimensional_properties is not None
            else None
        ),
    )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'control_file': control_file,
        'work_dir': work_dir,
        'state_dir': state_dir,
        'kpoint_size': mesh,
        'thermo_pw_supported_version': THERMO_PW_SUPPORTED_VERSION,
        'elastic_dimensionality': dimensionality,
        'two_dimensional_properties': two_dimensional_properties,
        'elastic_stability': stability,
        'elastic_data_files': elastic_data_files,
        'execution': execution,
        'result': result,
    }


def run_scf(
    atoms,
    input_file,
    output_file,
    state_dir,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    kpoint_density=None,
    kpoint_size=(5, 5, 5),
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    parallel_cores=1,
    executable='pw.x',
    prefix='nanoworks',
    exx_additional_kpoints=None,
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
    calculate_stress=False,
):
    """Render, execute, and parse one QE pw.x SCF calculation."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    state_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    mesh = resolve_qe_kpoint_size(
        atoms,
        density=kpoint_density,
        size=kpoint_size,
    )

    occupation_settings = (
        resolve_qe_occupation(
            occupation
        )
    )

    input_text = render_scf_input(
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        calculate_stress=calculate_stress,
        kpoint_size=mesh,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        exx_additional_kpoints=exx_additional_kpoints,
        occupations=occupation_settings['occupations'],
        smearing=occupation_settings['smearing'],
        width_ev=occupation_settings['width_ev'],
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=state_dir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_pw_output(
        output_file
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO finished without a "
            "'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'kpoint_size': mesh,
        'execution': execution,
        'result': result,
    }

def run_relax(
    atoms,
    input_file,
    output_file,
    state_dir,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    optimizer,
    max_force,
    max_step,
    relax_cell,
    max_steps=100,
    hydrostatic_pressure=0.0,
    fix_symmetry=False,
    kpoint_density=None,
    kpoint_size=(5, 5, 5),
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    parallel_cores=1,
    executable='pw.x',
    prefix='nanoworks',
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Render, execute, and parse one QE geometry optimization."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    state_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    mesh = resolve_qe_kpoint_size(
        atoms,
        density=kpoint_density,
        size=kpoint_size,
    )

    occupation_settings = resolve_qe_occupation(
        occupation
    )

    relaxation_settings = resolve_qe_relaxation_settings(
        optimizer=optimizer,
        max_force=max_force,
        max_step=max_step,
        relax_cell=relax_cell,
        max_steps=max_steps,
        hydrostatic_pressure=hydrostatic_pressure,
        fix_symmetry=fix_symmetry,
        atoms=atoms,
    )

    input_text = render_pw_input(
        calculation=relaxation_settings['calculation'],
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_size=mesh,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupation_settings['occupations'],
        smearing=occupation_settings['smearing'],
        width_ev=occupation_settings['width_ev'],
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=state_dir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
        relaxation_settings=relaxation_settings,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_pw_output(
        output_file
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO geometry optimization finished "
            "without a 'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    output_text = output_file.read_text(
        encoding='utf-8',
        errors='replace',
    )

    geometry_converged = bool(
        re.search(
            r'bfgs\s+converged\s+in',
            output_text,
            flags=re.IGNORECASE,
        )
    )

    if not geometry_converged:
        raise RuntimeError(
            "Quantum ESPRESSO geometry optimization did not "
            "report BFGS convergence. "
            f"See '{output_file}'."
        )

    final_max_force = validate_relaxed_final_forces(
        output_text, len(atoms), max_force,
    )

    final_max_stress_deviation = None
    if (relaxation_settings['calculation'] == 'vc-relax'
            and relaxation_settings['cell']['cell_dofree'] == 'all'):
        final_max_stress_deviation = validate_relaxed_final_stress(
            output_text,
            target_pressure_kbar=relaxation_settings['cell']['press'],
        )

    relaxed_atoms = parse_pw_relaxed_structure(
        output_file,
        atoms,
    )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'kpoint_size': mesh,
        'calculation': relaxation_settings['calculation'],
        'relaxation_settings': relaxation_settings,
        'execution': execution,
        'result': result,
        'geometry_converged': geometry_converged,
        'final_max_force_component_ev_angstrom': final_max_force,
        'final_max_stress_deviation_kbar': final_max_stress_deviation,
        'atoms': relaxed_atoms,
    }

def run_nscf(
    atoms,
    input_file,
    output_file,
    state_dir,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    kpoint_density=None,
    kpoint_size=(5, 5, 5),
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    nosym=False,
    parallel_cores=1,
    executable='pw.x',
    prefix='nanoworks',
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
    noinv=False,
):
    """Render, execute, and parse one QE pw.x NSCF calculation."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE ground-state result is required "
            f"for the NSCF calculation: {state_dir}"
        )

    validate_qe_state_spin_orbit(
        state_dir,
        expected=spin_orbit,
        prefix=prefix,
    )

    mesh = resolve_qe_kpoint_size(
        atoms,
        density=kpoint_density,
        size=kpoint_size,
    )

    occupation_settings = (
        resolve_qe_occupation(
            occupation
        )
    )

    nbands = resolve_qe_stage_nbands(nbands, state_dir, prefix=prefix)

    input_text = render_nscf_input(
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_size=mesh,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupation_settings['occupations'],
        smearing=occupation_settings['smearing'],
        width_ev=occupation_settings['width_ev'],
        nosym=nosym,
        noinv=noinv,
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=state_dir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_pw_output(
        output_file
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO NSCF calculation finished without a "
            "'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'kpoint_size': mesh,
        'execution': execution,
        'result': result,
    }

def run_bands(
    atoms,
    input_file,
    output_file,
    state_dir,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    band_path,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    spin_orbit=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='PBE',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    parallel_cores=1,
    executable='pw.x',
    prefix='nanoworks',
    projected_band=False,
    projections=None,
    projection_input_file=None,
    projection_output_file=None,
    projection_prefix=None,
    projection_executable='projwfc.x',
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Render, execute, and parse one QE pw.x bands calculation."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE ground-state result is required "
            f"for the bands calculation: {state_dir}"
        )

    validate_qe_state_spin_orbit(
        state_dir,
        expected=spin_orbit,
        prefix=prefix,
    )

    occupation_settings = (
        resolve_qe_occupation(
            occupation
        )
    )

    nbands = resolve_qe_stage_nbands(nbands, state_dir, prefix=prefix)

    input_text = render_bands_input(
        atoms=atoms,
        pseudopotentials=pseudopotentials,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        band_path=band_path,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        spin_orbit=spin_orbit,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupations=occupation_settings['occupations'],
        smearing=occupation_settings['smearing'],
        width_ev=occupation_settings['width_ev'],
        prefix=prefix,
        pseudo_dir=pseudo_dir,
        outdir=state_dir,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_pw_output(
        output_file
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO bands calculation finished without a "
            "'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    bands = parse_pw_bands_output(
        output_file
    )

    requested_npoints = int(
        band_path['npoints']
    )

    if bands['nkpoints'] != requested_npoints:
        raise RuntimeError(
            "Quantum ESPRESSO bands output contains "
            f"{bands['nkpoints']} k-points, but "
            f"{requested_npoints} were requested."
        )

    band_projections = None

    if projected_band:
        projection_paths = {
            'projection_input_file': (
                projection_input_file
            ),
            'projection_output_file': (
                projection_output_file
            ),
            'projection_prefix': (
                projection_prefix
            ),
        }

        missing_paths = [
            name
            for name, value in (
                projection_paths.items()
            )
            if value is None
        ]

        if missing_paths:
            raise ValueError(
                "QE projected bands require: "
                + ', '.join(
                    missing_paths
                )
            )

        projection_workflow = (
            run_band_projections(
                input_file=(
                    projection_input_file
                ),
                output_file=(
                    projection_output_file
                ),
                state_dir=state_dir,
                projection_prefix=(
                    projection_prefix
                ),
                spinpol=spinpol,
                spin_orbit=spin_orbit,
                parallel_cores=parallel_cores,
                executable=(
                    projection_executable
                ),
                prefix=prefix,
            )
        )

        raw_up = parse_projwfc_band_file(
            projection_workflow[
                'projection_up_file'
            ]
        )

        if bool(raw_up.get('spin_orbit', False)) != bool(spin_orbit):
            raise RuntimeError(
                'QE band projection metadata does not match SOC_calc.'
            )

        if (
            raw_up['nkpoints']
            != bands['nkpoints']
            or raw_up['nbands']
            != bands['nbands']
        ):
            raise RuntimeError(
                "QE spin-up band projections do not "
                "match the calculated band dimensions."
            )

        prepared_up = (
            prepare_qe_band_projection_data(
                raw_up,
                projections=projections,
            )
        )

        raw_down = None
        prepared_down = None

        if spinpol:
            raw_down = (
                parse_projwfc_band_file(
                    projection_workflow[
                        'projection_down_file'
                    ]
                )
            )

            if (
                raw_down['nkpoints']
                != bands['nkpoints']
                or raw_down['nbands']
                != bands['nbands']
            ):
                raise RuntimeError(
                    "QE spin-down band projections do not "
                    "match the calculated band dimensions."
                )

            prepared_down = (
                prepare_qe_band_projection_data(
                    raw_down,
                    projections=projections,
                )
            )

        band_projections = {
            'workflow': projection_workflow,
            'spin_polarized': bool(
                spinpol
            ),
            'spin_orbit': bool(
                spin_orbit
            ),
            'projection_basis': (
                'total-angular-momentum'
                if spin_orbit
                else 'orbital'
            ),
            'raw_up': raw_up,
            'raw_down': raw_down,
            'up': prepared_up,
            'down': prepared_down,
        }

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'band_path': band_path,
        'execution': execution,
        'result': result,
        'bands': bands,
        'band_projections': band_projections,
    }

def run_bands_postprocess(
    input_file,
    output_file,
    state_dir,
    band_file,
    parallel_cores=1,
    executable='bands.x',
    prefix='nanoworks',
    lsym=False,
):
    """Render and execute one Quantum ESPRESSO bands.x calculation."""
    input_file = Path(
        input_file
    )
    output_file = Path(
        output_file
    )
    state_dir = Path(
        state_dir
    )
    band_file = Path(
        band_file
    )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE electronic state is required "
            f"for bands.x: {state_dir}"
        )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_bands_postprocess_input(
        prefix=prefix,
        outdir=state_dir,
        filband=band_file,
        lsym=lsym,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    band_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    result = parse_qe_auxiliary_output(
        output_file,
        expected_program='BANDS',
    )

    try:
        validate_qe_version(
            result['qe_version']
        )
    except ValueError as exc:
        raise RuntimeError(
            f"{exc} See '{output_file}'."
        ) from exc

    if not result['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO bands.x finished without a "
            f"'JOB DONE.' marker. See '{output_file}'."
        )

    if not band_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO bands.x finished but the band data "
            f"file was not created: {band_file}"
        )

    _record_qe_state_version(result, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'band_file': band_file,
        'execution': execution,
        'result': result,
    }

def _read_qe_additional_band_indices(output_file, expected_npoints):
    """Read the path's 1-based QE range after the weighted SCF mesh."""
    text = Path(output_file).read_text(encoding='utf-8', errors='replace')
    ranges = re.findall(
        r'first\s*=\s*(\d+)\s*,\s*last\s*=\s*(\d+)',
        text,
        flags=re.IGNORECASE,
    )
    if not ranges:
        raise RuntimeError(
            "QE hybrid SCF output does not report the additional band-point "
            f"range (first/last). See '{output_file}'."
        )
    first, last = map(int, ranges[-1])
    if first < 1 or last - first + 1 != expected_npoints:
        raise RuntimeError(
            "QE hybrid SCF additional band-point range does not match "
            f"the requested {expected_npoints} points. See '{output_file}'."
        )
    return list(range(first - 1, last))


def run_hybrid_bands(
    atoms,
    scf_input_file,
    scf_output_file,
    bands_input_file,
    bands_output_file,
    state_dir,
    band_file,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    band_path,
    qpoint_grid,
    kpoint_density=None,
    kpoint_size=(5, 5, 5),
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='HSE06',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    parallel_cores=1,
    scf_executable='pw.x',
    bands_executable='bands.x',
    prefix='nanoworks',
    lsym=False,
    projected_band=False,
    projections=None,
    projection_input_file=None,
    projection_output_file=None,
    projection_prefix=None,
    projection_executable='projwfc.x',
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Run a QE hybrid SCF followed by bands.x post-processing."""
    xc_settings = resolve_qe_xc_settings(
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
    )

    if not xc_settings['hybrid']:
        raise ValueError(
            "QE hybrid bands require a hybrid functional."
        )

    if exx_kpoint_density is not None:
        qpoint_grid = resolve_qe_exx_qpoint_grid(
            atoms,
            exx_kpoint_density,
        )

    additional_kpoints = (
        build_qe_exx_additional_kpoints(
            band_path=band_path,
            qpoint_grid=qpoint_grid,
        )
    )

    nbands = resolve_qe_stage_nbands(nbands, state_dir, prefix=prefix)

    scf_workflow = run_scf(
        atoms=atoms,
        input_file=scf_input_file,
        output_file=scf_output_file,
        state_dir=state_dir,
        pseudopotentials=pseudopotentials,
        pseudo_dir=pseudo_dir,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_density=kpoint_density,
        kpoint_size=kpoint_size,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupation=occupation,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
        parallel_cores=parallel_cores,
        executable=scf_executable,
        prefix=prefix,
        exx_additional_kpoints=additional_kpoints,
    )

    # bands.x and projwfc.x include the weighted SCF mesh before the path.
    # QE reports the exact path range before its own shifted helper blocks.
    additional_kpoints['band_indices'] = _read_qe_additional_band_indices(
        scf_output_file, len(band_path['kpoints']),
    )

    bands_workflow = run_bands_postprocess(
        input_file=bands_input_file,
        output_file=bands_output_file,
        state_dir=state_dir,
        band_file=band_file,
        parallel_cores=parallel_cores,
        executable=bands_executable,
        prefix=prefix,
        lsym=lsym,
    )

    band_data = parse_bands_x_output(
        band_file,
        kpoint_indices=(
            additional_kpoints[
                'band_indices'
            ]
        ),
    )
    requested_npoints = len(
        band_path.get(
            'kpoints',
            [],
        )
    )

    if band_data['nkpoints'] != requested_npoints:
        raise RuntimeError(
            "QE bands.x output contains "
            f"{band_data['nkpoints']} selected k-points, but "
            f"{requested_npoints} were requested."
        )

    band_projections = None

    if projected_band:
        projection_paths = {
            'projection_input_file': (
                projection_input_file
            ),
            'projection_output_file': (
                projection_output_file
            ),
            'projection_prefix': (
                projection_prefix
            ),
        }

        missing_paths = [
            name
            for name, value in (
                projection_paths.items()
            )
            if value is None
        ]

        if missing_paths:
            raise ValueError(
                "QE projected hybrid bands require: "
                + ', '.join(
                    missing_paths
                )
            )

        projection_workflow = (
            run_band_projections(
                input_file=projection_input_file,
                output_file=projection_output_file,
                state_dir=state_dir,
                projection_prefix=projection_prefix,
                spinpol=spinpol,
                parallel_cores=parallel_cores,
                executable=projection_executable,
                prefix=prefix,
            )
        )

        projection_indices = additional_kpoints[
            'band_indices'
        ]

        raw_up = parse_projwfc_band_file(
            projection_workflow[
                'projection_up_file'
            ],
            kpoint_indices=projection_indices,
        )

        if (
            raw_up['nkpoints']
            != band_data['nkpoints']
            or raw_up['nbands']
            != band_data['nbands']
        ):
            raise RuntimeError(
                "QE hybrid spin-up band projections do not "
                "match the calculated band dimensions."
            )

        prepared_up = (
            prepare_qe_band_projection_data(
                raw_up,
                projections=projections,
            )
        )

        raw_down = None
        prepared_down = None

        if spinpol:
            raw_down = parse_projwfc_band_file(
                projection_workflow[
                    'projection_down_file'
                ],
                kpoint_indices=projection_indices,
            )

            if (
                raw_down['nkpoints']
                != band_data['nkpoints']
                or raw_down['nbands']
                != band_data['nbands']
            ):
                raise RuntimeError(
                    "QE hybrid spin-down band projections do not "
                    "match the calculated band dimensions."
                )

            prepared_down = (
                prepare_qe_band_projection_data(
                    raw_down,
                    projections=projections,
                )
            )

        band_projections = {
            'workflow': projection_workflow,
            'spin_polarized': bool(
                spinpol
            ),
            'raw_up': raw_up,
            'raw_down': raw_down,
            'up': prepared_up,
            'down': prepared_down,
        }

    return {
        'scf': scf_workflow,
        'bands': bands_workflow,
        'band_data': band_data,
        'band_path': band_path,
        'additional_kpoints': additional_kpoints,
        'band_projections': band_projections,
    }

def run_hybrid_dos(
    atoms,
    scf_input_file,
    scf_output_file,
    dos_input_file,
    dos_output_file,
    dos_file,
    pdos_input_file,
    pdos_output_file,
    pdos_prefix,
    state_dir,
    pseudopotentials,
    pseudo_dir,
    cutoff_ev,
    kpoint_density=None,
    kpoint_size=(5, 5, 5),
    gamma=False,
    total_charge=0.0,
    nbands=None,
    spinpol=False,
    magnetic_moments=None,
    hubbard_u=None,
    xc_calc='HSE06',
    pseudo_xc='pbe',
    exx_fraction=None,
    omega=None,
    occupation=None,
    conv_thr=None,
    mixing_beta=None,
    electron_maxstep=None,
    diagonalization=None,
    emin=None,
    emax=None,
    delta_e=None,
    bz_sum=None,
    degauss=None,
    ngauss=None,
    relative_to_fermi=False,
    parallel_cores=1,
    scf_executable='pw.x',
    dos_executable='dos.x',
    projwfc_executable='projwfc.x',
    prefix='nanoworks',
    density_cutoff_ratio=None,
    exx_kpoint_density=None,
    exx_cutoff_ev=None,
    electrostatic_boundary='periodic',
    electrostatic_normal_axis='z',
    dipole_correction=False,
    vdw_calc='None',
):
    """Run a QE hybrid SCF followed by DOS and PDOS post-processing."""
    xc_settings = resolve_qe_xc_settings(
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
    )

    if not xc_settings['hybrid']:
        raise ValueError(
            "QE hybrid DOS requires a hybrid functional."
        )

    nbands = resolve_qe_stage_nbands(nbands, state_dir, prefix=prefix)

    scf_workflow = run_scf(
        atoms=atoms,
        input_file=scf_input_file,
        output_file=scf_output_file,
        state_dir=state_dir,
        pseudopotentials=pseudopotentials,
        pseudo_dir=pseudo_dir,
        cutoff_ev=cutoff_ev,
        density_cutoff_ratio=density_cutoff_ratio,
        exx_kpoint_density=exx_kpoint_density,
        exx_cutoff_ev=exx_cutoff_ev,
        electrostatic_boundary=electrostatic_boundary,
        electrostatic_normal_axis=electrostatic_normal_axis,
        dipole_correction=dipole_correction,
        vdw_calc=vdw_calc,
        kpoint_density=kpoint_density,
        kpoint_size=kpoint_size,
        gamma=gamma,
        total_charge=total_charge,
        nbands=nbands,
        spinpol=spinpol,
        magnetic_moments=magnetic_moments,
        hubbard_u=hubbard_u,
        xc_calc=xc_calc,
        pseudo_xc=pseudo_xc,
        exx_fraction=exx_fraction,
        omega=omega,
        occupation=occupation,
        conv_thr=conv_thr,
        mixing_beta=mixing_beta,
        electron_maxstep=electron_maxstep,
        diagonalization=diagonalization,
        parallel_cores=parallel_cores,
        executable=scf_executable,
        prefix=prefix,
    )

    energy_reference = None
    energy_reference_details = None

    if relative_to_fermi:
        try:
            energy_reference_details = resolve_qe_band_reference(
                scf_workflow['result']
            )
            energy_reference = energy_reference_details['energy_ev']
        except (
            AttributeError,
            KeyError,
            TypeError,
            ValueError,
        ) as exc:
            raise RuntimeError(
                "QE hybrid DOS requires an energy reference from "
                "the hybrid SCF calculation."
            ) from exc

        if emin is not None:
            emin = float(energy_reference) + float(emin)

        if emax is not None:
            emax = float(energy_reference) + float(emax)

    dos_workflow = run_dos(
        input_file=dos_input_file,
        output_file=dos_output_file,
        state_dir=state_dir,
        dos_file=dos_file,
        emin=emin,
        emax=emax,
        delta_e=delta_e,
        bz_sum=bz_sum,
        degauss=degauss,
        ngauss=ngauss,
        parallel_cores=parallel_cores,
        executable=dos_executable,
        prefix=prefix,
    )

    pdos_workflow = run_projwfc(
        input_file=pdos_input_file,
        output_file=pdos_output_file,
        state_dir=state_dir,
        pdos_prefix=pdos_prefix,
        emin=emin,
        emax=emax,
        delta_e=delta_e,
        degauss=degauss,
        ngauss=ngauss,
        parallel_cores=parallel_cores,
        executable=projwfc_executable,
        prefix=prefix,
    )

    return {
        'scf': scf_workflow,
        'dos': dos_workflow,
        'pdos': pdos_workflow,
        'fermi_energy_ev': energy_reference,
        'energy_reference_ev': energy_reference,
        'energy_reference': energy_reference_details,
    }

def run_dos(
    input_file,
    output_file,
    state_dir,
    dos_file,
    emin=None,
    emax=None,
    delta_e=None,
    bz_sum=None,
    degauss=None,
    ngauss=None,
    parallel_cores=1,
    executable='dos.x',
    prefix='nanoworks',
):
    """Render and execute one Quantum ESPRESSO dos.x calculation."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    dos_file = Path(
        dos_file
    )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE electronic state is required "
            f"for the DOS calculation: {state_dir}"
        )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_dos_input(
        prefix=prefix,
        outdir=state_dir,
        fildos=dos_file,
        bz_sum=bz_sum,
        emin=emin,
        emax=emax,
        delta_e=delta_e,
        degauss=degauss,
        ngauss=ngauss,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    metadata = _read_qe_postprocessor_output(output_file, 'DOS')

    if not metadata['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO DOS calculation finished without a "
            "'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    if not dos_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO dos.x finished but the DOS data file "
            f"was not created: {dos_file}"
        )

    _record_qe_state_version(metadata, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'dos_file': dos_file,
        'metadata': metadata,
        'execution': execution,
    }

def run_epsilon(
    input_file,
    output_file,
    state_dir,
    result_dir,
    calculation='eps',
    smeartype='gauss',
    intersmear=0.136,
    intrasmear=0.0,
    wmin=0.0,
    wmax=30.0,
    nw=600,
    nbndmin=None,
    nbndmax=None,
    shift=0.0,
    parallel_cores=1,
    executable='epsilon.x',
    prefix='nanoworks',
):
    """Render, execute, and validate one QE epsilon.x calculation."""
    input_file = Path(
        input_file
    ).expanduser().resolve()
    output_file = Path(
        output_file
    ).expanduser().resolve()
    state_dir = Path(
        state_dir
    ).expanduser().resolve()
    result_dir = Path(
        result_dir
    ).expanduser().resolve()

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE electronic state is required "
            f"for epsilon.x: {state_dir}"
        )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_epsilon_input(
        prefix=prefix,
        outdir=state_dir,
        calculation=calculation,
        smeartype=smeartype,
        intersmear=intersmear,
        intrasmear=intrasmear,
        wmin=wmin,
        wmax=wmax,
        nw=nw,
        nbndmin=nbndmin,
        nbndmax=nbndmax,
        shift=shift,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )
    result_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
        cwd=result_dir,
    )

    metadata = parse_qe_auxiliary_output(
        output_file,
        expected_program='EPSILON',
    )

    if not metadata['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO epsilon.x finished without a "
            "'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    validate_qe_version(metadata['qe_version'])

    calculation = str(
        calculation
    ).strip().lower()

    output_names = {
        'eps': (
            f'epsr_{prefix}.dat',
            f'epsi_{prefix}.dat',
            f'eels_{prefix}.dat',
            f'ieps_{prefix}.dat',
        ),
        'jdos': (
            f'jdos_{prefix}.dat',
        ),
        'offdiag': tuple(
            f'eps{first}{second}.dat'
            for first in 'xyz'
            for second in 'xyz'
        ),
    }[calculation]

    result_files = {
        name: result_dir / name
        for name in output_names
    }

    missing_files = [
        path
        for path in result_files.values()
        if not path.is_file()
    ]

    if missing_files:
        raise RuntimeError(
            "Quantum ESPRESSO epsilon.x finished but expected "
            "data files were not created: "
            + ", ".join(
                str(path)
                for path in missing_files
            )
        )

    optical_data = None

    if calculation == 'eps':
        optical_data = prepare_epsilon_optical_data(
            result_files[f'epsr_{prefix}.dat'],
            result_files[f'epsi_{prefix}.dat'],
        )

    _record_qe_state_version(metadata, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'result_dir': result_dir,
        'result_files': result_files,
        'calculation': calculation,
        'optical_data': optical_data,
        'metadata': metadata,
        'execution': execution,
    }

def run_pp_density(
    input_file,
    output_file,
    state_dir,
    filplot,
    cube_file,
    plot_num=0,
    spin_component=None,
    parallel_cores=1,
    executable='pp.x',
    prefix='nanoworks',
    spin_orbit=False,
):
    """Render and execute one QE pp.x density calculation."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    filplot = Path(
        filplot
    )

    cube_file = Path(
        cube_file
    )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE ground-state result is required "
            f"for the density calculation: {state_dir}"
        )

    validate_qe_state_spin_orbit(
        state_dir,
        expected=spin_orbit,
        prefix=prefix,
    )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_pp_input(
        prefix=prefix,
        outdir=state_dir,
        filplot=filplot,
        fileout=cube_file,
        plot_num=plot_num,
        spin_component=spin_component,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    filplot.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    cube_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    try:
        execution = run_qe_program(
            input_file=input_file,
            output_file=output_file,
            executable=executable,
            launcher=launcher,
        )
    except RuntimeError:
        failed_text = (output_file.read_text(encoding='utf-8', errors='replace')
                       if output_file.is_file() else '')
        shutdown_tail = failed_text.rsplit('JOB DONE.', 1)[-1]
        improper_exit = re.search(
            r'(?:mpiexec|mpirun|orterun) has exited due to process rank'
            r'.*?exiting improperly', shutdown_tail, flags=re.IGNORECASE | re.DOTALL,
        )
        if (not launcher or 'JOB DONE.' not in failed_text or not improper_exit
                or extract_qe_error_message(failed_text) is not None):
            raise
        # Preserve the MPI diagnostic and require a successful fresh pp.x run.
        mpi_output_file = output_file
        output_file = output_file.with_name(
            output_file.stem + '-Serial-Retry' + output_file.suffix,
        )
        warnings.warn(
            'QE pp.x completed but MPI exited improperly; retrying this density '
            f'export once without MPI. Original log: {mpi_output_file}; '
            f'serial retry log: {output_file}',
            RuntimeWarning, stacklevel=2,
        )
        execution = run_qe_program(
            input_file=input_file,
            output_file=output_file,
            executable=executable,
            launcher=None,
        )

    metadata = _read_qe_postprocessor_output(output_file, 'POST-PROC')

    if not metadata['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO density calculation "
            "finished without a 'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    if not cube_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO pp.x finished but the "
            "density Cube file was not created: "
            f"{cube_file}"
        )

    _record_qe_state_version(metadata, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'filplot': filplot,
        'cube_file': cube_file,
        'plot_num': int(
            plot_num
        ),
        'spin_component': (
            int(spin_component)
            if spin_component is not None
            else None
        ),
        'metadata': metadata,
        'execution': execution,
    }

def run_projwfc(
    input_file,
    output_file,
    state_dir,
    pdos_prefix,
    emin=None,
    emax=None,
    delta_e=None,
    degauss=None,
    ngauss=None,
    parallel_cores=1,
    executable='projwfc.x',
    prefix='nanoworks',
    spin_orbit=False,
):
    """Render and execute one Quantum ESPRESSO projwfc.x calculation."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    pdos_prefix = Path(
        pdos_prefix
    )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE electronic state is required "
            f"for the PDOS calculation: {state_dir}"
        )

    validate_qe_state_spin_orbit(
        state_dir,
        expected=spin_orbit,
        prefix=prefix,
    )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_projwfc_input(
        prefix=prefix,
        outdir=state_dir,
        filpdos=pdos_prefix,
        emin=emin,
        emax=emax,
        delta_e=delta_e,
        degauss=degauss,
        ngauss=ngauss,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    pdos_prefix.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    metadata = _read_qe_postprocessor_output(output_file, 'PROJWFC')

    if not metadata['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO PDOS calculation finished without a "
            "'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    pdos_tot_file = Path(
        str(pdos_prefix)
        + '.pdos_tot'
    )

    if not pdos_tot_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO projwfc.x finished but the "
            f"PDOS summary file was not created: {pdos_tot_file}"
        )

    _record_qe_state_version(metadata, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'pdos_prefix': pdos_prefix,
        'pdos_tot_file': pdos_tot_file,
        'metadata': metadata,
        'execution': execution,
    }
    
def run_band_projections(
    input_file,
    output_file,
    state_dir,
    projection_prefix,
    pdos_prefix=None,
    spinpol=False,
    spin_orbit=False,
    parallel_cores=1,
    executable='projwfc.x',
    prefix='nanoworks',
):
    """Run projwfc.x for QE band-projection data."""
    input_file = Path(
        input_file
    )

    output_file = Path(
        output_file
    )

    state_dir = Path(
        state_dir
    )

    projection_prefix = Path(
        projection_prefix
    )

    if pdos_prefix is None:
        pdos_prefix = Path(
            str(projection_prefix)
            + '-pdos'
        )
    else:
        pdos_prefix = Path(
            pdos_prefix
        )

    if not has_qe_state(
        state_dir,
        prefix=prefix,
    ):
        raise FileNotFoundError(
            "A valid QE bands state is required "
            f"for band projections: {state_dir}"
        )

    validate_qe_state_spin_orbit(
        state_dir,
        expected=spin_orbit,
        prefix=prefix,
    )

    state_version = _read_qe_state_version(state_dir, prefix=prefix)

    input_text = render_projwfc_input(
        prefix=prefix,
        outdir=state_dir,
        filpdos=pdos_prefix,
        filproj=projection_prefix,
        lsym=False,
        diag_basis=False,
    )

    input_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    projection_prefix.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    pdos_prefix.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    input_file.write_text(
        input_text,
        encoding='utf-8',
    )

    launcher = build_qe_launcher(
        parallel_cores=parallel_cores
    )

    execution = run_qe_program(
        input_file=input_file,
        output_file=output_file,
        executable=executable,
        launcher=launcher,
    )

    metadata = _read_qe_postprocessor_output(output_file, 'PROJWFC')

    if not metadata['job_done']:
        raise RuntimeError(
            "Quantum ESPRESSO band projection calculation "
            "finished without a 'JOB DONE.' marker. "
            f"See '{output_file}'."
        )

    projection_up_file = Path(
        str(projection_prefix)
        + '.projwfc_up'
    )

    projection_down_file = Path(
        str(projection_prefix)
        + '.projwfc_down'
    )

    if not projection_up_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO projwfc.x finished but the "
            "band projection file was not created: "
            f"{projection_up_file}"
        )

    if spinpol and not projection_down_file.is_file():
        raise RuntimeError(
            "Quantum ESPRESSO spin-polarized projwfc.x "
            "finished but the spin-down projection file "
            f"was not created: {projection_down_file}"
        )

    projection_files = [
        projection_up_file,
    ]

    if spinpol:
        projection_files.append(
            projection_down_file
        )

    _record_qe_state_version(metadata, state_version, output_file)

    return {
        'input_file': input_file,
        'output_file': output_file,
        'state_dir': state_dir,
        'projection_prefix': projection_prefix,
        'projection_up_file': projection_up_file,
        'projection_down_file': (
            projection_down_file
            if spinpol
            else None
        ),
        'projection_files': projection_files,
        'pdos_prefix': pdos_prefix,
        'spin_polarized': bool(
            spinpol
        ),
        'spin_orbit': bool(
            spin_orbit
        ),
        'projection_basis': (
            'total-angular-momentum'
            if spin_orbit
            else 'orbital'
        ),
        'metadata': metadata,
        'execution': execution,
    }

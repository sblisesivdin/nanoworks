# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

"""DFT calculation backends used by Nanoworks."""
import math

from collections.abc import Mapping
from numbers import Integral, Real
from importlib import import_module

def load_engine_module(engine):
    """Load a Nanoworks computation engine only when it is needed."""
    engine = normalize_engine_name(engine)

    modules = {
        'GPAW': 'nanoworks.engine.gpaw',
        'QE': 'nanoworks.engine.qe',
    }

    try:
        module_name = modules[engine]
    except KeyError:
        raise ValueError(
            f"Unsupported DFT engine: {engine}"
        )

    return import_module(module_name)

def normalize_engine_name(engine):
    """Return the canonical Nanoworks engine name."""
    return str(engine).strip().upper()

def validate_gpaw_mpi_world(expected):
    """Verify the GPAW and ASE communicators before a launched workflow runs."""
    try:
        expected = int(expected)
    except (TypeError, ValueError) as exc:
        raise ValueError('Invalid expected GPAW MPI process count.') from exc
    if expected < 1:
        raise ValueError('Expected GPAW MPI process count must be positive.')

    from gpaw.mpi import world as gpaw_world
    from ase.parallel import world as ase_world

    if gpaw_world.size != expected:
        raise RuntimeError(
            f'GPAW MPI process count mismatch: requested {expected}, '
            f'initialized {gpaw_world.size}. Check GPAW_MPI_BACKEND, '
            'the MPI launcher and the GPAW installation.'
        )
    if (ase_world.size != expected or ase_world.rank != gpaw_world.rank):
        raise RuntimeError(
            'ASE and GPAW MPI communicators disagree: '
            f'ASE size/rank {ase_world.size}/{ase_world.rank}, '
            f'GPAW size/rank {gpaw_world.size}/{gpaw_world.rank}. '
            'Check the MPI backend and installation.'
        )


def gpaw_soc_eigenstates(calc, **kwargs):
    """Retain the historical non-ZORA SOC method across GPAW releases."""
    from inspect import signature
    from gpaw.spinorbit import soc_eigenstates

    if 'zora' in signature(soc_eigenstates).parameters:
        kwargs['zora'] = False
    return soc_eigenstates(calc, **kwargs)


def create_gpaw_dos_calculator(calc, soc=False):
    """Use the same SOC approximation for DOS and band postprocessing."""
    from gpaw.dos import DOSCalculator

    if soc:
        from inspect import signature
        from gpaw.spinorbit import soc_eigenstates

        if 'zora' in signature(soc_eigenstates).parameters:
            # The newer convenience factory enables ZORA internally. Construct
            # the DOS from explicitly selected non-ZORA eigenstates instead.
            wfs = gpaw_soc_eigenstates(calc, theta=0.0, phi=0.0)
            kwargs = {'shift_fermi_level': False}
            if 'comm' in signature(DOSCalculator).parameters:
                kwargs['comm'] = calc.comm
            return DOSCalculator(wfs, calc.setups, calc.atoms.cell, **kwargs)

    return DOSCalculator.from_calculator(
        calc, soc=soc, theta=0.0, phi=0.0, shift_fermi_level=False)


def resolve_gpaw_optical_blocks(nblocks, world_size):
    """Resolve RPA matrix distribution under the actual optical MPI world."""
    if isinstance(world_size, bool) or not isinstance(world_size, Integral) or world_size < 1:
        raise ValueError('GPAW optical MPI size must be a positive integer.')
    if nblocks is None:
        return int(world_size)
    if isinstance(nblocks, bool) or not isinstance(nblocks, Integral) or nblocks < 1:
        raise ValueError('Opt_nblocks must be a positive integer or None.')
    if nblocks > world_size or world_size % nblocks:
        raise ValueError('Opt_nblocks must divide the GPAW optical MPI process count '
                         f'({world_size}) and cannot exceed it.')
    return int(nblocks)


def resolve_initial_magnetic_moments(
    atoms,
    magmom_per_atom=1.0,
    magmom_single_atom=None,
):
    """Resolve Nanoworks magnetic settings to per-atom moments."""
    symbols = atoms.get_chemical_symbols()
    natoms = len(symbols)

    scalar_moment_input = isinstance(
        magmom_per_atom,
        Real,
    )

    def validate_moment(value, label):
        try:
            moment = float(
                value
            )
        except (TypeError, ValueError) as exc:
            raise TypeError(
                f"{label} must be a real number."
            ) from exc

        if not math.isfinite(moment):
            raise ValueError(
                f"{label} must be finite."
            )

        return moment

    if scalar_moment_input:
        moment = validate_moment(
            magmom_per_atom,
            'Magmom_per_atom',
        )

        moments = [
            moment
        ] * natoms

    elif isinstance(
        magmom_per_atom,
        Mapping,
    ):
        present_symbols = set(
            symbols
        )

        unknown_symbols = (
            set(magmom_per_atom)
            - present_symbols
        )

        if unknown_symbols:
            raise ValueError(
                "Magmom_per_atom contains elements that are "
                "not present in the structure: "
                + ", ".join(
                    sorted(unknown_symbols)
                )
            )

        species_moments = {
            symbol: validate_moment(
                value,
                f"Magmom_per_atom[{symbol!r}]",
            )
            for symbol, value in (
                magmom_per_atom.items()
            )
        }

        moments = [
            species_moments.get(
                symbol,
                0.0,
            )
            for symbol in symbols
        ]

    else:
        if isinstance(
            magmom_per_atom,
            (str, bytes),
        ):
            raise TypeError(
                "Magmom_per_atom must be a number, "
                "element mapping, or per-atom sequence."
            )

        try:
            supplied_moments = list(
                magmom_per_atom
            )
        except TypeError as exc:
            raise TypeError(
                "Magmom_per_atom must be a number, "
                "element mapping, or per-atom sequence."
            ) from exc

        if len(supplied_moments) != natoms:
            raise ValueError(
                "A per-atom Magmom_per_atom sequence must "
                "match the number of atoms."
            )

        moments = [
            validate_moment(
                value,
                f"Magmom_per_atom[{index}]",
            )
            for index, value in enumerate(
                supplied_moments
            )
        ]

    if magmom_single_atom is not None:
        try:
            override = list(
                magmom_single_atom
            )
        except TypeError as exc:
            raise TypeError(
                "Magmom_single_atom must contain "
                "an atom index and magnetic moment."
            ) from exc

        if len(override) != 2:
            raise ValueError(
                "Magmom_single_atom must contain exactly "
                "an atom index and magnetic moment."
            )

        atom_index = override[0]

        if not isinstance(
            atom_index,
            Integral,
        ):
            raise TypeError(
                "Magmom_single_atom index must be an integer."
            )

        atom_index = int(
            atom_index
        )

        if not -natoms <= atom_index < natoms:
            raise IndexError(
                "Magmom_single_atom index is outside "
                "the structure."
            )

        # Preserve the historical Nanoworks behavior for:
        #
        # Magmom_per_atom = scalar
        # Magmom_single_atom = [index, moment]
        #
        # In that legacy form, all atoms except the selected
        # atom start with zero magnetic moment.
        if scalar_moment_input:
            moments = [
                0.0
            ] * natoms

        moments[
            atom_index
        ] = validate_moment(
            override[1],
            'Magmom_single_atom moment',
        )

    return moments

def resolve_stage_kpoint_settings(
    stage_density,
    stage_size,
    stage_gamma,
    ground_density,
    ground_size,
    ground_gamma,
    atoms=None,
):
    """Resolve stage-specific k-point settings with ground-state fallbacks."""
    gamma = ground_gamma if stage_gamma is None else stage_gamma

    # Explicit stage density has highest priority.
    if stage_density is not None:
        return stage_density, tuple(ground_size), gamma

    # Any explicit stage mesh component selects mesh-based sampling.
    if any(value is not None for value in stage_size):
        if ground_density is not None and any(value is None for value in stage_size):
            if atoms is None:
                raise ValueError(
                    'Partial stage k-point meshes require the structure to '
                    'resolve Ground_kpts_density.'
                )
            density = float(ground_density)
            if not math.isfinite(density) or density <= 0:
                raise ValueError('Ground_kpts_density must be finite and positive.')
            from ase.calculators.calculator import kptdensity2monkhorstpack
            ground_size = kptdensity2monkhorstpack(atoms, density, even=None)
        size = tuple(
            int(ground) if stage is None else stage
            for stage, ground in zip(stage_size, ground_size)
        )
        return None, size, gamma

    # No stage-specific sampling: preserve ground-state settings.
    return ground_density, tuple(ground_size), gamma


_CALCULATION_STAGE_FLAGS = (
    ('elastic', 'Elastic_calc'),
    ('dos', 'DOS_calc'),
    ('band', 'Band_calc'),
    ('density', 'Density_calc'),
    ('phonon', 'Phonon_calc'),
    ('optical', 'Optical_calc'),
)


def resolve_calculation_stages(config):
    """Return requested calculation stages in dependency-safe order.

    The ground-state stage is always included because every downstream
    calculation either creates or validates the state it consumes.  Optical
    calculations are placed last so that their high-memory response step can
    run after the other requested post-processing stages.
    """
    stages = ['ground']

    for stage, flag in _CALCULATION_STAGE_FLAGS:
        if getattr(config, flag, False):
            stages.append(stage)

    return tuple(stages)

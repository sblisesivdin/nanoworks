# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

"""Conservative attribution of successfully completed DFT stages."""

from pathlib import Path


_GROUND_XC = {
    'PBE': 'xc-pbe',
    'PBESOL': 'xc-pbesol',
    'PBE0': 'xc-pbe0',
    'HSE': 'xc-hse06',
    'HSE03': 'xc-hse03',
    'HSE06': 'xc-hse06',
}


def completed_static_components(engine, xc, managed_pseudo_family=None, d3=False, hubbard=False):
    """References for a newly completed static electronic calculation."""
    if engine not in ('QE', 'GPAW'):
        raise ValueError(f'Unknown DFT engine: {engine}')
    components = {'nanoworks', 'ase', engine.lower()}
    if isinstance(xc, dict):
        xc = xc.get('name', xc.get('xc', ''))
    xc = str(xc).strip().upper().replace('-', '').replace('_', '')
    if engine == 'QE' and xc in ('LDA', 'LDAPW', 'PW'):
        components.add('xc-pw92')
    elif xc in _GROUND_XC:
        components.add(_GROUND_XC[xc])
    if engine == 'QE' and managed_pseudo_family in ('pseudodojo', 'jth'):
        components.add(managed_pseudo_family)
    if d3:
        components.add('method-d3')
    if hubbard:
        components.add('method-dft-u')
    return tuple(sorted(components))


def completed_dft_components(config, stage):
    """Select references after a stage returns successfully, not before it runs.

    A skipped ground stage only checks saved state. Its original XC and
    pseudopotentials cannot be inferred from the current input.
    """
    if stage == 'ground' and not config.Ground_calc:
        return ()
    engine = config.Engine
    if engine not in ('QE', 'GPAW'):
        raise ValueError(f'Unknown DFT engine: {engine}')
    if stage not in ('ground', 'elastic', 'dos', 'band', 'density', 'phonon', 'optical'):
        raise ValueError(f'Unknown DFT stage: {stage}')
    if stage in ('ground', 'elastic'):
        family = None
        if engine == 'QE' and config.Pseudo_dir is None and config.Pseudopotentials is None:
            family = config.Pseudo_family
        components = set(completed_static_components(
            engine, config.XC_calc, family,
            d3=str(getattr(config, 'vdW_calc', '')).strip().upper() == 'D3',
            hubbard=bool(config.Hubbard_U),
        ))
        if stage == 'elastic' and engine == 'QE':
            components.add('thermo_pw')
        return tuple(sorted(components))
    components = {'nanoworks', 'ase', engine.lower()}
    if stage == 'phonon':
        components.add('phonopy' if engine == 'GPAW' or config.Hubbard_U
                       else 'method-dfpt')
        if engine == 'QE' and config.Hubbard_U:
            components.add('method-dft-u')
    return tuple(sorted(components))


def write_citation_part(directory, stage_group, components, stages=()):
    """Save component keys for this invocation's private split-process exchange."""
    if stage_group not in ('electronic', 'optical'):
        raise ValueError(f'Unknown GPAW citation stage group: {stage_group}')
    path = Path(directory) / (stage_group + '.txt')
    lines = sorted(set(components)) + ['stage:' + stage for stage in stages]
    path.write_text(''.join(line + '\n' for line in lines), encoding='utf-8')


def read_citation_parts(directory):
    """Combine only the parts in the current invocation's temporary directory."""
    components = set()
    stages = []
    for group in ('electronic', 'optical'):
        path = Path(directory) / (group + '.txt')
        if path.is_file():
            for line in path.read_text(encoding='utf-8').splitlines():
                if line.startswith('stage:'):
                    stages.append(line[6:])
                else:
                    components.add(line)
    return tuple(sorted(components)), tuple(stages)

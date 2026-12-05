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


def completed_dft_components(config, stage):
    """Select references after a stage returns successfully, not before it runs.

    A skipped ground stage only checks saved state. Its original XC and
    pseudopotentials cannot be inferred from the current input. Limit those
    references to newly completed ground calculations for now.
    """
    if stage == 'ground' and not config.Ground_calc:
        return ()
    engine = config.Engine
    if engine not in ('QE', 'GPAW'):
        raise ValueError(f'Unknown DFT engine: {engine}')
    if stage not in ('ground', 'elastic', 'dos', 'band', 'density', 'phonon', 'optical'):
        raise ValueError(f'Unknown DFT stage: {stage}')
    components = {'nanoworks', 'ase', engine.lower()}
    if stage == 'ground':
        xc = config.XC_calc
        if isinstance(xc, dict):
            xc = xc.get('name', xc.get('xc', ''))
        xc = str(xc).strip().upper().replace('-', '').replace('_', '')
        if engine == 'QE' and xc in ('LDA', 'LDAPW', 'PW'):
            components.add('xc-pw92')
        elif xc in _GROUND_XC:
            components.add(_GROUND_XC[xc])
        if engine == 'QE' and config.Pseudo_dir is None and config.Pseudopotentials is None:
            # The successful ground workflow used the managed directory and
            # manifest resolver, not an explicit external UPF override.
            if config.Pseudo_family in ('pseudodojo', 'jth'):
                components.add(config.Pseudo_family)
        if str(getattr(config, 'vdW_calc', '')).strip().upper() == 'D3':
            components.add('method-d3')
    elif stage == 'phonon':
        # QE Hubbard-U uses the finite-displacement Phonopy route; otherwise
        # the native QE phonon workflow runs ph.x, q2r.x and matdyn.x.
        components.add('phonopy' if engine == 'GPAW' or config.Hubbard_U
                       else 'method-dfpt')
    return tuple(sorted(components))


def write_citation_part(directory, stage_group, components):
    """Save component keys for this invocation's private split-process exchange."""
    if stage_group not in ('electronic', 'optical'):
        raise ValueError(f'Unknown GPAW citation stage group: {stage_group}')
    path = Path(directory) / (stage_group + '.txt')
    path.write_text(''.join(key + '\n' for key in sorted(set(components))), encoding='utf-8')


def read_citation_parts(directory):
    """Combine only the parts in the current invocation's temporary directory."""
    components = set()
    for group in ('electronic', 'optical'):
        path = Path(directory) / (group + '.txt')
        if path.is_file():
            components.update(path.read_text(encoding='utf-8').splitlines())
    return tuple(sorted(components))

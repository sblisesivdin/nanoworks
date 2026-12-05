# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

"""Offline bibliography for explicitly identified calculation components.

Selection is deliberately independent of installed packages and input flags.
Callers must supply components evidenced by the executed workflow.
"""

from datetime import datetime
from pathlib import Path
from tempfile import NamedTemporaryFile

# Article fields follow the projects' citation guidance and DOI metadata.
# Keep keys stable and preserve the complete author lists.
_REFERENCES = {
    'nanoworks2026': (
        'B. Sarikavak-Lisesivdin and S. B. Lisesivdin',
        '{Nanoworks}: A multi-scale Python-based orchestrator for materials science simulations',
        'Computational Condensed Matter', '48', 'e01362', '2026', '10.1016/j.cocom.2026.e01362'),
    'ase2017': (
        'A. H. Larsen and J. J. Mortensen and J. Blomqvist and I. E. Castelli and R. Christensen and M. Dułak and J. Friis and M. N. Groves and B. Hammer and C. Hargus and E. D. Hermes and P. C. Jennings and P. B. Jensen and J. Kermode and J. R. Kitchin and E. L. Kolsbjerg and J. Kubal and K. Kaasbjerg and S. Lysgaard and J. B. Maronsson and T. Maxson and T. Olsen and L. Pastewka and A. Peterson and C. Rostgaard and J. Schiøtz and O. Schütt and M. Strange and K. S. Thygesen and T. Vegge and L. Vilhelmsen and M. Walter and Z. Zeng and K. W. Jacobsen',
        'The atomic simulation environment---a Python library for working with atoms',
        'Journal of Physics: Condensed Matter', '29', '273002', '2017', '10.1088/1361-648X/aa680e'),
    'qe2009': (
        'P. Giannozzi and S. Baroni and N. Bonini and M. Calandra and R. Car and C. Cavazzoni and D. Ceresoli and G. L. Chiarotti and M. Cococcioni and I. Dabo and A. Dal Corso and S. Fabris and G. Fratesi and S. de Gironcoli and R. Gebauer and U. Gerstmann and C. Gougoussis and A. Kokalj and M. Lazzeri and L. Martin-Samos and N. Marzari and F. Mauri and R. Mazzarello and S. Paolini and A. Pasquarello and L. Paulatto and C. Sbraccia and S. Scandolo and G. Sclauzero and A. P. Seitsonen and A. Smogunov and P. Umari and R. M. Wentzcovitch',
        '{QUANTUM ESPRESSO}: a modular and open-source software project for quantum simulations of materials',
        'Journal of Physics: Condensed Matter', '21', '395502', '2009', '10.1088/0953-8984/21/39/395502'),
    'qe2017': (
        'P. Giannozzi and O. Andreussi and T. Brumme and O. Bunau and M. Buongiorno Nardelli and M. Calandra and R. Car and C. Cavazzoni and D. Ceresoli and M. Cococcioni and N. Colonna and I. Carnimeo and A. Dal Corso and S. de Gironcoli and P. Delugas and DiStasio, Jr., R. A. and A. Ferretti and A. Floris and G. Fratesi and G. Fugallo and R. Gebauer and U. Gerstmann and F. Giustino and T. Gorni and J. Jia and M. Kawamura and H.-Y. Ko and A. Kokalj and E. Küçükbenli and M. Lazzeri and M. Marsili and N. Marzari and F. Mauri and N. L. Nguyen and H.-V. Nguyen and A. Otero-de-la-Roza and L. Paulatto and S. Poncé and D. Rocca and R. Sabatini and B. Santra and M. Schlipf and A. P. Seitsonen and A. Smogunov and I. Timrov and T. Thonhauser and P. Umari and N. Vast and X. Wu and S. Baroni',
        'Advanced capabilities for materials modelling with {Quantum ESPRESSO}',
        'Journal of Physics: Condensed Matter', '29', '465901', '2017', '10.1088/1361-648X/aa8f79'),
    'qe2020': (
        'P. Giannozzi and O. Baseggio and P. Bonfà and D. Brunato and R. Car and I. Carnimeo and C. Cavazzoni and S. de Gironcoli and P. Delugas and F. Ferrari Ruffino and A. Ferretti and N. Marzari and I. Timrov and A. Urru and S. Baroni',
        '{Quantum ESPRESSO} toward the exascale',
        'The Journal of Chemical Physics', '152', '154105', '2020', '10.1063/5.0005082'),
    'gpaw2024': (
        'J. J. Mortensen and A. H. Larsen and M. Kuisma and A. V. Ivanov and A. Taghizadeh and A. Peterson and A. Haldar and A. O. Dohn and C. Schäfer and E. Ö. Jónsson and E. D. Hermes and F. A. Nilsson and G. Kastlunger and G. Levi and H. Jónsson and H. Häkkinen and J. Fojt and J. Kangsabanik and J. Sødequist and J. Lehtomäki and J. Heske and J. Enkovaara and K. T. Winther and M. Dulak and M. M. Melander and M. Ovesen and M. Louhivuori and M. Walter and M. Gjerding and O. Lopez-Acevedo and P. Erhart and R. Warmbier and R. Würdemann and S. Kaappa and S. Latini and T. M. Boland and T. Bligaard and T. Skovhus and T. Susi and T. Maxson and T. Rossi and X. Chen and Y. L. A. Schmerwitz and J. Schiøtz and T. Olsen and K. W. Jacobsen and K. S. Thygesen',
        '{GPAW}: An open Python package for electronic structure calculations',
        'The Journal of Chemical Physics', '160', '092503', '2024', '10.1063/5.0182685'),
    'pseudodojo2018': (
        'M. J. van Setten and M. Giantomassi and E. Bousquet and M. J. Verstraete and D. R. Hamann and X. Gonze and G.-M. Rignanese',
        'The {PseudoDojo}: Training and grading a 85 element optimized norm-conserving pseudopotential table',
        'Computer Physics Communications', '226', '39--54', '2018', '10.1016/j.cpc.2018.01.012'),
    'jth2014': (
        'F. Jollet and M. Torrent and N. Holzwarth',
        'Generation of Projector Augmented-Wave atomic data: A 71 element validated table in the XML format',
        'Computer Physics Communications', '185', '1246--1254', '2014', '10.1016/j.cpc.2013.12.023'),
    'phonopy2023': (
        'A. Togo', 'First-principles Phonon Calculations with {Phonopy} and {Phono3py}',
        'Journal of the Physical Society of Japan', '92', '012001', '2023', '10.7566/JPSJ.92.012001'),
    'phonopyimplementation2023': (
        'A. Togo and L. Chaput and T. Tadano and I. Tanaka',
        'Implementation strategies in phonopy and phono3py',
        'Journal of Physics: Condensed Matter', '35', '353001', '2023', '10.1088/1361-648X/acd831'),
    'pbe1996': (
        'J. P. Perdew and K. Burke and M. Ernzerhof',
        'Generalized Gradient Approximation Made Simple',
        'Physical Review Letters', '77', '3865--3868', '1996', '10.1103/PhysRevLett.77.3865'),
    'pw1992': (
        'J. P. Perdew and Y. Wang',
        'Accurate and simple analytic representation of the electron-gas correlation energy',
        'Physical Review B', '45', '13244--13249', '1992', '10.1103/PhysRevB.45.13244'),
    'pz1981': (
        'J. P. Perdew and A. Zunger',
        'Self-interaction correction to density-functional approximations for many-electron systems',
        'Physical Review B', '23', '5048--5079', '1981', '10.1103/PhysRevB.23.5048'),
    'pbesol2008': (
        'J. P. Perdew and A. Ruzsinszky and G. I. Csonka and O. A. Vydrov and G. E. Scuseria and L. A. Constantin and X. Zhou and K. Burke',
        'Restoring the Density-Gradient Expansion for Exchange in Solids and Surfaces',
        'Physical Review Letters', '100', '136406', '2008', '10.1103/PhysRevLett.100.136406'),
    'hse2003': (
        'J. Heyd and G. E. Scuseria and M. Ernzerhof',
        'Hybrid functionals based on a screened Coulomb potential',
        'The Journal of Chemical Physics', '118', '8207--8215', '2003', '10.1063/1.1564060'),
    'hse2006': (
        'A. V. Krukau and O. A. Vydrov and A. F. Izmaylov and G. E. Scuseria',
        'Influence of the exchange screening parameter on the performance of screened hybrid functionals',
        'The Journal of Chemical Physics', '125', '224106', '2006', '10.1063/1.2404663'),
    'pbe01999': (
        'C. Adamo and V. Barone',
        'Toward reliable density functional methods without adjustable parameters: The {PBE0} model',
        'The Journal of Chemical Physics', '110', '6158--6170', '1999', '10.1063/1.478522'),
    'dfpt2001': (
        'S. Baroni and S. de Gironcoli and A. Dal Corso and P. Giannozzi',
        'Phonons and related crystal properties from density-functional perturbation theory',
        'Reviews of Modern Physics', '73', '515--562', '2001', '10.1103/RevModPhys.73.515'),
    'd32010': (
        'S. Grimme and J. Antony and S. Ehrlich and H. Krieg',
        'A consistent and accurate ab initio parametrization of density functional dispersion correction ({DFT-D}) for the 94 elements H-Pu',
        'The Journal of Chemical Physics', '132', '154104', '2010', '10.1063/1.3382344'),
    'dudarev1998': (
        'S. L. Dudarev and G. A. Botton and S. Y. Savrasov and C. J. Humphreys and A. P. Sutton',
        'Electron-energy-loss spectra and the structural stability of nickel oxide: An {LSDA+U} study',
        'Physical Review B', '57', '1505--1509', '1998', '10.1103/PhysRevB.57.1505'),
    'dalcorso2016': (
        'A. Dal Corso', 'Elastic constants of Beryllium: a first-principles investigation',
        'Journal of Physics: Condensed Matter', '28', '075401', '2016', '10.1088/0953-8984/28/7/075401'),
    'lammps2022': (
        "A. P. Thompson and H. M. Aktulga and R. Berger and D. S. Bolintineanu and W. M. Brown and P. S. Crozier and P. J. in 't Veld and A. Kohlmeyer and S. G. Moore and T. D. Nguyen and R. Shan and M. J. Stevens and J. Tranchida and C. Trott and S. J. Plimpton",
        '{LAMMPS} - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales',
        'Computer Physics Communications', '271', '108171', '2022', '10.1016/j.cpc.2021.108171'),
    'openkim2011': (
        'E. B. Tadmor and R. S. Elliott and J. P. Sethna and R. E. Miller and C. A. Becker',
        'The potential of atomistic simulations and the knowledgebase of interatomic models',
        'JOM', '63', '17', '2011', '10.1007/s11837-011-0102-6'),
    'mace2022': (
        'I. Batatia and D. P. Kovács and G. N. Simm and C. Ortner and G. Csányi',
        '{MACE}: Higher Order Equivariant Message Passing Neural Networks for Fast and Accurate Force Fields',
        'Advances in Neural Information Processing Systems', '35', '11423--11436', '2022', '10.52202/068431-0830'),
    'chgnet2023': (
        'B. Deng and P. Zhong and K. Jun and J. Riebesell and K. Han and C. J. Bartel and G. Ceder',
        '{CHGNet} as a pretrained universal neural network potential for charge-informed atomistic modelling',
        'Nature Machine Intelligence', '5', '1031--1041', '2023', '10.1038/s42256-023-00716-3'),
    'sevennet2024': (
        'Y. Park and J. Kim and S. Hwang and S. Han',
        'Scalable Parallel Algorithm for Graph Neural Network Interatomic Potentials in Molecular Dynamics Simulations',
        'Journal of Chemical Theory and Computation', '20', '4857--4868', '2024', '10.1021/acs.jctc.4c00190'),
}

_COMPONENTS = {
    'nanoworks': ('nanoworks2026',),
    'ase': ('ase2017',),
    'qe': ('qe2009', 'qe2017'),
    'qe-gpu': ('qe2009', 'qe2017', 'qe2020'),
    'gpaw': ('gpaw2024', 'ase2017'),
    'pseudodojo': ('pseudodojo2018',),
    'jth': ('jth2014',),
    'phonopy': ('phonopy2023', 'phonopyimplementation2023'),
    'xc-pbe': ('pbe1996',),
    'xc-pw92': ('pw1992',),
    'xc-pz81': ('pz1981',),
    'xc-pbesol': ('pbe1996', 'pbesol2008'),
    'xc-hse03': ('pbe1996', 'hse2003'),
    'xc-hse06': ('pbe1996', 'hse2003', 'hse2006'),
    'xc-pbe0': ('pbe1996', 'pbe01999'),
    'method-dfpt': ('dfpt2001',),
    'method-d3': ('d32010',),
    'method-dft-u': ('dudarev1998',),
    'thermo_pw': ('dalcorso2016',),
    'lammps': ('lammps2022',),
    'asap': ('ase2017',),
    'openkim': ('openkim2011',),
    'mace': ('mace2022',),
    'chgnet': ('chgnet2023',),
    'sevennet': ('sevennet2024',),
}


def citation_keys(components):
    """Return unique reference keys in stable registry order."""
    selected = set()
    for component in components:
        if component not in _COMPONENTS:
            raise ValueError(f'Unknown citation component: {component!r}')
        selected.update(_COMPONENTS[component])
    return tuple(key for key in _REFERENCES if key in selected)


def render_bibtex(components):
    """Render the selected articles as UTF-8 BibTeX without network access."""
    fields = ('author', 'title', 'journal', 'volume', 'pages', 'year', 'doi')
    entries = []
    for key in citation_keys(components):
        lines = [f'@article{{{key},']
        lines.extend(f'  {field} = {{{value}}},'
                     for field, value in zip(fields, _REFERENCES[key]))
        entries.append('\n'.join(lines + ['}']))
    return '\n\n'.join(entries) + '\n' if entries else ''


def write_citations(directory, components):
    """Atomically write the selected bibliography in an existing directory."""
    content = render_bibtex(components)
    path = Path(directory) / 'Citations.bib'
    temporary = None
    try:
        with NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
                                prefix='.Citations-', delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(content)
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return path


def append_citations(directory, workflow, calculations, components):
    """Append one dated reference list for a completed calculation group."""
    components = tuple(components)
    keys = citation_keys(components)
    stamp = datetime.now().astimezone().isoformat(timespec='seconds')
    heading = f'## {stamp} — {workflow}: {", ".join(calculations)}'
    lines = [heading, '']
    for key in keys:
        author, title, journal, volume, pages, year, doi = _REFERENCES[key]
        title = title.replace('{', '').replace('}', '')
        lines.append(f'- {author}. {title}. *{journal}* **{volume}**, '
                     f'{pages} ({year}). https://doi.org/{doi}')
    if 'dalcorso2016' in keys:
        lines.append('- thermo_pw project: https://dalcorso.github.io/thermo_pw/')
    if 'asap' in components:
        lines.append('- ASAP3 project: https://asap3.readthedocs.io/en/latest/')
    path = Path(directory) / 'Citations.md'
    with path.open('a', encoding='utf-8') as stream:
        stream.write('\n\n' + '\n'.join(lines) + '\n')
    return path


def md_citation_components(engine, potential_style):
    """Select the MD engine and OpenKIM when used."""
    engine = engine.lower()
    if engine not in ('asap', 'lammps'):
        raise ValueError(f'Unknown MD engine: {engine}')
    components = ['nanoworks', 'ase', engine]
    if engine == 'asap' or potential_style.upper() == 'OPENKIM':
        components.append('openkim')
    return tuple(components)


def ml_citation_components(model):
    """Select the ML implementation, not an inferred checkpoint."""
    model = model.lower()
    if model not in ('mace', 'chgnet', 'sevennet'):
        raise ValueError(f'Unknown ML model: {model}')
    return ('nanoworks', 'ase', model)


def publish_simulation_citations(directory, workflow, calculations, components):
    """Report references without changing a completed simulation's status."""
    import sys

    try:
        path = append_citations(directory, workflow, calculations, components)
    except (OSError, ValueError) as exc:
        print(f'WARNING: Could not write calculation citations: {exc}', file=sys.stderr)
    else:
        print(f'Please cite the scientific components used: {path}')

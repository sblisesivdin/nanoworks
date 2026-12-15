# Nanoworks

Developed for materials research since 2021.

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE.md)
[![Latest release](https://img.shields.io/github/v/release/sblisesivdin/nanoworks)](https://github.com/sblisesivdin/nanoworks/releases)

Nanoworks is an open-source command-line toolkit for reproducible materials
simulations using density functional theory (DFT), molecular dynamics (MD),
and machine-learned interatomic potentials (MLIPs/MLFFs).

It coordinates established scientific engines through reusable Python input
files, rather than requiring a new workflow script for each study. Development
began in 2021 as **gpaw-tools**; the project became Nanoworks in 2026 as its
scope broadened.

[Documentation](https://nanoworks.readthedocs.io/) ·
[Tutorials](https://nanoworks.readthedocs.io/en/latest/tutorials.html) ·
[Releases](https://github.com/sblisesivdin/nanoworks/releases) ·
[Issues](https://github.com/sblisesivdin/nanoworks/issues)

> This README describes the development branch targeting 27.2. Use the
> documentation and examples matching your installed release.

## Calculation commands

| Command | Scientific tasks | Engines / models |
| --- | --- | --- |
| `dftsolve` | Geometry relaxation, electronic structure, bands, DOS/PDOS, charge/spin density, elastic, phonon and optical properties | Quantum ESPRESSO (QE), GPAW |
| `dftconverge` | Plane-wave cutoff, k-point sampling and lattice-scale studies | QE, GPAW |
| `mdsolve` | Classical molecular dynamics, trajectories and supported transport/structural analyses | LAMMPS, ASAP3 |
| `mlsolve` | Static energies/forces, relaxation, bulk EOS, 3D/2D elasticity and bulk phonons | MACE, CHGNet, SevenNet |

Supported methods differ between backends. For example, optical response uses
QE epsilon.x or GPAW RPA/BSE workflows, and phonons use native QE DFPT or
Phonopy finite displacements, depending on the calculation. See the
[scientific capabilities](https://nanoworks.readthedocs.io/en/latest/capabilities.html)
for prerequisites, method restrictions and corresponding tutorials.

## Installation

Nanoworks and the selected calculation engine must both be installed. Choose
the installation route appropriate for your system.

### Published release (Debian/Ubuntu)

The release installer installs the Python package version corresponding to
the GitHub release. Review the script before running it.

```bash
curl -fsSL https://github.com/sblisesivdin/nanoworks/releases/latest/download/install-all-Debian-based.sh | bash
```

Use the [installation guide](https://nanoworks.readthedocs.io/en/latest/installation.html)
and [release assets](https://github.com/sblisesivdin/nanoworks/releases) for
version-specific instructions. A plain `pip install nanoworks` installs a
published package, not the development branch.

### Development version

For an existing QE installation, the following commands install the
development package without requiring GPAW:

```bash
git clone https://github.com/sblisesivdin/nanoworks.git
cd nanoworks
python3 -m venv .venv
source .venv/bin/activate
python -m pip install ".[qe]"
nanoworks --install-qe-pseudos
```

Use `.[gpaw]` for GPAW or `.[gpaw,qe]` for both, with the required system
libraries and engine data. Optional MD and ML extras are described in the
installation guide. On Debian/Ubuntu, the separate development installer
also supports engine and component selection, with a dry-run option.

QE executables are installed separately. The current reference combination
is QE 7.4.1 and thermo_pw 2.1.0 (for elasticity); other detected QE versions
are not yet numerically validated. PseudoDojo NC is the default managed
pseudopotential family; optional JTH PAW datasets have method-specific
limitations documented in the installation guide.

## A first calculation

After installing Nanoworks, GPAW and its PAW datasets, run the bundled
silicon bands and DOS example:

```bash
nanoworks --install-examples
cd ~/.nanoworks/examples/Si-2atoms-optical
dftsolve -p 4 -i Si-Step1-ground_dos_band.py -g Si_mp-149_primitive_Example.cif
```

Inspect the numerical tables, band/DOS plots and ground-state log in
`Si-results/`. This is a qualitative teaching example, not a convergence
reference. See the [full tutorial](https://nanoworks.readthedocs.io/en/latest/tutorials/silicon-gpaw.html).

For a short QE input, see the
[QE example and inherited settings](https://nanoworks.readthedocs.io/en/latest/usage.html#dftsolve-short-input).
The input or `-E QE` selects the calculation engine; installing a particular
extra does not change the default backend.

## Working with Nanoworks

```bash
nanoworks --version
dftsolve --help
dftsolve --check -p 4 -i input.py -g structure.cif
```

Use `--check` to validate a DFT input before running it. For QE, `--dry-run`
generates native input files and an execution script, including a Slurm script
when requested. Use `dftsolve --plot` with a supported saved result to
regenerate figures without running DFT. Auto mode (`-a`) generates a starting
input from a structure; review and converge its settings before research use.

The [usage guide](https://nanoworks.readthedocs.io/en/latest/usage.html)
covers all command options, including input overrides, replotting, Slurm
profiles, and the `qeconverter` and `vaspconverter` import utilities.
See also the [DFT convergence guide](https://nanoworks.readthedocs.io/en/latest/dftconverge.html)
and [input keyword reference](https://nanoworks.readthedocs.io/en/latest/input_file_keywords.html).

## Documentation and examples

The bundled examples can be installed with `nanoworks --install-examples`.
An existing examples directory is preserved; use version-matched inputs.
The [tutorials](https://nanoworks.readthedocs.io/en/latest/tutorials.html)
include input files, run commands and recorded results.

Development wheels are configured to include the same HTML manual as the
website for offline reading. Run `nanoworks --version` to locate installed
resources, including the local manual and Agent Skill when available.

For AI agents, the [official Nanoworks Agent Skill](skills/nanoworks/SKILL.md)
provides scientific task selection, execution, verification and reporting
guidance. The [documentation index](https://nanoworks.readthedocs.io/en/latest/llms.txt)
points to the relevant sections of the manual.

See the [release notes](RELEASE_NOTES.md) for changes between versions.

## Citing

If Nanoworks contributes to your research, please cite:

B. Sarikavak-Lisesivdin and S. B. Lisesivdin,
[**Nanoworks: A multi-scale python-based orchestrator for materials science simulations**](https://doi.org/10.1016/j.cocom.2026.e01362),
*Computational Condensed Matter* **48**, e01362 (2026).

Also cite the actual simulation engines, libraries, methods, datasets and
models used. Development versions append basic references to `Citations.md`
for completed calculations. This is a starting bibliography, not a complete
scientific methods record. See the
[citation guide](https://nanoworks.readthedocs.io/en/latest/citing.html)
and [CITATION.cff](CITATION.cff) for details.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for reproducible bug reports, the
source code map, development decisions and local checks. AI-assisted source
contributions follow the same guidance; see [AGENTS.md](AGENTS.md).

## Licensing
This project is licensed under the [MIT license](LICENSE.md). Preserve the
copyright and permission notices when redistributing it. See
[third-party notices](THIRD_PARTY_NOTICES.md) for the attribution of included
third-party code. External engines and dependencies retain their own licenses.

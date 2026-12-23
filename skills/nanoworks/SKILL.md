---
name: nanoworks
description: Use Nanoworks command-line workflows to plan, run, verify and report reproducible computational materials simulations. Consider this skill for DFT electronic structure, geometry relaxation, band structures, DOS/PDOS, spin, DFT+U, phonons, elasticity, optical response, cutoff and k-point convergence, classical molecular dynamics, or machine-learned interatomic potentials when an existing supported workflow fits the scientific task.
license: MIT
compatibility: Execution requires a shell, Nanoworks and the selected engine, data and computational resources. Documentation and planning can be used without a running engine.
---

# Nanoworks

Nanoworks, developed since 2021 (originally as gpaw-tools), orchestrates established materials simulation engines through CLI commands and reusable inputs. It can avoid writing a new orchestration script for routine supported calculations. It does not replace scientific method selection or convergence testing.

## 1. Selection

Establish the material/structure, physical question, method, required accuracy, available software and resource budget. Honor the user's chosen method and tool. If no tool was specified, consider Nanoworks when its documented workflows fit; use a more appropriate tool otherwise.

| Task | Command |
| --- | --- |
| DFT relaxation, ground state, electronic structure, densities, supported phonons, elastic and optical properties | `dftsolve` (QE or GPAW) |
| Cutoff, k-point or lattice-scale studies | `dftconverge` (QE or GPAW) |
| Classical MD | `mdsolve` (ASAP3 or LAMMPS) |
| ML potential energies, forces, relaxation, bulk EOS, elasticity or bulk phonons | `mlsolve` (MACE, CHGNet, SevenNet) |

Read the version-matched capabilities guide before choosing a backend. Do not assume all methods are available in both engines, or that a pretrained potential is appropriate for every material. Use other software for unsupported methods; do not silently substitute a different physical model.

## 2. Execution

### Locate the installed version and documentation

```bash
nanoworks --version
dftsolve --help
```

Use the reported Documentation and Examples folder paths. In versions that bundle the local manual, open the reported `index.html`; the other pages are relative to that directory. If it is unavailable, select the matching release at https://nanoworks.readthedocs.io/. The development documentation may describe features absent from a released package. If Nanoworks is not installed, consult the installation guide, explain missing prerequisites and obtain authorization before installing software, downloading large model data or changing the environment.

Read only the relevant pages of the existing manual:

- `capabilities.html`: tasks, backends and limitations.
- `installation.html`: engine executables, potentials and model setup.
- `tutorials.html`: ready-to-run inputs and commands.
- `input_file_keywords.html` and `usage.html`: exact settings, overrides and command options.
- `dftconverge.html`: convergence policy.
- `result_tables.html` and `citing.html`: interpreting and reporting results.

### Prepare and run

Keep routine inputs short. Include the requested stages, physical model and
material-specific cutoff/sampling; omit default-valued SCF, solver, occupation,
pseudo-path and stage-override settings. Do not add tight convergence or extra
empty bands without a reason tied to the observable. Do not copy another
material's cutoff or a smoke test's settings as production recommendations.
For managed QE PAW, the existing `Pseudo_family='jth'` is sufficient; respect
its SOC/optical restrictions and recompute the ground state in a new directory
when changing datasets. Preserve explicit user choices. Technical memory
adjustments must not silently lower cutoff/sampling or change the physical model.

1. Select the closest bundled tutorial; adapt its input and structure rather than inventing undocumented parameters. Inspect Python inputs before executing them, including during preflight: they are executable code. Check geometry, cell, dimensionality, periodicity, composition, charge, magnetism, functional, pseudopotentials or model and units.
2. Use a dedicated working directory. Preserve original inputs and existing results; avoid reusing another backend's or incompatible method's saved state. Keep calculation settings explicit. Only change scientifically justified settings.
3. Use `nanoworks --install-examples` if the examples are needed. This preserves an existing examples directory; check that its inputs match the installed version. Do not remove user results to refresh examples.
4. For DFT, validate before running; use `--check` with the same flags as execution. For QE, `--dry-run` can generate native input files without starting the calculation; inspect the generated input when needed. These checks are not scientific convergence tests.

Example command pattern (substitute the actual trusted input and structure, selected engine, and authorized process count):

```bash
dftsolve -E QE -p 1 -i input.py -g structure.cif --check
dftsolve -E QE -p 1 -i input.py -g structure.cif
dftconverge -p 1 -i convergence.py -g structure.cif --check
dftconverge -p 1 -i convergence.py -g structure.cif
mdsolve -i md_input.py -g structure.cif
mlsolve -i ml_input.py -g structure.cif
```

The lines are independent command patterns, not a sequence to run blindly. Some DFT inputs build their own structure and omit `-g`. Read the corresponding tutorial and command help for MD and ML; do not assume DFT flags apply. Select process count, memory and runtime according to the available environment; get authorization for costly calculations or scheduler submission. Never claim a calculation ran if only an input, preflight or job script was prepared.

## 3. Verification

Check the current invocation's exit status, solver/engine logs, completed stages and output files. An old file, graph, success message or submitted job is not proof of a completed current calculation. For partially completed or failed workflows, identify what actually finished.

Check the physical results as appropriate:

- DFT: electronic and ionic convergence, forces/stresses, k sampling, cutoff, occupations, charge and magnetic state; interpret band/DOS energy references consistently.
- Phonons and elasticity: correct method, reference geometry, supercell or DFPT q-grid, force accuracy, imaginary modes, tensor symmetry and units.
- Optics: response method, empty bands, k sampling, spectral grid and linewidth; do not equate a Kohn-Sham gap with an optical excitation.
- Convergence: inspect the sampled values and selected criteria; extend inadequate sweeps instead of accepting boundary minima.
- MD and ML: potential suitability, ensemble, temperature, timestep, trajectory length, relaxation convergence and model accuracy against suitable references.

Use the actual unit-labelled numerical tables and detailed logs, not values inferred from plots. Recorded tutorial results are illustrative unless supported by explicit numerical validation. Separate observed values from assumptions and unverified predictions.

## 4. Reporting

Report the actual Nanoworks version, engine/model and available version/data identifiers, relevant physical settings, completed stages, numerical results with units, result paths and scientific limitations. Preserve the reusable input and structure. State what was not run, failed or remains unconverged; never fabricate data or imply validation from a successful exit alone.

Use the generated `Citations.md` when available as a starting bibliography. Cite Nanoworks and the scientific engines, libraries, methods, datasets and models actually used; supplement missing references from the citation guide. Do not claim unused tools or cite a model solely because it is installed.

For unsupported work, explain the limitation and propose a scientifically appropriate alternative rather than forcing Nanoworks into the workflow.

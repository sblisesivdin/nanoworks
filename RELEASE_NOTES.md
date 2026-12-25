## Release Notes

### Version 27.2.0rc0 - Development (unreleased)

- Limit numerical threads before loading libraries so dftsolve without -p uses one CPU core, like -p 1; retain one thread per MPI process with -p N.

- Remove redundant Pseudo_xc and Pseudo_accuracy input controls; infer the reference from XC and use the managed standard table in DFT and convergence workflows.

- Remove Projected_band_plot; a nonempty Projections list selects projected bands and an empty list selects plain bands.

- Use available UPF wavefunction-cutoff hints in QE auto inputs; retain explicit values and the 450 eV fallback when recommendations are missing.

- Shorten DFT examples, separate advanced keyword controls, and document a minimal JTH PAW electronic workflow.

- Reduce QE wavefunction and mixing-workspace memory with disk-backed multi-k-point storage and bounded workspaces, without new input keywords.

- Simplify solver terminal output, retain high-symmetry point labels, and write citation histories silently while preserving warnings and result files.

- Avoid repeating the DFT structure summary after GPAW MPI restart or stage separation.

- Report native RPA broadening and frequency-grid resolution in optical preflight and result summaries without changing Opt_eta or engine defaults.

- Report effective QE sampling in preflight and reject invalid or fractional mesh values instead of silently truncating them; preserve existing sampling defaults and override priorities.

- Streamline the README into a project overview, installation entry points and first calculation, with detailed command and scientific references in the shared manual.

- Report the selected auto-mode k-point settings after CLI overrides, clarify starting defaults and add direct navigation from tutorials to first calculations and the keyword reference.

- Make the project's development history since 2021 visible in the README, About page, package metadata, version report and agent documentation.

- Report missing, malformed or unavailable Python DFT inputs through the existing configuration error path, retaining machine-readable preflight errors; handle malformed convergence inputs without a traceback.

- Use the same example-directory lookup for discovery and installation; report the source Agent Skill in editable checkouts without requiring an HTML build.

- Mark an ML static result as failed when loading its calculator fails, preventing stale successful energies and forces from being mistaken for current results.

- Document source navigation and existing development decisions for contributors, add repository agent instructions, and replace generic issue templates with scientific CLI reporting guidance.

- Add the official provider-independent Nanoworks Agent Skill and a version-relative llms.txt documentation index; include both in the web and bundled HTML manuals.

- Clarify DFPT versus finite-displacement phonon inputs, add missing companion tutorial inputs, and document additional backend and result-directory precautions.

- Clarify tutorial version matching, result-directory reuse, QE SOC/optical prerequisites and the historical GPAW SOC DOS limitation without changing scientific example settings.

- Generate the local HTML manual from the shared Sphinx sources during wheel builds, report its location in nanoworks --version, and use the Read the Docs version-specific canonical URL online.

- Align project descriptions and package discovery metadata with the command-line scientific workflow; add a task-oriented capabilities guide linked to existing tutorials.

- Save ML static energies, maximum atomic forces and evaluation status in a unit-labelled result table; document how to locate and interpret solver outputs.

- Append basic engine and model implementation citations to Citations.md after successful mdsolve and mlsolve invocations.

- Cite thermo_pw and effective Hubbard U for applicable completed DFT calculations, including independent elastic calculations and convergence SCFs.

- Append dated, human-readable citation histories to Citations.md for dftsolve and dftconverge, preserving references from earlier runs.

- Add repository citation metadata in CITATION.cff and extend the offline bibliography with explicit XC and method-specific references.

- Add the initial offline citation registry and deterministic BibTeX writer for explicitly selected DFT workflow components, and update citation guidance. Automatic runtime collection is not yet connected.

- Preserve the historical non-ZORA SOC approximation in GPAW band and DOS postprocessing across the new SOC API, and clarify GPAW-specific installation requirements.

- Preserve the existing hybrid GPAW calculator policy when loading ground states for electron-density export.

- Check the requested GPAW MPI process count and ASE communicator in launched calculation processes before loading calculation inputs.

- Preserve explicit GPAW MPI backend choices, allow GPAW to select its default when unset, and reject contradictory multi-process serial requests.

- Launch parallel GPAW through the current Python environment in dftsolve and dftconverge, rather than a potentially unrelated gpaw executable on PATH.

- Record the QE saved-state producer version and warn when a completed companion calculation reports a different QE version.

- Record QE companion-program versions for DOS, projections and density, and apply the existing version warning to optical postprocessing.

- Distinguish the QE version reported by thermo_pw from its reference release in elastic results and dry-run plans.

- Return a successful exit status for dftsolve and mdsolve version queries.

- Reject unknown Nanoworks CLI arguments and report failed example installation with a nonzero exit status.

- Add optional JTH v2.0 PBE/LDA-PW PAW installation and selection; retain PseudoDojo NC as default.

- Order tutorials by result clarity and add concise qualitative-result notes.

- Present one flat tutorial list with annotated bundled inputs, direct run commands and concise result explanations.

- Simplify bundled DFT inputs and tutorial guidance; separate GPAW/QE HSE examples and correct conversion commands.

- Generate shorter qeconverter inputs with standard result directories; add a concise QE input guide.

- Report missing GPAW dependencies in preflight without importing the numerical engine.

- Resolve partial stage k-meshes from ground density and the final cell.

- Inherit omitted QE DOS/Band counts from saved states or the planned ground calculation.

- Reload edited inputs without module-name caching.

- Write compact auto inputs and correct automatic k-point meshes to use reciprocal-cell density.

- Inherit ground occupations for optics; infer omitted QE optical band counts and reject occupied-only bases.

- Select phonon paths from the final cell when omitted; retain explicit paths and report the selection.

- Infer omitted QE density cutoffs from UPF hints; report actual cutoffs and retain explicit ratios.

- Resolve QE PseudoDojo choices from XC/SOC in dftsolve and dftconverge; retain manual UPF overrides.

- Validate phonon cache versions and SCF input ranges; retain Python 3.8 DAT/CSV reader compatibility.

- Strengthen offline documentation checks and validate Si RPA spectra, energy windows, and CSV output.

- Separate tutorial workflows from validation references; add material-adaptation guidance and clarify phonon, SOC and defect checks.

- Add Si QE/GPAW matched-linewidth examples, reproducible optical diagnostics and clean CSV exports.

- Audit QE/GPAW Si RPA spectra, linewidth conventions and peak sampling; verify spectra from the published reference ZIPs without changing runtime behavior.

- Add verified QE silicon DFPT phonon/DOS tutorial; distinguish raw acoustic residuals from ASR-corrected output.

- Add an archived QE Al DFPT phonon tutorial with recorded dispersions, DOS, harmonic thermal data and numerical checks.

- Reject unrestricted QE variable-cell relaxations when the final SCF stress violates the target pressure tolerance.

- Audit the invalid QE MoS2 D3 relaxation and recorded spectra; fix its bundled instructions and pause its batch smoke run.

- Mark asymmetric elastic tensors as inconclusive for physical stability, while retaining the positive-definite diagnostic.

- Add an audited QE Si/thermo_pw elastic tutorial with the original tensor and moduli.

- Separate disconnected QE phonon-path segments when plotting, avoiding artificial branches.

- Audit the recorded NiO QE+U AFM phonons, DOS mode count and residual-force limits in a tutorial.

- Align QE DOS/PDOS and band energy zeros to the ground SCF, with NSCF fallback.

- Add a verified QE WSe2 SOC tutorial with K splittings and the historical DOS energy-reference audit.

- Verify the recorded QE silicon convergence choices, lattice fit and k-point sampling limits.

- Reject QE relaxed structures when the final recalculated forces exceed the requested tolerance.

- Audit three QE ZnO records, reject the invalid archived geometry and document band/DOS reference alignment.

- Add a ZnO GPAW tutorial auditing the contracted Hubbard cell, unmatched cutoffs and reproducible band/orbital results.

- Add a checked WSe2 GPAW SOC tutorial with K-point splittings, sampled gaps and an explicit historical DOS limitation.

- Match full-BZ GPAW SOC DOS weights to the eigenvalues collected across MPI ranks.

- Fit GPAW elastic tensors in input Cartesian axes; retain normal/shear couplings and report fit residuals and raw asymmetry.

- Audit TiC GPAW deformation data, expose the cubic fit-frame error and qualify the historical elastic constants; add reproducible diagnostics and electronic repeat checks.

- Extend the convergence tutorial with checked GPAW sweeps, actual meshes and lattice-fit limits; clarify density units.

- Add a checked Si GPAW BSE tutorial with eigenvalues, spectra and explicit sum-rule diagnostics.

- Add a checked Si GPAW RPA tutorial with staged/combined spectra and local-field comparisons.

- Add a checked Si GPAW phonon tutorial with acoustic/optical branches, DOS mode counting and shifted-mesh guidance.

- Reject legacy GPAW hybrid path-SCF bands before execution; keep ground-state/DOS available with Band_calc=False.

- Add a checked Si HSE06 ground-state/DOS tutorial and document the legacy GPAW hybrid-band limitation.

- Unify tutorials and examples, combine community guidance, and remove duplicate navigation entries.

- Run tutorials from installed examples and add recorded result figures to the tutorial guide.

- Add a bulk MoS2 GPAW reference tutorial with band, orbital and cell-relaxation checks.

- Add a pristine/vacancy graphene tutorial explaining k-point sampling and DOS checks.

- Add a neutral/charged graphene-vacancy tutorial with verified electron counts and explicit spectral and electrostatic limitations.

- Add a Cr2O GPAW spin tutorial with band/PDOS figures and explicit DOS and real-space density checks.

- Validate the GaAs GPAW tutorial against a repeated run and add reproducible atomic-PDOS figures.

- Add an Al GPAW phonon tutorial with recorded spectra, harmonic thermal curves and an explicit Gamma-mode artifact analysis.

- Add a QE silicon optics tutorial with recorded DAT spectra, reproducible figures and numerical consistency checks.

- Make the source checkout importable in Sphinx configuration for Read the Docs builds without installing solver dependencies.

- Keep the successful smoke settings in the examples: 61-point HSE bands and a 1400 eV shared ZnO reference cutoff.

- Let QE expand hybrid band k+q points once and select bands/projections from its reported additional-point range.

- Add a higher-cutoff QE ZnO reference retry input while preserving the GPAW reference settings.

- Use Fermi-Dirac occupations in the silicon HSE example to avoid the QE 7.4.1 cold-smearing charge-search failure.

- Run thermo_pw elasticity with the supplied ibrav=0 cell and standard strains, preserving the input tensor axes.

- Disable time-reversal k-point reduction in QE optical NSCF inputs, including dry-run decks.

- Allow standalone QE elasticity without a saved ground state while preserving post-processing state and geometry checks.

- Read matdyn phonon frequencies with or without the QE q-point weight column.

- Fix the missing Phonopy band-path helper import in GPAW phonon calculations.

- Add GaAs and TiC GPAW tutorials with recorded figures, numerical reference files and physical interpretation under Examples.

- Select the default band path from the calculation cell instead of assuming LGL for every lattice; explain unavailable QE path labels using the current cell's points.

- Retry pp.x density export once without MPI after a completed run reports improper MPI shutdown, retaining both logs and requiring retry success.

- Resolve QE band energy references from the current ground-state result or the latest SCF, RELAX or VC-RELAX log.

- Read relaxed QE magnetic species such as Ag1/Ag2 as their chemical elements, preserving atom order, initial moments and isotope masses.

- Reject malformed QE pseudo registries and missing or empty managed UPFs before calculations, with the installation repair command in errors.

- Reinstall managed QE pseudopotentials when manifests are invalid, set versions differ or registered UPF files are missing or empty.

- Show a shared command-and-version startup line for dftsolve, mdsolve and mlsolve without repeating it in internal GPAW processes.

- Replace deprecated ASE calculator attachment calls in GPAW ground-state and phonon force workflows.

- Reject non-finite GPAW elastic samples before caching, retry their smaller strains and stop early on invalid reference stress.

- Honor GPAW SCF iteration limits and solver profiles in elastic deformations, invalidate older caches and log every skipped strain point.

- Stop GPAW elastic reporting when the fit cannot determine all independent constants or returns non-finite coefficients.

- Correct GPAW cubic shear stiffness and hexagonal constant ordering when reconstructing full elastic tensors.

- Replace deprecated ASE spacegroup queries with structure-specific symmetry datasets in DFT structure reports and elastic diagnostics.

- Pass the configured XC functional to GPAW LCAO ground-state calculations and their D3 correction instead of relying on calculator defaults.

- Stop elastic tensor fitting when a strain direction lacks positive or negative samples, including cached runs.

- Validate GPAW optical-state atom ordering and restore its saved geometry before response exports.

- Reject incompatible GPAW band-state spin channels and atom ordering before writing labelled band results.

- Validate GPAW DOS/PDOS atom ordering and spin channels against the loaded state before exporting tables.

- Build GPAW phonon displacements from saved ground-state geometry, retaining configured isotope masses and converged spin order.

- Use saved GPAW geometry for density exports and reject incompatible atom/spin records while preserving isotope masses.

- Use saved ground-state geometry and converged magnetic order for GPAW elastic deformations.

- Stop GPAW workflows when geometry optimization reaches the step limit without convergence.

- Publish elastic trajectory caches atomically and propagate write failures across MPI ranks.

- Validate elastic deformation caches against ground state, strain sampling and electronic settings; recompute unverified or stale records.

- Preserve GPAW D3 in phonon forces and invalidate force caches when dispersion changes.

- Release full GPAW calculators after each elastic deformation while retaining energy, force and stress results.

- Apply GPAW D3 to reference and strained elastic stresses; avoid older uncorrected D3 deformation caches.

- Fix new GPAW phonon parameter access, NiO input validation and missing D3 preflight checks; correct Cr2O example output descriptions.

- Queue GPAW/QE DFT examples in isolated run folders with per-stage logs and failure status; fix the ZnO QE example command.

- Explain the silicon convergence example, parameter propagation and selection versus plot references.

- Keep tutorials focused on Nanoworks commands, outputs and brief physical interpretation.

- Clarify release/development installation and add step-by-step silicon and QE spin tutorials with DAT result interpretation.

- GPAW band plots and tables share E-Ef; unavailable hybrid references stop the calculation.

- GPAW magnetic bands apply SOC; unsupported SOC projected bands stop before calculation.

- GPAW projected bands assemble distributed band weights and propagate plot failures.

- GPAW DOS/PDOS uses the prepared DOS state; total and SOC DOS use GPAW state weights.

- GPAW spin labels and dimensionless density polarization are corrected; regenerate older spin-labelled results.

- GPAW band DAT exports avoid MPI file races and report write failures; QE projected-band writes preserve existing tables on failure.

- GPAW/QE bands export KPath DAT coordinates and symmetry labels for JSON-free replotting.

- --plot supports PDOS and SOC-DOS tables; DOS/PDOS/band figure writes preserve existing PNGs on failure.

- --plot redraws saved GPAW/QE band DAT files, including spin channels, without calculator states.

- Numerical result tables use DAT with one unit-bearing header token per column; no duplicate CSV is produced.

- Optical and DOS DAT tables can be replotted directly; legacy CSV reading remains supported.

- dftsolve --plot redraws saved optical and DOS results in their result directory without DFT calculations.

- GPAW/QE and saved optical results share one plotter; failed figure writes release Matplotlib resources.

- Optical summaries store portable relative table paths; the reader verifies table hashes and supports older summaries.

- Silicon optical examples add combined Ground+BSE and clarify band windows, fresh-process execution and result checks.

- GPAW/QE optics exports JSON summaries with active settings, actual energy grids and completed table hashes.

- GPAW optics checks saved ground-state spin channels before preparing wavefunctions, including hybrid-state reuse.

- GPAW BSE validates band selections before wavefunction preparation and rejects empty, duplicate or out-of-range indices.

- GPAW BSE now applies Opt_shift_en as a scissors correction without shifting the requested photon-energy grid.

- Unsupported GPAW optical modes and spin-dependent BSE stop before ground-state loading and full diagonalization.

- GPAW RPA/BSE optical tables share stable conversion and atomic writes; LFC x-direction absorption now uses its own extinction coefficient.

- Optical property conversion uses a shared stable complex-square-root calculation, preserving weak absorption in QE spectra.

- The Slurm profile template is bundled under nanoworks/examples and included by --install-examples.

- GPAW optical export failures stop all MPI ranks and stale files from other methods are ignored; QE optical tables are replaced atomically.

- Optical plots and QE derived tables reject malformed spectra; all QE directions are checked before replacing previous tables.

- Optical workflows validate method-specific numerical inputs before engine execution, without truncating fractional band/grid counts.

- GPAW RPA optics applies Opt_nblocks to response matrices and resolves automatic blocks under the optical MPI process count.

- QE phonon manifests, force records and summaries share the atomic JSON writer.

- GPAW/QE phonon summaries retain physical signatures, Phonopy versions and analysis settings; QE also records the numerical force-constant hash.

- Phonon exports reject inconsistent mode counts and malformed DOS/thermal arrays; QE force constants are written atomically.

- GPAW/QE phonon analysis validates edited meshes and thermal ranges; QE also checks band-path dimensions and boolean switches before force execution or exports.

- QE phonon plans bind physical geometry and ordered force jobs to a signature; altered or older unsigned plans require regeneration before reuse.

- GPAW phonon analysis validates editable band q-point segments before result exports; invalid paths retain archived force constants for retry.

- Saved final-geometry reuse checks atom count and element ordering even with default masses, protecting per-site electronic settings from mismatched structures.

- Saved final-geometry reuse preserves explicit ASE masses for GPAW/QE and rejects mismatched atom counts or element ordering.

- Finite-displacement preflight reports ASE masses and rejects invalid final-structure masses before engine execution or output-directory creation.

- GPAW phonon force-constant caches verify content hashes, units and completion metadata; invalid constants are rebuilt from compatible verified displacement forces.

- GPAW/QE finite-displacement phonons preserve ASE atomic masses in conversions and analysis plans; mass-only changes retain compatible electronic forces.

- QE phonon force caches validate numerical content hashes and units; altered or older unhashed records are recomputed individually and rejected by analysis-only retries.

- The legacy installer URL preserves the 26.8 workflow and package pin; development installation uses a separate script and the current source branch.

- Debian installation separates QE/GPAW engine and MD/ML component choices, installs QE pseudopotentials when selected and provides an installation-plan dry run.

- GPAW/QE Phonopy frequency analysis uses the supported q-point API, batches QE band points and rejects incomplete/nonfinite frequency results.

- AFM phonon conversion tests use a body-centred magnetic cell for symmetry discovery and separately check arbitrary-basis atom/moment roundtrips.

- GPAW Al/Si and QE NiO phonon examples document force recovery, analysis-only commands, retained files and signed-frequency diagnostics.

- GPAW phonon analysis can be repeated from an archived plan without GPAW or force SCFs; geometry, provenance, force-constant hashes and Phonopy versions are checked.

- Phonon parameters are validated before calculations; preflight reports the method, mesh and finite-displacement supercell size or native DFPT q-point grid.

- GPAW phonon forces retain the ground-state electronic settings and magnetic moments; incompatible force caches are recomputed.
- GPAW phonons resume individually verified displacement forces after interruptions, recover corrupt caches and reuse forces when only the acoustic sum rule changes.
- GPAW phonon exports run on MPI root, report workflow status and signed mesh diagnostics, and write separate DOS tables; required export failures stop the workflow.
- QE Hubbard-U phonons use Phonopy finite displacements and native pw.x forces, with spin/U settings, resumable forces and dry-run/Slurm support.
- QE finite-displacement postprocessing requires verified force records, supports analysis-only retries, and reports signed q-mesh frequencies, imaginary-mode diagnostics and workflow status.
- QE finite-displacement dry-run/Slurm decks resume matching force records and stop on altered inputs or pseudopotentials.
- QE phonon force plans and records track pw.x content hashes and reject forces from inconsistent executables; analysis-only retries do not require QE installed.

- `mdsolve` adds LAMMPS NVE and NPT molecular dynamics while retaining the common NVT Langevin workflow with ASAP3 and LAMMPS.
- The `mdsolve` examples and documentation are renewed for the ASAP3/LAMMPS backend workflow and ensemble selection.
- Pressure and volume are included in common MD energy outputs.
- LAMMPS `mdsolve` runs can optionally perform pre-MD energy minimization.
- LAMMPS `mdsolve` can calculate mean squared displacement, radial distribution functions, and velocity autocorrelation functions and export them to CSV.
- Diffusion coefficients can be estimated from the linear MSD region.
- Species-resolved MSD is available for selected elements.
- Species-resolved diffusion coefficients can be obtained from the selected MSD groups.
- Pair-resolved RDF is supported for selected element pairs.
- Green-Kubo diffusion coefficients can be estimated from VACF integration.
- Long LAMMPS MD runs can write periodic/final restart checkpoints and continue from a saved restart state.
- LAMMPS trajectory and thermodynamic output cadence can be reduced for long runs while preserving the exact final frame.
- `mdsolve` supports native LAMMPS EAM/alloy, EAM/fs, Tersoff, and Stillinger-Weber potential files in addition to OpenKIM.
- LAMMPS MD can run a separate equilibration segment before production analyses.
- LAMMPS NVT supports both Langevin and Nose-Hoover thermostats.
- LAMMPS NPT supports isotropic, anisotropic, and selected-axis pressure coupling modes.
- LAMMPS NPH ensemble is available with the same pressure-coupling controls.
- NPT/NPH can use independent x/y/z target pressures.

- `mlsolve` adds bulk phonon bands, DOS and imaginary-mode diagnostics with ML potentials.

- `mlsolve` adds 3D/2D elastic tensors, internal relaxation, GPa/N/m outputs, derived moduli and stability diagnostics.

- `mlsolve` adds bulk EOS with volume scans, fixed-cell atomic relaxation, V0/B0/B' fits, raw data, JSON and PNG outputs.

- `dftsolve -E/--engine` overrides the input backend; repeatable `-s/--set Keyword=value` overrides apply before validation and are recorded for each workflow.
- Source files carry MIT SPDX notices; source and wheel distributions include the project license and preserved third-party attribution.
- QE SOC projected-band inputs preserve explicit `j` selections; unsupported backend combinations fail early.
- QE projected bands warn when a selection matches no atomic states and export the matching state count to CSV.
- QE projected-band workflows export referenced energies and selection weights to CSV; SOC parsing validates allowed `m_j` values and rejects nonfinite or negative weights.
- QE spin-orbit projected bands now preserve `projwfc.x` total-angular-momentum states and support optional `j`-resolved selections in `Projections`.
- QE spin-orbit DOS workflows now run `projwfc.x` and export total-angular-momentum-resolved `l_j` PDOS columns without mislabeling them as Cartesian orbitals.
- Nonmagnetic PBE QE spin-orbit workflows now support total pseudo-valence density output through `Density_calc = True`, with saved-state SOC validation before `pp.x` runs.
- QE DOS now uses the same Fermi, midgap, or highest-occupied energy-reference policy as QE bands, so semiconductor and SOC DOS workflows do not require a literal Fermi-energy line in the QE output.
- `SOC_calc = True` now enables native noncollinear QE spin-orbit Ground, DOS/PDOS, Band/projected-band, and total-density workflows and automatically selects the managed fully-relativistic PseudoDojo set. Magnetic SOC and hybrid SOC remain explicit unsupported combinations.
- QE post-processing validates the saved state's `noncolin` and `spinorbit` metadata, preventing SOC and non-SOC ground states from being mixed accidentally.
- This Nanoworks version supports Quantum ESPRESSO 7.4.1; a different detected QE version now emits a warning and the calculation continues.
- ``dftsolve`` no longer suppresses Python warnings globally, so QE version compatibility warnings remain visible to users.
- Nanoworks installers leave QE and thermo_pw externally managed and state the supported QE 7.4.1/thermo_pw 2.1.0 pair explicitly.
- QE elastic calculations use thermo_pw 2.1.0 as the primary driver with ``scf_elastic_constants`` and the advanced elastic algorithm. The Python ``elastic`` workflow remains GPAW-only.
- QE thermo_pw results include the 6x6 elastic tensor and parsed Voigt, Reuss, and Voigt-Reuss-Hill bulk, Young, shear, and Poisson properties in a Nanoworks summary.
- QE thermo_pw elastic results automatically identify slab geometries and report vacuum-corrected in-plane stiffness, Young and shear moduli, and Poisson ratios in N/m; explicit dimensionality and normal-axis overrides are available.
- QE elastic summaries report tensor asymmetry, stiffness eigenvalues, condition number, and positive-definite mechanical stability for the resolved 3D or in-plane 2D stiffness matrix.
- QE elastic workflows validate and expose thermo_pw's canonical elastic-constant data files, preserve raw QE diagnostics, and retain a complete tensor when derived Voigt/Reuss/Hill values are unavailable.
- QE Slurm dry runs preserve thermo_pw's standard-input execution model instead of incorrectly adding the ``-i`` option.
- QE `pw.x` SCF inputs can explicitly request stress, and the final raw stress tensor and pressure are parsed in kbar.
- `vdW_calc='D3'` now enables Quantum ESPRESSO's native Grimme-D3 correction across every `pw.x` stage.
- Portable `Wavefunction_cutoff` replaces `Cut_off_energy`; `Density_cutoff_ratio` controls QE `ecutrho` and defaults to four times the wavefunction cutoff.
- `EXX_kpoint_density` optionally controls the QE exact-exchange q-grid while preserving QE's native default when omitted.
- `EXX_cutoff` optionally controls QE `ecutfock` in eV and must exceed the wavefunction cutoff.
- Portable electrostatic settings propagate through all QE `pw.x` stages; `Electrostatic_boundary='isolated-2d'` with a z normal writes `assume_isolated='2D'`, while unsupported axes and dipole corrections fail explicitly.
- Hybrid functional aliases, exact-exchange controls, and backend support are normalized and validated by one engine-neutral resolver.
- Hybrid stage capabilities are validated before execution; unsupported GPAW and QE hybrid workflows now fail consistently.
- Engine-independent `SCF_accuracy`, `SCF_max_steps`, `SCF_mixing` and `Electronic_solver` settings replace GPAW-specific convergence and mixer keywords.
- GPAW and QE translate the same SCF intent to their native convergence, iteration, mixing and eigensolver controls.
- Engine-neutral `Occupation_scheme` and `Smearing_width` replace the GPAW-shaped `Occupation` dictionary for ground-state occupations and smearing.
- `DOS_integration` and `DOS_width` provide the same smearing or tetrahedron DOS intent to GPAW and QE; tetrahedron is the default and the backend-specific `DOS_occupation` setting is removed.
- Engine-neutral `Hubbard_U = {'Element-nl': energy_ev}` replaces GPAW-shaped `Setup_params` and is translated to native GPAW and QE forms.
- Engine-neutral `Pseudo_family`, `Pseudo_xc`, `Pseudo_relativistic`, `Pseudo_accuracy`, `Pseudo_dir`, and `Pseudopotentials` settings configure QE resources without `QE_*` workflow keywords.
- `dftsolve` now honors scalar- or fully-relativistic pseudopotential selection consistently across every native QE stage and dry run.
- Portable `Geometry_optimizer`, `Geometry_force_tolerance`, `Geometry_max_step`, and `Geometry_max_steps` replace the old ASE-oriented optimization keywords.
- Geometry step limits are enforced by both GPAW/ASE and QE (`nstep`).
- `Hydrostatic_pressure` is consistently interpreted in GPa; GPAW converts it to ASE's internal pressure unit and QE converts it to kbar.
- Removed or misspelled `dftsolve` keywords now fail clearly instead of being silently ignored.
- `qeconverter` and `vaspconverter` map native electronic thresholds to portable SCF accuracy profiles.
- Native Quantum ESPRESSO support covers PBE ground-state, fixed-cell and variable-cell geometry optimization, DFT+U, spin-resolved DOS/PDOS, band, projected-band and pseudo-valence density workflows.
- Native QE RPA optical calculations use a uniform-grid NSCF calculation followed by `epsilon.x`, and produce direction-resolved dielectric, refractive-index, absorption and reflectivity data and figures.
- Native QE DFPT phonons use `ph.x`, `q2r.x` and `matdyn.x`.
- `dftsolve --check` validates stages, executables, MPI launchers, QE pseudopotentials, saved ground states, and unsupported workflow combinations without running calculations.
- `dftsolve --check --json` provides versioned machine-readable validation output for CI and job-submission scripts.
- `dftsolve --dry-run` writes semilocal and supported hybrid QE input decks, a JSON job plan, and a shell script without executing QE.
- `dftsolve --dry-run --scheduler slurm` creates a sequential `srun` batch script with optional account, partition, memory, wall-time and job-name directives.
- Reusable JSON cluster profiles store Slurm resources and module names; explicit command-line settings override profile values.
- Slurm dry-run scripts support QoS selection and loading site modules.
- `dftconverge` runs ordered cutoff, k-point and lattice convergence workflows with GPAW or QE from one input.
- Convergence runs report every completed point immediately and save JSON, CSV, optimized-CIF and PNG results.
- Cutoff and k-point convergence plots use relative energies; lattice runs include a fitted energy-volume plot.
- Existing convergence JSON results can regenerate all plots without rerunning DFT.
- K-point density and explicit-mesh modes are mutually exclusive in convergence inputs and outputs.
- QE convergence can select installed scalar- or fully relativistic PseudoDojo sets with `Pseudo_relativistic`.
- The QE pseudo installer reports set type, version, file count, table, directory and manifest information.
- Native QE `HSE06`, `HSE03` and `PBE0` support ground-state, DOS/PDOS, band, projected-band and density calculations.
- QE hybrid DOS/PDOS uses a dedicated hybrid SCF followed by `dos.x` and `projwfc.x`; a separate hybrid NSCF calculation is not used.
- QE hybrid band calculations add zero-weight band-path states to the SCF, then use `bands.x`; projected bands additionally use `projwfc.x`.
- QE hybrid DOS and band energies are referenced to the converged SCF Fermi level.
- `XC_exx_fraction` and `XC_omega` tune hybrid exact exchange and HSE screening. `XC_backend` selects the GPAW hybrid backend.
- Stage-specific k-point and band-count keywords are supported for ground-state, DOS, optical, elastic and band workflows.
- Combined GPAW inputs automatically run the memory-intensive optical stage in a fresh process after the other requested stages release their memory.
- GPAW optical-state preparation keeps the full-diagonalization domain communicator serial while allowing automatic k-point and band distribution across the remaining MPI ranks.
- `Projections` supports orbital-projected (fat) bands with GPAW and QE.
- `qeconverter` converts common QE inputs and accepts `--xc HSE06`, `--xc HSE03` and `--xc PBE0` overrides.
- Quantum ESPRESSO 7.4.1 is the supported QE version. PseudoDojo PBE pseudopotentials can be installed with `nanoworks --install-qe-pseudos`.
- The `dftsolve -p N` interface is retained. GPAW runs under MPI and QE executables are launched with the requested process count.
- LAMMPS is available in `mdsolve` alongside ASAP3 with shared temperature, time-step, damping and parameter-sweep settings.
- `mlsolve` supports geometry optimization and static calculations with MACE, CHGNet and SevenNet.
- `mlsolve` honors the selected optimizer and exposes model-specific options in input files.
- GPAW DOS data exports use the same Fermi-energy reference as the plotted DOS.
- Release installers are version-pinned; command version output also works in minimal installations.
- Legacy standalone optimization helpers are replaced by `dftconverge` and removed from packages.
- The DFT engine layer, keyword reference and QE examples are updated while preserving the established GPAW workflow.

### Version 26.8.0 - Aug 3, 2026

- Hybrid (HSE06/HSE03/PBE0/B3LYP/EXX) workflow improvements: centralized `is_hybrid()` test and `build_hybrid_xc()` factory, replacing the repeated XC membership lists.
- Hybrid DOS and band-structure energies are now referenced to the converged ground-state Fermi level instead of being hard-coded to 0 eV.
- New optional hybrid keywords `XC_exx_fraction`, `XC_omega` and `XC_backend` to tune the exact-exchange fraction, screening parameter and backend.
- libxc functionals are fully supported.
- Optical calculations now read the hybrid ground state directly instead of using the invalid `fixed_density()` path for hybrids
- Elastic and phonon calculations now warn when a hybrid XC is used (stress/forces are unreliable for hybrids) and apply the correct hybrid calculator settings.
- Grimme-D3 correction for van der Waals (vdW) structures.
- vdW correction example for MoS2 .
- Spin Orbit Coupling (SOC) in PW mode for DOS and Band calculations.
- Projected Band Plotting (Fat band).
- Optical calculations plotting. Complex Dielectric Function (Epsilon Real & Imag), Complex Refractive Index (n & k), Absorption Coefficient and Reflectivity plots are produced for all calculated directions.
- SOC example for 2D WSe2.
- New keywords are added to the documentation.
- Fix some uninitialized local variable problems.
- PDOS calculation bug for d-orbital is fixed.
- Inconsistent Fermi level shiftings in DOS calculations are fixed. 
- Replace `quit()` usages with `sys.exit()`.
- Create a GPAW factory function for all usage in `dftsolve`. It will maintain control between legacy GPAW and New GPAW
- All Python dependencies and optional dependencies are included in the pyproject.toml.
- New installation page in documentation.
- log_energy_consumption() function is created.
- Because there is no `gg.py` in Nanoworks, the variable MPI_cores is not used. It is removed.
- New localization system. Variable name is renamed to `Localization`
- New citing information is added: B. Sarikavak-Lisesivdin, S.B. Lisesivdin "Nanoworks: A multi-scale python-based orchestrator for materials science simulations" Comput. Condens. Mat. 48, e01362 (2026).
- Changing the startup scheme of `dftsolve.py` for the new GPAW 26.7.0.
- New installation webpage with new order and also new argument for nanoworks command. 
- New `nanoworks` command with -v, -h and --install-examples.
- A basic `Examples` page is added to documentation.
- A promotional poster in pdf and odp format is added to documentation.
- Installation notes are updated for Fedora 44.
- Many other small changes.

### Version 26.3.1 - Mar 23, 2026 

- Error in versioning, correcting to 26.3.1.

### Version 26.3.0 - Mar 23, 2026 

- Better energy measurement control
- Save phonon data in YAML and DAT formats
- Correcting SevenNet calculation error
- Correcting CHGNet calculation error
- Update release process instructions in CONTRIBUTING.md
- Add or change examples TiC-Elastic, Si-phonon and Graphene-ML for forthcoming Nanoworks article.

### Version 26.2.0 - Feb 1, 2026 (The first nanoworks version)

- Initializing context and tools for the session.
- Removed `gg.py` and gui_files/ directory.
- Renaming project and its files as: `gpaw-tools` -> `Nanoworks`, `gpawsolve.py` -> `dftsolve.py`, and `asapsolve.py` -> `mdsolve.py`.
- Replace the `gpaw-tools` setup with the `Nanoworks` setup
- Implement an ML solver script: `mlsolve.py`
- Remove GW calculations and related parameters from `dftsolve.py`
- Simplify GPW file writing logic (Always mode="all")
- A major refactorization of global variable usage to dataclass! This change ensures type safety, centralized configuration, reduced global namespace pollution, and improved code organization with total backward compatibility.
- In addition to the refactorization of global variable usage, more than 30 security warnings have been fixed.
- An easy example for machine learning capabilities is added as examples/Graphene-ML
- Behavior of output folder creation and writing in that directory is now the same for `dftsolve.py`, `mdsolve.py`, and `mlsolve.py`.
- Drawing to screen argument "-d" is removed.
- `pip install nanoworks` works.
- Website is moved to [https://nanoworks.readthedocs.io](https://nanoworks.readthedocs.io)
- `dftsolve.py`: works as a system-wide command `dftsolve`.
- `mdsolve.py`: works as a system-wide command `mdsolve`.
- `mlsolve.py`: works as a system-wide command `mlsolve`.
- New command: `nanoworks` command is added. Just giving important information for now.
- All keywords for `dftsolve`, `mdsolve` and `mlsolve` are rewritten for better representation on webpage
- `mlsolve` is working with input files from now on, not with a Python dictionary.
- New `install_scripts` directory.
- Version information is taken from `__init__.py` for all commands.
- Better installation and usage guides.
- New argument for `dftsolve`: -p for parallel processing. Without using gpaw -P or mpirun -np arguments, users can run parallel processing with this new argument.
- New argument for `dftsolve`: -a for auto mode. It is working with only geometry file, runs ground, dos and band calculations and create an input file for future needs.
- Add timing calculation to elastic calculations.
- Change all output file naming scheme.

### Version 25.10.0 - Oct 1, 2025 (The last gpaw-tools version)

* The -v and -h arguments of `gpawsolve.py` were not working. Fixed.
* Many corrections done in `gg.py`. It has become outdated for a while. There are many fixes now. They make gg.py run smoothly. Its chronic "stuck while running the simulation" problem is solved now.
* `asapsolve.py` can run with multiple temperatures, multiple frictions, and time steps now.
* "examples/ASAP3-Example" is renewed for the new features.
* A basic Quantum Espresso (QE) to gpaw-tools converter script is added.
* A basic VASP to gpaw-tools converter script is added.
* "examples/Si-qe" example is added for `qeconverter.py` script
* "examples/Si-vasp" example is added for `vaspconverter.py` script
* Phonopy calculations were giving errors. Fixed.

### Version 25.4.0 - Apr 18, 2025

* A major change in `elasticcalc()`. Now, gpawsolve.py has a working general elastic calculation function!
* `gpawsolve.py` now gives an error message when running without input.

### Version 25.2.1 - Feb 3, 2025

* We forgot to change the version information in the code. So there is no v.25.2.0 :) Please use the corrected v25.2.1 version. Sorry for any inconvenience.
* `gpaw-tools` is moved to a new repository at [https://github.com/sblisesivdin/gpaw-tools](https://github.com/sblisesivdin/gpaw-tools). All links in the code are corrected.
* Use new notation in BSE calculations.
* RPA is working again.
* BSE calculations are now working without direction. This is a feature downgrade for now.
* Ignore warnings.
* A basic installation script for Ubuntu systems is added. Just run it in the first place.
* Using .fixdensty() in optical calculations.
* Wrong `ang_mom` variable usage in a loop is corrected.

### Version 24.6.1 - Jun 10, 2024

* Because the SPGlib dropped the ASE type Atoms object after their version 2.2.0, gpawsolve.py gives an error. From now on, the get_spacegroup() function call will be maintained by ASE. Because of this change, gpawsolve.py no more requires the `spglib` package.
* CONTRIBUTING.md file is updated.

### Version 24.6.0 - Jun 5, 2024

* The localisation feature now includes English, Turkish, German, French, Russian, Chinese, Korean, and Japanese.
* Some misleading warning messages are fixed.
* ASE's `FrechetCellFilter` is now used instead of `ExpCellFilter`. However, this update does not concern back compatibility. Users must use > ASE 3.23 and >GPAW 24.6 after this. 
* `nbands` value is added to LCAO calculations.
* `Magmom_single_atom` keyword is added.
* A new example, `Graphene-charged,` is added.
* `Total_charge` variable is added to `gpawsolve.py` and `gg.py`, and examples.
* A simple language localisation for DOS and Band graphics. `Localisation` keyword is added to all examples
* Save the trajectory of Elastic Calculations separately.
*  `Hydrostatic_pressure` keyword is added. 
* More information about executing the input files has been added to the example files.
* A fix for hybrid calculations. Hybrid calculations will work only for GPAW versions >= 23.10.0
* Calculate spin-dependent charge densities and zeta = (up-down)/(up+down) to CUBE files for both all-electron and pseudo densities.
* The Cr2O example is changed to show new spin-dependent charge density calculations.
* Deprecated argument -r (restart) is removed.
* A base for future projected band structure calculations (not activated now).

### Version 23.10.0 - Oct 13, 2023

* Better -v (version info) message.
* Implementing `GPAW.fixed_density()` method corrections for elastic, DOS, and band calculations.
* No need for a general benchmark script.
* Correcting log behavior
* Better total and each atom's PDOS handling. They are written in separate files.
* No need to use ciftoase.py anymore
* Fixing `Ground_kpts_density` and `Ground_gpts_density` usage sourced DOS calculation error.

### Version 23.7.0 - Jul 4, 2023

* Using dtype as default for PW calculations.
* Drawn DOS and Band figures are aligned with respect to the Fermi energy level.
* Implementing autoscale in the y-direction for DOS graphs.
* Correcting all possible errors due to gpts and kpts density usage.
* Lowering memory consumption in optical calculations.
* Some examples are changed (Tetrahedron method is used in CrO2 calculations, Bulk-Al calculations are now Bulk-GaAs).
* Using world.size for nblocks in optical RPA calc.
* Updated some calculation default values in both `gpawsolve.py` and `gg.py`.
* Small corrections are done to EXX-related parts, XYYY formatted band result data output, optical RPA calculation, etc.
* Using `DielectricFunction` with frequencies.
* PW-EXX mode is removed. EXX can be used directly under PW.
* Mostly, no need to use `outdir` variable. However, it can still be used.
* Phonon calculation feature is added to `gg.py`.
* Phonopy version information can be viewed when using the -v argument.
* Energy consumption measurement with -e argument. This feature only works with Intel CPUs from the Sandy Bridge generation onward. Results are given in kWh!
* Restart -r, --restart argument is now depreceted. There is nothing to be restarted. Instead of the -r argument, the new keyword `Ground_calc` is introduced.
* Basic phonon dispersion calculation feature with Phonopy! At least it works for bulk Al. Please keep this in mind, as it is not very mature. (Thanks to Michael Lamparski for his help and MIT-licensed code that he shared.)
* Save figures in higher dpi.
* Fix some bugs, add a new variable, and rearrange some variables in `gg.py`.
* Add Energy_min variable. Energy_min and Energy_max variables are now working on both band and DOS figures.
* Remove unnecessary variables in the input file for the examples/Si-2atoms-optical example.
* Band structure data can now be exported in XYYYY type ASCII file (Thanks to Andrej Kesely). 
* Fixed some unused imports and local variables.
* Small fixes in the `gg.py` file.
* Adding `struct_from_file()` function for future usage.
* `gpawsolve.py` is not only a Python script anymore. The structure of the `gpawsolve.py` is rewritten. The calculations are related to a class named `gpawsolve`. Also, there are functions related to all possible calculations in this class as `structurecalc()`, `groundcalc()`, `elasticcalc()`, `doscalc()`, `bandcalc()`, `densitycalc()`, and `opticalcalc()`. The structure is still primitive, and code relies mostly on global variables; however, it is a start, and it will be easy to use when it is finished properly.
* From this release "-o" argument is deprecated. Code, all examples, and the related BASH script are fixed.

### Version 23.2.0 - Feb 1, 2023

* The DOS calculation part is changed completely. All calculations for DOS, PDOS, and RawPDOS are done with RawPDOS.
* A new variable is added: `DOS_convergence`.
* The variables used in `asapsolve.py` are also changed. From this version, `asapsolve.py` will use special Snake_case (first letter of each variable is capitalized) variables for the input file variable usage.Variable that are affected are: *Manualpbc -> Manual_PBC, pbcmanual -> PBC_constraints, PotentialUsed -> OpenKIM_potential, SolveDoubleElementProblem -> Solve_double_element_problem.*
* Correction of the output file that writes spacegroup and special points to the wrong folder.
* Making `do_all_examples.sh` script executable.
* Wrong usage of GW calculation type in `gg.py` is corrected.
* All new variable changes are corrected, and new variables are added to `gg.py`.
* `simple_benchmark2021.py` is simplified and renamed as `simple_benchmark2023.py`.
* With time, `gpawsolve.py` uses many variables in it and in the input files. However, it does not have a proper naming convention for these variables. Also, some of the variable names are misleading the user. From this version, `gpawsolve.py` will use a special Snake_case (first letter of each variable is capitalized) variable for the input file variable usage. Variables that are affected: *mode -> Mode, fmaxval -> Max_F_tolerance, whichstrain -> Relax_cell, cut_off_energy -> Cut_off_energy, kpts_density -> Ground_kpts_dens, kpts_x -> Ground_kpts_x, kpts_y -> Ground_kpts_y, kpts_z -> Ground_kpts_y, gpts_density -> Ground_gpts_dens, gpts_x -> Ground_gpts_x, gpts_y -> Ground_gpts_y, gpts_z -> Ground_gpts_z, Hubbard -> Setup_params, band_path -> Band_path, band_npoints -> Band_npoints, gridref -> Refine_grid energy_max -> Energy_max, GWtype -> GW_type, GWkpoints -> GW_kpoints_list, GWtruncation -> GW_truncation, GWcut_off_energy -> GW_cut_off_energy, GWbandVB -> GW_valence_band_no, GWbandCB -> GW_conduction_band_no, GWppa -> GW_PPA, GWq0correction -> GW_q0_correction, GWnblock -> GW_nblocks_max, GWbandinterpolation -> GW_interpolate_band, opttype -> Opt_calc_type, optshift -> Opt_shift_en, optBSEvb -> Opt_BSE_valence, optBSEcb -> Opt_BSE_conduction, optBSEminEn -> Opt_BSE_min_en, optBSEmaxEn -> Opt_BSE_max_en, optBSEnumdata -> Opt_BSE_num_of_data, num_of_bands -> Opt_num_of_bands, optFDsmear -> Opt_FD_smearing, opteta -> Opt_eta, optdomega0 -> Opt_domega0, optomega2 -> Opt_omega2, optecut -> Opt_cut_of_energy, optnblocks -> Opt_nblocks, MPIcores -> MPI_cores*
* `find3Dmin.py` A script which draws a 3D contour plot of E vs. latticeparams and shows the minimum datapoint using the optimize_latticeparam.py's output, is added.

### Version 22.7.0 - Jul 12, 2022

* `optimize_latticeparam.py` now can work for both lattice params a and c. Also draws 3D fig of Energy dependent latt_a - latt_c.
*  `quickoptimize.py` works like `gpawsolve.py` now. Its name is now `asapsolve.py`. 
* New default optimizer is QuasiNewton (BFGSLineSearch).
* New keyword `Optimizer`. Users can now choose QuasiNewton, GPMin, LFBGS, or FIRE minimizer for geometry optimization. 
* `gg.py` includes all new keywords.
* Grid point density or manual grid points for axis (LCAO only).
* Include new keywords for LBFGS geometry optimization: `Damping`, `Alpha`, and `Max_step`.
* `Geo_optim` keyword for better optimization usage with filters (whichstrain).
* Examples are simplified. Most of the unnecessary keywords are removed.
* Proper logging for LCAO ground state calculations
* Fix LCAO spinpol calculation (Thanks to Toma Susi).
* Include new keyword `Mixer_type`.
* Fix help description text width problem.
* Execution timing data of all calculations are saved to the `FILENAME-6-Result-Log-Timings.txt` file.
* Instead of direct execution, all tasks are added to the task-spooler queue in `do_all_examples.sh`script.

### Version 22.5.0 - May 8, 2022

* Successful HSE03, HSE06 calculations for ground state, DOS, and band structure.
* New example for HSE06 calculations: `Si-with-HSE`.
* Colorize errors, warnings, and information output with ANSI codes.
* Proper error handling for the restart mode "file not found" error. 
* New keyword `Fix_symmetry` added to `gpawsolve.py`, `gg.py` for preserving the spacegroup symmetry during optimisation.
* Small changes in the `gg.py`.
* No need to import ASE object inside optimization scripts. Optimizations are working with CIF files only.
* `gpawsolve.py` now prints previous and final spacegroup information and usable special points information for band structure calculations.
* `-v` argument now shows version information of gpaw-tools, and used GPAW, and ASE. It gives more choices for possible tarball and zipball packages. Also, it does not give an error in case of no internet connection available.
* 3 new keywords `Ground_convergence`, `Band_convergence`, and `Occupation` are added to `gpawsolve.py`, `gg.py`, and examples.
* Fix `do_all_examples.sh` Bash script.
* Optimization scripts do not need ASE object insertion. They can run using a CIF file as an argument.
* RawPDOS, which gives PDOS over orbitals, is added.
* For band calculations, the result file in JSON format is added. This file can be opened with the `ase band-structure` command.

### Version 22.4.0 - Apr 7, 2022

* New optimization script `optimize_kptsdensity.py` for k-point density optimization instead of k-point number optimization.
* `optimize_cutoff.py`, `optimize_kpoints.py` and `optimize_latticeparam.py` have `xc_used` in parameters list.
* The naming of some of the output files is fixed. 
* Bethe-Salpeter Equation (BSE) solution is added to optical calculations.
* 7 new keywords are added for BSE calculations: `opttype`, `optshift`, `optBSEvb`, `optbsecb`, `optBSEminEn`, `optBSEmaxEn`, `optbsenumdata`.
* `Si-2atoms-optical` example is now running for both RPA and BSE. Previously, its calculation had 2 steps; now 3 steps.
* CONTRIBUTING and CODE_OF_CONDUCT information is added.
* Fix: Show atom numbers starting from 1, not 0.

### Version 22.3.0 - Mar 4, 2022

* New calculation: with `Elastic_calc=True`, Equation of State and elastic tensor values will be calculated.
* `Elastic_calc` is added to `gg.py`.
* A new example about elastic calculations is added.
* Many comments added to `gg.py` for better understanding of the code.
* `DOS_npoints` and `DOS_width` variables are added for the number of points and smearing value, respectively.
* Saving PNG versions of band structure and DOS even in the -d argument is not used.
* `shrinkgpw.py` command for extracting wavefunctions from huge GPW files and saving with a different name.
* New benchmarks were added.

### Version 21.12.0 - Dec 2, 2021

* EXX mode is renamed as PW-EXX.
* Default values of variables are changed.
* Previous -i (input) argument is changed to -g (geometry). It is more logical, because it is used for geometry.
* Previous -c (config) argument is changed to -i (input). It is more general, convenient, and understandable.
* `gg.py` can now work with just enough variables. Previously, it must see all variables.
* `kpts_density` is added.
* Units used in the cube file are changed for Bader analysis.
* There is no general config file anymore.
* Small bugfixes.

### Version 21.11.0 - Nov 2, 2021

* PDOS calculations.
* PW mode can use GLLB-SC xc now.
* `optimize_cutoff.py` and `optimize_kpoints.py` can use CIF, XYZ, etc, files as input files. No need to include the ASE object inside these scripts anymore.
* The nbands parameter is changed in PW mode.
* In GW calculations, the calculation could not be done because of interpolation in drawing the figure when the data did not have a minimum of 3 points. Now there is a variable to use interpolation or not.
* In GW calculations, `gpawsolve.py` can write quasiparticle energies to a file separately.
* DFT+U calculation ability is added for PW and LCAO modes.
* `gg.py` is better now. It is compatible with new arguments and removed variables. It can run in any directory, and handling of `GWkpoints` and `GWtruncation` variables are correct now.
* A new argument '-d' is added. This argument makes the script draw the DOS and band calculation results. In the past, it was a variable in the config file.
* `WantedCIFexport` variable is removed. 
* A new argument '-r' is added. This argument makes the script pass the ground state calculations and continue with the next calculation.

### Version 21.10.1 - Oct 1, 2021

* An important bug made it impossible to work with existing examples with `gg.py`. It is now resolved.

### Version 21.10.0 - Oct 1, 2021

* 5 different examples are added to show simply different usage cases.
* Initializing magnetic moment problem is solved.
* Version argument is added.
* GW parameters are also added to `gg.py`.
* Add some optical parameters to config files and `gg.py`.
* Major change: `gpawsolve.py` and `gg.py` are now working as commands. Config files can be used as general input files; you can put an ASE Atom object plus every parameter that `gpawsolve.py` accepts. If you want, you can provide a CIF file instead of using an atom object. You can run `gpawsolve.py` and `gg.py` from any folder.
* Optical: Refractive index, extinction index, absorption, and reflectivity calculations.
* `gg.py` is now opening ASE GUI when the user clicks the structure image.
* New argument parsing scheme for better future usages.
* Very basic PW-EXX mode with HSE06 and PBE06. (Only some ground-state calculations.)
* Adding GW0 and G0W0-GW0 selector.
* Adding GW approximation to `gpawsolve.py` (only bands).
* Many other small corrections.

### Version 21.9.0 - Sep 14, 2021

* Corrected `quickoptimize.py` behaviour.
* Many code quality and folder structure improvements.
* Comment additions to code.
* Better README.md.
* `gg.py` which is a GUI for gpaw-tools is added to project. It can do all `gpawsolve.py`'s features in a graphical way!
* `gpawsolve.py` can be run solely as a command now (This is needed for a GUI project).
* All three scripts`PW-Electronic.py`, `LCAO-Electronic.py` and `PW-Optical-SingleCoreOnly.py` scripts becomes a single for-all-case script: `gpawsolve.py`.
* `PW-Electronic-changename.py` script becomes `PW-Electronic.py`.
* Spin-polarized results in `PW-Electronic-changename.py` script.
* All-electron density calculations in `PW-Electronic-changename.py`.
* CIF Export in `PW-Electronic-changename.py` script.
* Better parallel computation.
* Several XCs available for PW.
* `LCAO-Electronic.py` script.
* Strain minimization in PW only. 
* BFGS to LBFGS, many changes have been made.

### First Commit - Aug 3, 2021
* `PW-Optical-SingleCoreOnly.py` script for optical calculations.
* `PW-Electronic-changename.py` script for electronic calculations. 
* First scripts for personal usage.

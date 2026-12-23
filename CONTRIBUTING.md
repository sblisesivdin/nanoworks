Contributing
============

Nanoworks is developed voluntarily. Contributions to scientific correctness,
reproducible bug reports, documentation, examples and small, tested fixes
are welcome. The project is a command-line toolkit; new users should start
with the [scientific manual](https://nanoworks.readthedocs.io/) rather than
reading solver internals.

Current Development Scope
-------------------------

The 27.2 release retains a scientific feature freeze. Compatibility fixes,
scientific correctness, usability, documentation and discoverability may be
improved without adding new scientific methods. Discuss new solver
capabilities, input keywords, CLI options, dependencies or broad architectural
changes with the maintainers before implementation. Prefer a small,
independently testable fix over unrelated refactoring.

Describe how a bug was reproduced and how the correction was checked. Keep
static checks separate from actual engine execution: documentation checks do
not validate GPAW/QE calculations, MPI behavior or numerical accuracy. Before
a release candidate, validate representative calculations on a machine with
the required engines and data, including serial and MPI runs.

Source code map
---------------

Start with the relevant entry point in `pyproject.toml`; the calculation
commands are the supported user-facing interface.

| Area | Where to start |
| --- | --- |
| Package version, CLI and resource installation | `nanoworks/__init__.py`, `nanoworks/cli.py` |
| DFT configuration, preflight, dry-run and stage orchestration | `nanoworks/dftsolve.py`: `main`, `check_dft_configuration`, `prepare_qe_dry_run`, `run_calculation_stages` |
| DFT engines and shared engine behavior | `nanoworks/engine/` (QE and GPAW, loaded on demand) |
| DFT convergence | `nanoworks/dftconverge.py`, `nanoworks/convergence.py`, `nanoworks/convergence_backends/` |
| Numerical settings | `nanoworks/pseudos.py`, `cutoffs.py`, `occupations.py`, `scf.py`, `hubbard.py`, `hybrids.py`, `phonon_settings.py` within `nanoworks/` |
| MD and ML | `nanoworks/mdsolve.py`, `nanoworks/mlsolve.py` and the task-specific `ml_eos.py`, `ml_elastic.py`, `ml_phonon.py` modules |
| Scientific output and citations | `nanoworks/tableio.py`, `band_results.py`, `dos.py`, `optical.py`, `citations.py`, `dft_citations.py` within `nanoworks/` |
| Input conversion | `nanoworks/qeconverter.py`, `nanoworks/vaspconverter.py` |
| Tests and reproducible inputs | `tests/`, `nanoworks/examples/` |
| Shared documentation and packaging | `docs/source/`, `skills/nanoworks/SKILL.md`, `setup.py`, `MANIFEST.in`, `pyproject.toml` |

Follow existing calls and tests from these locations before changing a
scientific workflow. This is a navigation map, not a promise of a stable
internal Python API.

Design decisions to preserve
----------------------------

- Keep the CLI and reusable input files simple; explicit user settings
  override backend defaults. Preserve backward compatibility and do not
  silently change the requested physical model or replace an unsupported
  workflow with another method.
- New engine adapters should translate the existing physical settings into
  native inputs. Do not expose native tuning parameters as new public
  keywords unless they express a necessary scientific choice. Routine inputs
  and examples should omit redundant defaults; keep specialist convergence
  settings in the detailed reference. Record resolved execution choices in
  generated engine inputs for reproducibility.
- Keep optional engines isolated. A QE-only installation should not require
  GPAW; importing a module or asking for help must not start a calculation.
- Preserve PseudoDojo NC as the default managed QE family and optional JTH PAW
  selection. Keep backend-specific method restrictions and validate saved
  state compatibility before reuse.
- Check stage completion and exit status; never report a successful result
  based solely on an older file. Preserve unit-labelled DAT tables and
  backward-compatible readers. Cite completed work rather than merely
  configured methods.
- Keep one maintained Sphinx source tree for online and bundled local
  documentation. Preserve input-first tutorials and existing examples.
- Keep the current release automation; do not add Linux/Python CI matrices
  or change installers as part of unrelated fixes.

Writing Tutorials and Examples
------------------------------

Tutorials teach **general workflows**, even when a particular material is used
for illustration. Organize the explanation around the scientific purpose,
required software and inputs, execution, interpretation of results, and
convergence or validation checks. A newcomer should understand how to adapt
the example to a different material.

- Use installed examples and real commands. Explain why the settings matter;
  distinguish demonstration values from converged scientific predictions.
- Describe results in transferable terms: how to inspect eigenvalues, weights,
  forces, stresses, convergence and exported tables. Show numerical values
  only when they help interpret a figure or check a calculation.
- Avoid development diary language such as "current case", "our run",
  "setup identifiers", temporary archive paths, dates of internal test runs,
  individual machine environments and opaque hash strings in tutorials.
  Filenames used in runnable commands are an exception.
- Keep required scientific caveats. If data are invalid or not converged,
  say so explicitly; removing a warning is not a stylistic simplification.
- Put detailed provenance, failed-run analysis, raw checksums and regression
  artifacts in downloadable reference data or a clearly identified validation
  study rather than the instructional narrative.
- Prefer stable headings, readable commands and units in result tables.
  Do not silently change the underlying input or reported numbers while
  editing text.

The tutorial pages are separate from the numerical-validation and
troubleshooting references. Keep that distinction when adding or updating
pages; do not add a new documentation build workflow to enforce these rules.

For documentation changes, run the local, DFT-free resource checks from
the repository root:

```console
python -m unittest tests/test_documentation_resources.py
```

When Sphinx and the packages in ``docs/requirements.txt`` are available,
also build the HTML locally:

```console
python -m sphinx -b html -n docs/source docs/_build/html
```

The resource tests verify file targets and explicit RST labels; a complete
Sphinx build is still needed to catch parser, theme, extension and
cross-reference warnings. Neither step runs QE or GPAW. No new CI/CD
workflow is required.

Being Respectful
----------------
Please show empathy and kindness towards other people, software, and communities working diligently to develop other tools.

Please do not speak negatively about other people or their work in pull requests and issues.

Cloning the Source Repository
-----------------------------

Use the development route on the [installation page](https://nanoworks.readthedocs.io/en/latest/installation.html) and install dependencies for your selected engine. A QE-only environment does not require GPAW. Clone the source repository:
[Main Github repository](https://github.com/sblisesivdin/nanoworks) by:

    git clone https://github.com/sblisesivdin/nanoworks.git
    cd nanoworks

Questions
---------

We do not have any email list, IRC channel, Slack room, etc. 
* For general questions about the project and all other things, we will use the [Discussions](https://github.com/sblisesivdin/nanoworks/discussions) page of the GitHub repository. 
* For more technical problems, you can create an issue on the [Issues](https://github.com/sblisesivdin/nanoworks/issues) page of the GitHub repository. Posting to the issues page allows community members with the required expertise to answer your question, and the information obtained remains available to other users on the issues page for future usage.

Reporting Bugs and Feature Requests
-----------------------------------

Use the [issue tracker](https://github.com/sblisesivdin/nanoworks/issues).
Search for existing reports first. A useful bug report includes the
Nanoworks version, backend version, relevant library and dataset/model
identifiers, execution command, input and structure (or a shareable
minimal reproduction), expected and actual behavior, exit status, and
the relevant log or numerical table.

For unexpected physical results, also explain the method, units, convergence
settings and reference used for comparison. A difference between engines,
an unconverged calculation or a model outside its training domain is not
automatically a software defect. Uncertain diagnoses are welcome if labelled
as such.

Share only files you are authorized to publish. Remove credentials, cluster
account details, unpublished research data and personal paths where
appropriate; use a small public or synthetic structure when possible.

For feature ideas, describe the scientific task, why the existing workflow
is insufficient, alternatives, and a small example that could demonstrate
the proposed improvement. An issue is not a commitment to implement it.

Contributing New Code
---------------------

Discuss the bug or proposed change in an issue when practical. Keep the
patch focused, follow existing code style and include a regression test
when a reproducible failure can be isolated. Prefer local checks without
actual engines:

```console
python -m pytest tests/test_citations.py tests/test_dft_citations.py
python -m pytest tests/test_documentation_build.py
python -m unittest tests/test_documentation_resources.py
python scripts/check_license_headers.py
```

Select tests for the affected area; these examples are not a complete
regression suite. Install the relevant test dependencies if needed. Run
real-engine tests only with suitable software, data and authorized
resources; avoid heavy MPI in shared/cloud environments. Report exact
commands, actual results and skipped or blocked checks. Do not equate a
mocked test or documentation build with numerical validation.

AI-assisted contributions are welcome under the same requirements. Review
generated changes and explanations before submission. Do not publish
issues or pull requests on another person's behalf without their approval.
Use the [repository agent instructions](https://github.com/sblisesivdin/nanoworks/blob/main/AGENTS.md)
for a short development checklist; the usage skill in
`skills/nanoworks/SKILL.md` is for performing calculations, not for changing
the software.

Licensing
---------

All code is licensed under the MIT License. If you didn't write the code yourself, it's your responsibility to ensure that the existing license is compatible with and included with the contributed files.

The authoritative license text is `LICENSE.md` in the repository root.
Comment-capable source files, tests, executable examples, build scripts and
configuration files carry the following header using the file's comment syntax:

```text
SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
SPDX-License-Identifier: MIT
See LICENSE.md in the project root for license terms.
```

Keep a script's shebang and Python encoding declaration in their required
positions. Preserve existing third-party copyright notices, record included
third-party code in `THIRD_PARTY_NOTICES.md`, and include those notices in
redistributions. Do not insert comments into formats that prohibit them,
such as JSON; these files remain covered by the root license unless otherwise
specified. External dependencies and engines are covered by their own licenses.

Run `python scripts/check_license_headers.py` locally before submitting
new source files. This check does not install or execute DFT engines.

New Release
-----------

The next release target is `27.2.0`; the current unreleased source uses `27.2.0rc0`.

In each new release, the following steps must be completed.
- Update `__version__` in `nanoworks/__init__.py` as YY.m.x. Here, YY is the year, m (or mm) is the month, and x is the step number (first step is 0) of releases for that month. There is no minor or major release.
- Update `RELEASE_NOTES.md` with the final release version and date. Package metadata in `pyproject.toml` reads the version from `nanoworks.__version__`.
- Sphinx `release` and `version` in `docs/source/conf.py` derive from the same package version; verify them instead of maintaining a separate version string.
- Verify the source distribution and wheel, including examples, the local manual and Agent Skill, with the existing release process. Record actual validation results.
- On the releases page, click `Draft a new release` and create a new tag with the version number.
- Give a general title, give some highlights information, write Release Notes (copy/paste from RELEASE_NOTES.md page, it can be automatized in future).
- Select `Create a discussion for this release` and then finish the release.

# Nanoworks repository instructions

These instructions apply to contributions to the source repository. For
running scientific calculations, use [the usage skill](skills/nanoworks/SKILL.md).

## Start here

- Read [CONTRIBUTING.md](CONTRIBUTING.md), especially the source code map and
  design decisions. Read the relevant page in `docs/source/` and the tests
  for the affected workflow.
- Nanoworks is CLI-first. The scientific feature freeze for 27.2 permits
  bug fixes, compatibility, usability and documentation improvements.
  New scientific capabilities, public options and broad refactoring require
  maintainer discussion.
- Inspect the current branch and existing changes. Keep patches small and
  avoid unrelated edits or new dependencies. Preserve input compatibility,
  numerical meaning, engine-specific restrictions and useful error messages.

New engines should reuse the existing physical keywords. Keep native
execution tuning inside the adapter; add a public option only for a necessary
scientific choice. Routine examples should omit redundant defaults.

## Before changing or testing code

- Trace the actual CLI, configuration, engine and output path. Do not
  invent input keywords, replace unsupported methods silently, infer
  completed calculations from stale files, or change numerical defaults
  without scientific justification.
- Keep optional engines isolated and input files trusted: Python inputs
  are executable code. Do not run unfamiliar inputs without inspection.
- Add focused regression tests; prefer fixtures, mocks and input generation
  to real-engine execution. Do not launch expensive calculations, MPI
  runs, or scheduler submissions without an authorized resource budget.
  Do not leave spawned processes running.

## Checks and reporting

Use the relevant checks from CONTRIBUTING.md. Record exact commands,
pass/fail/skip counts and limitations. Distinguish static or mocked tests
from actual numerical validation. Never fabricate results or claim that
unexecuted tests passed.

Preserve the existing CI/CD and release workflows, license headers,
unit-labelled results, version-matched documentation and tutorial inputs.
Update the relevant documentation and unreleased notes for user-visible
changes. Do not expose private research data, credentials or local paths.

## Submitting work

Prepare a minimal reproducible issue or a focused patch with the reason,
scientific impact, and actual test evidence. Obtain the user's approval
before publishing issues or pull requests on their behalf. Do not make
releases, rewrite history or alter unrelated files without authorization.

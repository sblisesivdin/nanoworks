Citing Nanoworks
================

Nanoworks coordinates several independent scientific packages. Cite Nanoworks
itself and every computational engine, library, dataset, or model that
contributed to the reported results. The exact set of references therefore
depends on the workflow.

Nanoworks
---------

* B. Sarikavak-Lisesivdin and S. B. Lisesivdin, “Nanoworks: A multi-scale
  Python-based orchestrator for materials science simulations,”
  *Computational Condensed Matter* **48**, e01362 (2026).
  https://doi.org/10.1016/j.cocom.2026.e01362

The repository's ``CITATION.cff`` provides machine-readable software
metadata and identifies this article as the preferred citation.

Quantum ESPRESSO
----------------

For calculations performed with the Quantum ESPRESSO backend, cite the
Quantum ESPRESSO papers requested by the project:

* P. Giannozzi *et al.*, “QUANTUM ESPRESSO: a modular and open-source software
  project for quantum simulations of materials,” *Journal of Physics:
  Condensed Matter* **21**, 395502 (2009).
  https://doi.org/10.1088/0953-8984/21/39/395502

* P. Giannozzi *et al.*, “Advanced capabilities for materials modelling with
  Quantum ESPRESSO,” *Journal of Physics: Condensed Matter* **29**, 465901
  (2017). https://doi.org/10.1088/1361-648X/aa8f79

For GPU-enabled QE versions, the project's citation guidance additionally requests:

* P. Giannozzi *et al.*, “Quantum ESPRESSO toward the exascale,” *The Journal
  of Chemical Physics* **152**, 154105 (2020).
  https://doi.org/10.1063/5.0005082

Also cite the pseudopotential library or individual pseudopotentials used in
the calculation, following the recommendations supplied with those files.
For the managed libraries:

* M. J. van Setten *et al.*, “The PseudoDojo: Training and grading a 85 element
  optimized norm-conserving pseudopotential table,” *Computer Physics
  Communications* **226**, 39–54 (2018).
  https://doi.org/10.1016/j.cpc.2018.01.012
* F. Jollet, M. Torrent, and N. Holzwarth, “Generation of Projector
  Augmented-Wave atomic data: A 71 element validated table in the XML format,”
  *Computer Physics Communications* **185**, 1246–1254 (2014).
  https://doi.org/10.1016/j.cpc.2013.12.023

The latter is the foundational JTH table reference; record the actual
version and filenames of the datasets separately.

ASE
---

* A. H. Larsen *et al.*, “The Atomic Simulation Environment—A Python library
  for working with atoms,” *Journal of Physics: Condensed Matter* **29**,
  273002 (2017). https://doi.org/10.1088/1361-648X/aa680e

GPAW
----

For calculations performed with the GPAW backend, follow GPAW's current
citation guidance and cite the papers appropriate to the methods used. The
current recommended reference is the 2024 GPAW review together with the
ASE review above:

* J. J. Mortensen *et al.*, “GPAW: An open Python package for electronic
  structure calculations,” *The Journal of Chemical Physics* **160**, 092503
  (2024). https://doi.org/10.1063/5.0182685

The earlier foundational references may also be cited:

* J. J. Mortensen, L. B. Hansen, and K. W. Jacobsen, “Real-space grid
  implementation of the projector augmented wave method,” *Physical Review B*
  **71**, 035109 (2005). https://doi.org/10.1103/PhysRevB.71.035109

* J. Enkovaara *et al.*, “Electronic structure calculations with GPAW: a
  real-space implementation of the projector augmented-wave method,”
  *Journal of Physics: Condensed Matter* **22**, 253202 (2010).
  https://doi.org/10.1088/0953-8984/22/25/253202

Phonopy
-------

* A. Togo, “First-principles phonon calculations with Phonopy and Phono3py,”
  *Journal of the Physical Society of Japan* **92**, 012001 (2023).
  https://doi.org/10.7566/JPSJ.92.012001

* A. Togo, L. Chaput, T. Tadano, and I. Tanaka, “Implementation strategies in
  phonopy and phono3py,” *Journal of Physics: Condensed Matter* **35**, 353001
  (2023). https://doi.org/10.1088/1361-648X/acd831

ASAP3
-----

For ASAP-based molecular dynamics, acknowledge the `ASAP3 project
<https://asap3.readthedocs.io/en/latest/>`_ and cite ASE and the interatomic
potential used.

LAMMPS
------

For molecular dynamics calculations performed with the LAMMPS backend, cite
the canonical LAMMPS overview paper:

* A. P. Thompson *et al.*, “LAMMPS - a flexible simulation tool for
  particle-based materials modeling at the atomic, meso, and continuum
  scales,” *Computer Physics Communications* **271**, 108171 (2022).
  https://doi.org/10.1016/j.cpc.2021.108171

Also cite feature-specific references requested by LAMMPS when applicable.

OpenKIM
-------

* E. B. Tadmor, R. S. Elliott, J. P. Sethna, R. E. Miller, and C. A. Becker,
  “The potential of atomistic simulations and the Knowledgebase of
  Interatomic Models,” *JOM* **63**, 17–17 (2011).
  https://doi.org/10.1007/s11837-011-0102-6

Cite the specific OpenKIM model used as well as the OpenKIM infrastructure.

Elastic
-------

For QE elastic calculations, cite the `thermo_pw project
<https://dalcorso.github.io/thermo_pw/>`_ and its zero-temperature elastic
constant method:

* A. Dal Corso, “Elastic constants of Beryllium: a first-principles
  investigation,” *Journal of Physics: Condensed Matter* **28**, 075401
  (2016). https://doi.org/10.1088/0953-8984/28/7/075401


* P. T. Jochym, K. Parlinski, and M. Sternik, “TiC lattice dynamics from
  ab initio calculations,” *The European Physical Journal B* **10**, 9–13
  (1999).

Machine-Learned Potentials
--------------------------

Cite the implementation and the particular pretrained model or dataset used
in the calculation.

MACE
~~~~

* I. Batatia *et al.*, “MACE: Higher order equivariant message passing neural
  networks for fast and accurate force fields,” *Advances in Neural
  Information Processing Systems* **35**, 11423–11436 (2022).
  https://doi.org/10.52202/068431-0830

CHGNet
~~~~~~

* B. Deng *et al.*, “CHGNet as a pretrained universal neural network potential
  for charge-informed atomistic modelling,” *Nature Machine Intelligence*
  **5**, 1031–1041 (2023).
  https://doi.org/10.1038/s42256-023-00716-3

SevenNet
~~~~~~~~

* Y. Park *et al.*, “Scalable Parallel Algorithm for Graph Neural Network
  Interatomic Potentials in Molecular Dynamics Simulations,” *Journal of
  Chemical Theory and Computation* **20**, 4857–4868 (2024).
  https://doi.org/10.1021/acs.jctc.4c00190

Method-Specific References
--------------------------

Additional references may be required for exchange-correlation functionals,
PAW datasets or pseudopotentials, dispersion corrections, hybrid functionals,
BSE or other optical methods, and post-processing tools. Consult the
documentation of every component that contributed to the reported results.

The offline citation registry also contains references for PBE, PBEsol,
PW92 and PZ81 LDA, HSE03, HSE06, PBE0, DFPT and D3. These are selected
as distinct, explicitly identified methods: a generic LDA label is not
sufficient to distinguish PW92 from PZ81. Hybrid reference sets include
PBE and their specific hybrid-functional papers; HSE06 also includes
the screening-parameter study. These entries do not certify any new
calculation capability.

For the supported effective Hubbard U correction, cite S. L. Dudarev
*et al.*, *Physical Review B* **57**, 1505–1509 (1998).
https://doi.org/10.1103/PhysRevB.57.1505 . Cite the source or method used
to obtain the U values separately.

Automatic DFT citations
-----------------------

At the end of a ``dftsolve`` or ``dftconverge`` invocation, Nanoworks appends
a dated section to ``Citations.md`` in the result directory when at least
one calculation stage or convergence point has completed. Each section
identifies the solver, engine and completed work and lists the relevant
publications with DOI links. Convergence entries include completed point
counts for each sweep. Partially failed workflows list completed work
only. Electronic and optical GPAW processes contribute to one section.
Successful citation updates are silent; write failures still produce a warning.

Previous sections are retained without comparison or deduplication across
runs. Within a section, each reference appears once. Existing BibTeX
files are left untouched. Preflight, dry-run and plotting do not generate
citations.

Automatic references include the DFT engine, ASE, recognized XC methods,
managed pseudopotential families, D3 and effective Hubbard U for completed
ground and elastic calculations where applicable. QE elastic calculations
also cite thermo_pw, including its project URL. The elastic deformation
calculations use their own electronic settings; this does not establish
the methods of a reused reference ground state. QE Hubbard-U finite-
displacement phonons cite Dudarev and Phonopy. Completed convergence SCFs
include recognized XC, managed pseudopotential families and Hubbard U when
applicable. For saved-state postprocessing, the original XC, pseudopotentials
and Hubbard U are not inferred from the current input. Additional tool-specific, dataset and method references
may be needed. Review the bibliography before publication. If no
calculation stage or convergence point completes, the citation history is
left unchanged.
A citation output error is reported without changing the calculation
status.

Automatic MD and ML citations
-----------------------------

Successful mdsolve and mlsolve invocations append one dated section to
the same Citations.md format. MD includes ASE, the selected engine
(ASAP3 or LAMMPS) and OpenKIM when used. ML includes ASE and the selected
MACE, CHGNet or SevenNet implementation. The MD section covers the
completed parameter combinations in one invocation. Failed invocations
do not append MD or ML sections. As with DFT, citation output errors
are warnings and do not change the simulation exit status.

These are starting references, not a complete bibliography. Cite the
specific potential, pretrained model, checkpoint, training dataset and
other methods separately when applicable.

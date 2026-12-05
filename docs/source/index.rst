Nanoworks
=========

Nanoworks is an open-source command-line toolkit for reproducible materials
simulations using density functional theory (DFT), molecular dynamics (MD),
and machine-learned interatomic potentials (MLIPs/MLFFs). It coordinates
established scientific engines with reusable input files and organized results.

.. raw:: html

   <section class="nw-hero">
     <h1>Command-Line Materials Simulations</h1>
     <p class="nw-lead">Run electronic-structure, atomistic and materials-property calculations with reusable inputs rather than writing a new workflow script for each study.</p>
     <div class="nw-actions">
       <a class="nw-button nw-button-primary" href="#computational-workflows">Explore Nanoworks</a>
       <a class="nw-button nw-button-secondary" href="https://github.com/sblisesivdin/nanoworks">View on GitHub</a>
     </div>
     <p class="nw-trust">Command-line tools · Open source · Reusable inputs · Scientific outputs</p>
   </section>

Computational Workflows
-----------------------

Nanoworks provides four calculation commands while keeping scientific settings
explicit and reusable. See :doc:`capabilities` for tasks, prerequisites,
limitations and linked tutorials.

.. raw:: html

   <div class="nw-card-grid nw-card-grid-two">
     <article class="nw-card">
       <span class="nw-command">dftsolve</span>
       <h3>DFT Workflows</h3>
       <p>Run electronic-structure and materials-property calculations through Quantum ESPRESSO or GPAW, including supported geometry, density, phonon, elastic and optical workflows.</p>
       <a href="usage.html#dftsolve-formerly-gpawsolve-py">Explore DFT workflows →</a>
     </article>
     <article class="nw-card">
       <span class="nw-command">dftconverge</span>
       <h3>DFT Parameter Convergence</h3>
       <p>Study cutoff energy, k-point sampling and lattice scale with QE or GPAW.</p>
       <a href="dftconverge.html">Explore convergence workflows →</a>
     </article>
     <article class="nw-card">
       <span class="nw-command">mdsolve</span>
       <h3>Molecular Dynamics with ASAP3 and LAMMPS</h3>
       <p>Run NVT Langevin dynamics with ASAP3, or supported NVT, NVE, NPT and NPH workflows with LAMMPS, using OpenKIM or supported native LAMMPS potentials.</p>
       <a href="usage.html#mdsolve-formerly-asapsolve-py">Explore MD workflows →</a>
     </article>
     <article class="nw-card">
       <span class="nw-command">mlsolve</span>
       <h3>Machine-Learned Potentials</h3>
       <p>Use MACE, CHGNet, and SevenNet for static energies and forces, relaxation, bulk EOS, elastic constants and bulk phonons.</p>
       <a href="usage.html#mlsolve-new">Explore ML workflows →</a>
     </article>
   </div>

The two DFT backends have different capabilities, especially for hybrid
functionals, phonons and optical response. Check :doc:`capabilities` before
choosing a method. The documented workflows do not imply that every engine
version or parameter combination has been validated.

Why Nanoworks?
--------------

.. raw:: html

   <div class="nw-card-grid nw-card-grid-two">
     <article class="nw-card nw-card-compact">
       <h3>Consistent Inputs</h3>
       <p>Use a familiar input structure across different computational workflows.</p>
     </article>
     <article class="nw-card nw-card-compact">
       <h3>Reproducible Workflows</h3>
       <p>Keep calculation settings explicit, readable, and reusable across materials systems.</p>
     </article>
     <article class="nw-card nw-card-compact">
       <h3>Research-Oriented Outputs</h3>
       <p>Produce organized numerical results and publication-oriented plots for common materials analyses.</p>
     </article>
     <article class="nw-card nw-card-compact">
       <h3>Multiple Simulation Scales</h3>
       <p>Work with first-principles, classical-potential, and machine-learned-potential calculations in one toolkit.</p>
     </article>
   </div>

What Can You Calculate?
-----------------------

Capabilities depend on the selected solver and computational backend.

.. raw:: html

   <div class="nw-feature-list">
     <span>Geometry optimization</span>
     <span>Ground-state properties</span>
     <span>Band structures</span>
     <span>DOS and PDOS</span>
     <span>Projected and fat bands</span>
     <span>Hybrid electronic structure</span>
     <span>Spin-polarized properties</span>
     <span>Electron and spin densities</span>
     <span>Equations of state</span>
     <span>Elastic properties</span>
     <span>Phonons</span>
     <span>Optical properties</span>
     <span>Molecular dynamics</span>
     <span>ML-potential calculations</span>
   </div>

See :doc:`tutorials` for illustrated walkthroughs and the bundled example
catalog, and :doc:`usage` for command-line support.

A Familiar Command-Line Workflow
--------------------------------

After installing Nanoworks, GPAW and its PAW datasets, try the bundled
silicon bands and DOS tutorial:

.. code-block:: console

   $ nanoworks --install-examples
   $ cd ~/.nanoworks/examples/Si-2atoms-optical
   $ dftsolve -p 4 -i Si-Step1-ground_dos_band.py -g Si_mp-149_primitive_Example.cif

The numerical tables, plots and ground-state log are in ``Si-results/``.
See :doc:`tutorials/silicon-gpaw` for the input and qualitative results.
For research, converge the numerical settings. The same structure-and-input
pattern is used by the other calculation commands.

Get Started with Nanoworks
--------------------------

For a published release on Debian and Ubuntu, the automated installer prepares
Nanoworks and its selected dependencies. Quantum ESPRESSO remains an external
installation. To use current development examples, follow the development
route in the installation guide instead:

.. code-block:: console

   $ curl -fsSL https://github.com/sblisesivdin/nanoworks/releases/latest/download/install-all-Debian-based.sh | bash

.. raw:: html

   <div class="nw-actions nw-actions-left">
     <a class="nw-button nw-button-primary" href="installation.html">Installation Guide</a>
     <a class="nw-button nw-button-secondary" href="tutorials.html">Start a Tutorial</a>
   </div>

Built on the Scientific Python Ecosystem—and More!
--------------------------------------------------

Nanoworks brings established scientific Python libraries together with
external simulation engines such as Quantum ESPRESSO. It coordinates
electronic-structure, atomistic-simulation, phonon, interatomic-potential, and
machine-learning tools through consistent workflows.

.. raw:: html

   <p class="nw-ecosystem">ASE · GPAW · Quantum ESPRESSO · LAMMPS · Phonopy · Elastic · OpenKIM · ASAP3 · MACE · CHGNet · SevenNet</p>

Use Nanoworks in Your Research
------------------------------

If Nanoworks contributes to your work, please cite:

**B. Sarikavak-Lisesivdin and S. B. Lisesivdin, “Nanoworks: A multi-scale
Python-based orchestrator for materials science simulations,” Computational
Condensed Matter 48, e01362 (2026).**

The computational engines and libraries used in a study must also be cited.
See :doc:`citing` for the Nanoworks citation and the relevant Quantum
ESPRESSO, GPAW, ASE, Phonopy, OpenKIM, Elastic, and machine-learned-potential
references.

From gpaw-tools to Nanoworks
----------------------------

.. note::

   **Previously known as gpaw-tools.** Nanoworks builds on the gpaw-tools
   project and extends its original ASE and GPAW workflow toward a broader
   computational materials platform. Read more on the :doc:`about` page.

Agent Skill and documentation index
-----------------------------------

For AI tools that can run command-line workflows, the official
`Nanoworks Agent Skill <nanoworks/SKILL.md>`_ provides task selection,
execution, verification and reporting guidance. It uses the same scientific
manual and examples as researchers. The `llms.txt <llms.txt>`_ file is a
concise navigation index for this documentation version.

Community
---------

Nanoworks is open source and welcomes feedback and contributions through its
`GitHub repository <https://github.com/sblisesivdin/nanoworks>`_.

You can also :download:`download the Nanoworks promotional poster
<_static/Nanoworks_poster.pdf>` for your laboratory or department.

Documentation
-------------

.. raw:: html

   <div class="nw-card-grid nw-card-grid-two">
     <article class="nw-card nw-link-card">
       <h3><a href="installation.html">Install Nanoworks</a></h3>
       <p>Choose the quick or detailed installation path.</p>
     </article>
     <article class="nw-card nw-link-card">
       <h3><a href="tutorials.html">Follow a DFT Tutorial</a></h3>
       <p>Choose an example, read its input, run it, and interpret the results.</p>
     </article>
     <article class="nw-card nw-link-card">
       <h3><a href="input_file_keywords.html">Browse Input Keywords</a></h3>
       <p>Find solver parameters and configuration options.</p>
     </article>
     <article class="nw-card nw-link-card">
       <h3><a href="usage.html">Read the Usage Guide</a></h3>
       <p>Learn the commands and workflow conventions.</p>
     </article>
   </div>

.. toctree::
   :maxdepth: 2
   :caption: Getting Started
   :hidden:

   installation
   tutorials
   capabilities
   usage
   result_tables
   dftconverge

.. toctree::
   :maxdepth: 2
   :caption: Reference
   :hidden:

   input_file_keywords
   reference_cases
   citing

.. toctree::
   :maxdepth: 1
   :caption: Project Info
   :hidden:

   about
   contributing
   release_notes
   license
   third_party_notices

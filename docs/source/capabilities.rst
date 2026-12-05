Scientific capabilities
=======================

Choose a calculation by its scientific purpose. Nanoworks coordinates
the listed engines and libraries; it does not implement a new electronic
structure method or interatomic potential.

The table describes documented development workflows, not a certification
of every engine version, material, model or combination of settings. Install
the required backend and data described in :doc:`installation`. Use tutorials
from the same Nanoworks version as the installed package.

.. list-table:: Scientific tasks and workflows
   :header-rows: 1
   :widths: 27 18 25 30

   * - Scientific task
     - Command
     - Backend / prerequisite
     - Example and limitation
   * - Ground state, structural relaxation, band structure, density of states
     - ``dftsolve``
     - QE with pseudopotentials or GPAW with PAW datasets
     - :doc:`Silicon bands and DOS <tutorials/silicon-gpaw>`; optimize and converge settings for quantitative work.
   * - Spin polarization, projected (fat) bands, charge and spin density
     - ``dftsolve``
     - QE or GPAW
     - :doc:`Iron <tutorials/fe-qe-spin>`; verify the final magnetic state.
   * - Spin-orbit coupling (SOC)
     - ``dftsolve``
     - QE with fully relativistic pseudopotentials; GPAW SOC postprocessing
     - :doc:`WSe2 (QE) <examples/wse2-qe-soc>`; the two SOC approaches are not identical.
   * - Hybrid-functional electronic structure
     - ``dftsolve``
     - QE HSE06, HSE03, PBE0; GPAW hybrid ground/DOS
     - :doc:`Silicon HSE06 <tutorials/si-hse-qe>`; GPAW hybrid band/projected-band workflows are rejected.
   * - DFT+U and lattice dynamics
     - ``dftsolve``
     - QE native DFPT without U; Phonopy finite displacements for QE with U or GPAW
     - :doc:`NiO DFT+U phonons <examples/nio-qe-hubbard-phonons>`; converge forces, supercell and magnetic state.
   * - Elastic constants and mechanical properties
     - ``dftsolve``
     - QE with matching thermo_pw or GPAW
     - :doc:`Silicon elasticity <examples/si-qe-elastic-smoke>`; check stress, strain fit and tensor symmetry.
   * - Dielectric function and optical response
     - ``dftsolve``
     - QE epsilon.x RPA; GPAW RPA/BSE
     - :doc:`Silicon QE optics <examples/silicon-qe-optics>` and :doc:`GPAW BSE <examples/silicon-gpaw-bse>`; converge empty bands and sampling.
   * - Cutoff, k-point and lattice-scale convergence
     - ``dftconverge``
     - QE or GPAW
     - :doc:`Silicon convergence <tutorials/silicon-convergence>`; extend insufficient sweeps rather than accepting a boundary minimum.
   * - Classical MD, diffusion and structural analysis
     - ``mdsolve``
     - ASAP3 with OpenKIM (NVT Langevin); LAMMPS with OpenKIM or supported native potentials
     - :doc:`Argon MD <tutorials/argon-md>`; ensemble and analysis options differ by engine, and the short example is not a production trajectory.
   * - MLIP static energy/forces and structural relaxation
     - ``mlsolve``
     - MACE, CHGNet or SevenNet
     - :doc:`Graphene relaxation <tutorials/graphene-ml>`; verify model applicability and convergence.
   * - Bulk equation of state (EOS)
     - ``mlsolve``
     - Supported MLIP
     - :doc:`Copper EOS <tutorials/cu-ml-eos>`; use a bracketed energy minimum.
   * - 3D/2D elastic constants
     - ``mlsolve``
     - Supported MLIP with stress capability
     - :doc:`Copper elasticity <tutorials/cu-ml-elastic>`; inspect the reference stress and convergence.
   * - Bulk phonon dispersion and phonon DOS
     - ``mlsolve``
     - Supported MLIP with forces
     - :doc:`Copper phonons <tutorials/cu-ml-phonon>`; start with a relaxed 3D bulk cell and converge displacements and supercell.

Important boundaries
--------------------

* QE hybrid geometry optimization, elasticity, phonons and optics are not
  supported by the current Nanoworks workflow.
* QE optical response uses epsilon.x rather than a BSE workflow. GPAW
  supports documented RPA and BSE calculations.
* Pretrained ML potentials are not universally accurate for all materials,
  defect states or charge and magnetic configurations. Check model
  suitability against reference data.
* Tutorial results are qualitative unless a numerical validation explicitly
  establishes more. A successful run does not prove scientific convergence.

For commands and output locations, see :doc:`usage`. For ready-to-run inputs,
see :doc:`tutorials`. For numerical audits, see :doc:`reference_cases`.

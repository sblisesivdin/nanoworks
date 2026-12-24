dftconverge
===========

``dftconverge`` runs the same ordered convergence workflow with GPAW or
Quantum ESPRESSO:

For a first run, follow :ref:`tutorial-convergence` using the existing silicon
inputs. The tutorial explains the candidate lists and the resulting files.

.. code-block:: console

   $ dftconverge --check -p 4 -g structure.cif -i convergence.py
   $ dftconverge -p 4 -g structure.cif -i convergence.py
   $ dftconverge --plot-results results/convergence-results.json

The ``--check`` form validates files, task settings, candidate ordering, and
the requested engine without reading the structure or starting a DFT engine.
For execution, ``-p N`` launches QE programs with ``N`` processes and
automatically restarts the complete GPAW Python workflow under ``N`` MPI
processes.

The ``--plot-results`` form reads a completed run's JSON file and regenerates
all available PNG plots in the same directory. It does not need the original
input or geometry files and does not import or start GPAW or Quantum ESPRESSO.

Workflow
--------

Tasks are always resolved in dependency-safe order:

1. plane-wave cutoff convergence;
2. k-point convergence using the selected cutoff;
3. lattice-scale minimization using the selected cutoff and k-points.

If cutoff or k-point convergence is not reached, dependent tasks are not
started. Lattice optimization reports a value only when the discrete minimum
is bracketed by calculated points on both sides.

Parameter propagation
^^^^^^^^^^^^^^^^^^^^^

Each stage supplies the fixed parameters needed by the next stage:

* the cutoff sweep uses the fixed ``Ground_kpts_density`` or
  ``Ground_kpts_x/y/z`` setting;
* the k-point sweep uses the cutoff selected by the cutoff sweep;
* the lattice sweep uses both the selected cutoff and the selected k-point
  density or mesh.

When a preceding task is omitted, supply its fixed value explicitly. For
example, a k-point-only run requires ``Wavefunction_cutoff``. A lattice run without
a k-point sweep uses the ground-state k-point setting.

K-point modes
^^^^^^^^^^^^^

Nanoworks supports two mutually exclusive k-point modes:

.. code-block:: python

   # Density mode (points per inverse angstrom)
   Ground_kpts_density = 3.0

   # Explicit-mesh mode
   Ground_kpts_x = 6
   Ground_kpts_y = 6
   Ground_kpts_z = 2

Do not define ``Ground_kpts_density`` together with any of
``Ground_kpts_x/y/z``. ``dftconverge --check`` rejects that ambiguous input.
Internally, only the selected mode is sent to the GPAW or QE backend. In
density mode, Nanoworks converts the requested density to the engine's
structure-dependent sampling; in explicit-mesh mode, the three mesh values
are used directly.

The same distinction applies to ``Convergence_kpoints``. A list of numbers is
a density sweep, while a list of three-value tuples is an explicit-mesh
sweep. The two forms cannot be mixed:

.. code-block:: python

   Convergence_kpoints = [2.0, 3.0, 4.0, 5.0]

   # Alternative explicit-mesh sweep:
   # Convergence_kpoints = [
   #     (2, 2, 2),
   #     (4, 4, 4),
   #     (6, 6, 6),
   # ]

Input keywords
--------------

The input is a Python file and reuses normal ``dftsolve`` ground-state
keywords such as ``Engine``, ``XC_calc``, ``Occupation_scheme``,
``Spin_calc``, ``Ground_kpts_*``, ``Wavefunction_cutoff``, and
``Density_cutoff_ratio``. For QE, an omitted density ratio uses the same
UPF-aware policy as ``dftsolve``: a fourfold baseline, raised by positive
UPF density-cutoff and ratio recommendations. An explicit ratio remains
fixed across the sweep. Generated QE inputs record the actual cutoffs.

``Convergence_tasks``
   Any subset of ``cutoff``, ``kpoints``, and ``lattice``. The default is all
   three tasks.

``Convergence_cutoffs``
   Strictly increasing cutoff energies in eV, for example
   ``[300, 400, 500, 600]``.

``Convergence_kpoints``
   Strictly increasing GPAW-style densities, for example
   ``[2.0, 3.0, 4.0, 5.0]``, or explicit meshes such as
   ``[(2, 2, 2), (4, 4, 4), (6, 6, 6)]``. Densities and meshes cannot be
   mixed in one sweep.

``Ground_kpts_density``
   Fixed k-point density in points per inverse angstrom (GPAW/ASE convention). It is used during the cutoff
   sweep and by a lattice sweep that does not include a k-point sweep. It is
   not an additional candidate during ``Convergence_kpoints``.

``Ground_kpts_x``, ``Ground_kpts_y``, ``Ground_kpts_z``
   Fixed explicit mesh, with a default of ``5`` on each axis. These keywords
   are an alternative to ``Ground_kpts_density`` and cannot be supplied with
   it.

``Ground_gamma``
   Selects Gamma-centered sampling. If omitted, the shared ``Gamma`` value is
   used; the default is ``True``.

``Convergence_lattice_scales``
   Strictly increasing cell scale factors with at least three values, for
   example ``[0.96, 0.98, 1.00, 1.02, 1.04]``.

``Convergence_lattice_axes``
   Optional three-boolean mask. When omitted, ASE periodic boundary flags are
   used. For a 2D slab, ``[True, True, False]`` preserves the vacuum axis.

``Convergence_energy_tolerance``
   Maximum consecutive energy change in eV/atom. Default: ``0.001``.

``Convergence_consecutive_points``
   Required number of consecutive changes below the tolerance. Default: ``2``.
   The selected candidate is the first one whose incoming energy difference
   and subsequent differences form the required stable window. This counts
   differences, not calculated points.

``Convergence_workdir``
   Output directory, resolved relative to the input file. The default is
   ``<geometry>-convergence``.

``Convergence_plot``
   Write PNG convergence plots. Default: ``True``. Set it to ``False`` for
   machine-readable results only.

The lattice step is a static uniform scale scan of the selected cell axes;
it does not relax internal atomic coordinates at every scale.

Energy-volume fit
-----------------

The lattice sweep records the cell volume of every calculated structure and
fits energy per atom as a quadratic function of volume. The fit is reported
only when it is convex and its minimum lies inside the sampled volume range.
The fitted minimum is an interpolation aid; the selected lattice scale and
optimized CIF continue to use an actually calculated, bracketed point.

For a 2D structure, use ``Convergence_lattice_axes = [True, True, False]``.
The fixed vacuum length then makes cell volume proportional to in-plane area,
so the energy-volume curve remains useful for locating the in-plane minimum.
Nanoworks does not derive a three-dimensional bulk modulus from this fit.

Quantum ESPRESSO pseudopotentials
---------------------------------

The standard installer installs both scalar-relativistic and fully
relativistic PseudoDojo PBE sets:

.. code-block:: console

   $ nanoworks --install-qe-pseudos

Standard QE convergence inputs should specify the physical functional
through ``XC_calc`` and **omit all ``Pseudo_*`` keywords**. Nanoworks
resolves the managed scalar-relativistic PBE PseudoDojo set from
``~/.nanoworks/pseudos/qe/``. PBE, HSE03, HSE06 and PBE0 QE
calculations all use the managed PBE pseudopotential reference.

The pseudopotential XC reference and standard managed table are derived
internally. ``Pseudo_xc`` and ``Pseudo_accuracy`` are no longer input keywords.
For JTH PAW, select ``Pseudo_family='jth'``; ``XC_calc='LDA'`` selects its
LDA-PW table. Explicit custom LDA UPFs also derive their reference from
``XC_calc='LDA'`` without requiring a managed family change.

The fully-relativistic set is installed as well, but ``dftconverge``
does not implement SOC and rejects ``SOC_calc = True``. Merely
selecting fully-relativistic UPFs does not enable SOC.

For compatibility with specialist or older calculations, explicit
``Pseudo_relativistic``, ``Pseudo_dir`` and ``Pseudopotentials``
settings remain accepted. A user-supplied UPF must be appropriate
for the intended element, valence treatment, XC reference and
scientific model. To use external files deliberately:

.. code-block:: python

   # Advanced override; not needed for managed QE calculations
   Pseudo_dir = '/path/to/upf-files'
   Pseudopotentials = {'Si': 'Si.upf'}

``Engine_executable`` can override the executable used by a convergence
backend; for QE its default is ``pw.x``. The former ``QE_pseudo_*``,
``QE_pseudopotentials``, and ``QE_executable`` names are intentionally not
accepted.

Validation and progress
-----------------------

Use ``--check`` before a long calculation. It validates task dependencies,
candidate ordering, k-point mode exclusivity, pseudopotential relativistic
mode, and the
basic numeric settings without starting GPAW or QE:

.. code-block:: console

   $ dftconverge --check -p 4 -g Si.cif -i Si-QE-convergence.py

During execution, every completed cutoff, k-point, and lattice point is
printed immediately with its total energy and energy per atom. The selected
value is printed at the end of each sweep, so a long workflow can be monitored
before all stages finish.

Outputs
-------

The work directory contains per-point GPAW or QE calculation folders plus:

* ``convergence-results.json`` with the selected parameters and all points;
* ``convergence-results.dat`` with energies and lattice-point cell volumes;
* ``convergence-cutoff.png`` with energy relative to the last cutoff point;
* ``convergence-kpoints.png`` with energy relative to the last k-point point;
* ``convergence-lattice.png`` with calculated energy-volume points, the
  quadratic fit, and its interpolated minimum when valid;
* ``<geometry>-optimized.cif`` when a bracketed lattice minimum is found.

Plot energies are in meV/atom. Cutoff and k-point plots mark the selected
converged value. The energy-volume plot separately marks the selected
calculated structure and the fitted minimum. Set ``Convergence_plot = False``
to omit all three PNG files.

Plots can later be created again, including for a run made with
``Convergence_plot = False``, without repeating any DFT calculations:

.. code-block:: console

   $ dftconverge --plot-results \
       Si-QE-convergence-results/convergence-results.json

The command checks the result schema and writes only the plots represented by
the stored sweeps. Existing plot files with the standard names are replaced.

The JSON representation stores exactly one k-point mode for each point:
``density`` for a density sweep or ``size`` for an explicit-mesh sweep. The
inactive mode is omitted.

For lattice runs, JSON includes ``volume_angstrom3`` for every sampled point
and a ``lattice_fit`` object when the quadratic fit is valid. The fit object
contains the fitted equilibrium volume and minimum energy per atom.

Ready inputs for both engines are installed in
``~/.nanoworks/examples/Convergence``.

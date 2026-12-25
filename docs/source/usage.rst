Usage
=====

Regenerate Saved Figures
------------------------

Use one command for completed optical and DOS tables, without an input
file, geometry, GPAW installation or QE executables:

.. code-block:: bash

   dftsolve --plot path/to/Si-OPTICAL-GPAW-Result-Calculation-BSE-AllData.dat
   dftsolve --plot path/to/Si-DOS-QE-Result-DOS.dat
   dftsolve --plot path/to/Si-BAND-QE-Result-Band-XYYY.dat
   dftsolve --plot path/to/Si-DOS-GPAW-Result-PDOS.dat

Use the actual filename produced by your calculation. Figures are written
beside the selected table; repeat plotting replaces its generated images.
Source tables are read without modification.

Optical Result Tables
~~~~~~~~~~~~~~~~~~~~~

Completed GPAW and QE optical workflows produce one whitespace-separated
DAT table per derived spectrum, with one header row and seven columns:

.. list-table:: Optical result columns
   :header-rows: 1

   * - Header
     - Meaning and unit
   * - Energy(eV)
     - Photon energy in eV
   * - Eps_real(1)
     - Real dielectric function, dimensionless
   * - Eps_img(1)
     - Imaginary dielectric function, dimensionless
   * - Refractive_Index(1)
     - Refractive index, dimensionless
   * - Extinction_Index(1)
     - Extinction coefficient, dimensionless
   * - Absorption(1/cm)
     - Absorption coefficient in inverse centimetres
   * - Reflectivity(1)
     - Reflectivity as a dimensionless fraction

``--plot`` reads the optical table directly and creates four standard
figures. It checks the column header, finite values and increasing
nonnegative photon-energy grid. It does not apply another scissors shift,
smoothing or energy reference change, or recompute derived columns. An
edited table is plotted as saved if it passes these numerical checks.
Older seven-column optical DAT and legacy CSV tables remain readable.
Raw dielectric-response files with fewer columns are not accepted.

DOS DAT files retain their saved energy reference. For spin-resolved DOS,
selecting either Up or Down reads and validates both sibling files and
plots Down below zero. The full saved energy range is shown.

Band DAT files are supported in long block format and wide ``-XYYY``
format, including older tables without headers. Selecting either Up or
Down validates both spin channels before plotting. New GPAW/QE band runs
also export ``*-BAND-<engine>-Result-KPath.dat`` with k-point indices,
reciprocal path distances, segment-break flags and high-symmetry labels.
Keep this small coordinate table beside the energy tables to regenerate
an axis with the saved labels, without JSON or ASE calculator states.
The replot is written to ``-Graph-Band-Saved.png`` and leaves the original
calculation plot intact. Disconnected segments are separated in the plot.

For older results without a KPath DAT, plotting uses k-point indices and
writes ``-Graph-Band-Index.png``. If a KPath file is present but does not
match the energy table, plotting stops before changing figures. It never
silently substitutes an index axis for a corrupt coordinate table.
Saved energies are used unchanged; no new Fermi shift is applied.
PDOS DAT files and legacy PDOS CSV files are also supported. The graph
shows saved s/p/d/f orbital totals and total PDOS where present. Individual
orbital and SOC j-resolved columns remain in the source table for manual
analysis. Selecting either Up or Down requires both spin tables to have
identical columns and energy grids. DOS-SOC files contain one channel and
do not require an Up/Down partner. Projected-band weight tables are not
yet accepted by this command.

DOS, PDOS and band PNG files are replaced only after a successful write;
a failed save retains the previous image and releases plotting resources.

The optical summary JSON is optional bookkeeping for settings and file
hashes. It is not the numerical data file and is not required for table
plotting, spreadsheet import or manual analysis. Selecting the summary
with ``--plot`` remains supported when hash verification of the original
recorded tables is desired. Keep it together with its tables if using
that optional mode after moving the result folder.

This mode does not accept calculation, MPI or scheduler options and does
not need ``-i`` or ``-g``.

.. _usage:

Usage
-----

When you need to use Nanoworks and its commands, you must activate the Python Environment that you created during the installation:

.. code-block:: console

   $ source ~/.venv_nw/bin/activate

After installation, the following commands will be available in your terminal:

dftsolve (formerly gpawsolve.py)
-----------------------------------

The main driver for DFT calculations using GPAW or Quantum ESPRESSO.
GPAW runs the complete Python workflow under MPI. For the QE backend,
Nanoworks remains serial and launches the supported QE executables with
the number of processes requested by the ``-p`` argument.
The GPAW restart message indicates the transition to MPI, not a resumed
calculation. The initial structure summary is shown only once per invocation.

Running ``dftsolve`` directly without ``-p`` uses one process and one
numerical thread, matching the CPU usage of ``-p 1``. With ``-p N``, each
of the N MPI processes uses one numerical thread. Nanoworks sets the
OpenMP/BLAS thread limits before loading the numerical libraries; no
environment-variable prefix is needed in the command.

QE inputs use ``disk_io='medium'`` to keep multi-k-point wavefunctions on
disk during the calculation, ``mixing_ndim=4`` for the density history, and
``diago_david_ndim=2`` for Davidson diagonalization. These internal execution
choices require no Nanoworks keywords. They reduce memory workspaces at the
cost of more disk access and potentially different iteration counts. Final
saved states remain available to later stages. They do not set a RAM limit
or guarantee that a calculation fits in memory. Cutoffs, sampling, band
counts and requested convergence thresholds are retained.

GPAW currently provides the complete Nanoworks DFT workflow. Native QE
support includes PBE plane-wave ground-state calculations, atomic and
variable-cell geometry optimization, DFT+U, spin-resolved DOS/PDOS and band
structures, projected (fat) bands, and pseudo-valence electron-density Cube
output, DFPT phonons, and ``epsilon.x`` RPA optical properties. With
``Hubbard_U``, ``Phonon_calc=True`` automatically selects Phonopy finite
displacements and ``pw.x`` force SCFs preserving collinear spin/U settings.
Matching forces can be resumed. Dry-run and Slurm decks include a serial
Python postprocessor; Nanoworks and the same Phonopy version must be available
on the execution host. Without U, the native QE DFPT route is retained. Native QE
``HSE06``, ``HSE03``, and ``PBE0`` support ground-state,
DOS/PDOS, band, projected-band, and density calculations. QE hybrid DOS/PDOS
uses a dedicated SCF state; hybrid bands use a native SCF plus ``bands.x``
and, when requested, ``projwfc.x``. QE density post-processing uses ``pp.x``
and a completed ground-state calculation. QE hybrid geometry, elastic,
phonon, and optical workflows are not supported yet.

With GPAW ``Geo_optim=True``, reaching ``Geometry_max_steps`` without force
convergence stops the workflow. Inspect the optimization log and trajectory
before repeating the calculation; later stages do not proceed from that run.

When reusing a GPAW state, keep the same atom ordering and ``Spin_calc``.
DOS, band, density, optical and phonon stages check the loaded state before
writing their results. Derived stages use its saved geometry; compatible
custom isotope masses remain those specified in the input. A same-element
site permutation cannot be identified from element names alone, so per-site
settings must retain their original indexing.

GPAW elastic trajectory caches are bound to the saved ground state, strain
sampling and electronic settings. Older or incompatible records are
recalculated. Every requested strain direction needs valid positive and
negative deformations before tensor fitting; the total record count alone
is insufficient. The fit must also determine every independent constant
(full rank) and return finite coefficients; otherwise result reporting stops.
Inspect reported strain failures before interpreting a tensor.

For ``vdW_calc='D3'``, GPAW ground, elastic and phonon force calculations
require ``dftd3`` on ``PATH``. The correction applies to both reference and
strained elastic calculators and to phonon forces. Changed dispersion settings
invalidate phonon force caches.

Semilocal QE elasticity is driven by thermo_pw 2.1.0. This Nanoworks version
supports the linked QE version 7.4.1. A different detected QE version emits
a warning without stopping the calculation. Nanoworks does not fall back to
the Python ``elastic`` package for QE calculations.

When a GPAW input enables optical calculations together with ground-state or
other post-processing stages, the same ``dftsolve`` command automatically uses
two sequential processes. The electronic stages finish first; optical then
starts in a fresh process so the earlier GPAW wave-function memory has been
released. With ``-p``, both processes use the requested MPI process count.

.. _phonon-recovery:

Phonon recovery and analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For GPAW and QE Hubbard-U finite-displacement phonons, keep the output
directory and repeat the original command to resume compatible force records.
This only reuses work within the phonon stage: ground-state and geometry
stages still follow the input flags. Changed electronic settings, geometry,
pseudopotentials or execution provenance can require new force calculations.
Native QE DFPT uses a different workflow; the commands below apply only to
finite-displacement results.

Once the required data are available, repeat analysis serially without force
SCFs. Replace ``<struct>`` with the full output prefix, including its directory:

.. code-block:: bash

    python -m nanoworks.phonon_results <struct>-PHONON-GPAW-Input-Postprocess.json
    python -m nanoworks.qe_phonon <struct>-PHONON-QE-Input-Finite-Displacement.json

The GPAW command needs its archived force constants and checks their content
hash and the exact Phonopy version. Its plan stores absolute paths. The QE
command needs all matching verified force records, the manifest, generated
inputs and referenced UPF files; raw SCF logs alone are insufficient. Neither
command needs its DFT engine installed for analysis. Keep the associated files
at their referenced paths. Analysis replaces results for the same prefix.

For a GPAW plan, ``dos_mesh``, ``band_path`` and ``temperature`` can be edited
without repeating force calculations. The archived ``band_path`` is
``[qpoint_segments, labels, connections]``, rather than an input path string.
The temperature field is ``[minimum_K, maximum_K, step_K]`` or ``null``.
Geometry, masses, electronic provenance and force-constant identity are
checked. Earlier GPAW results without a plan need a normal phonon run to
create one. Regenerate older QE execution decks that lack verified force
recording or executable provenance before running force jobs.

Both routes write ``<struct>-PHONON-<engine>-Result-Summary.json`` with status
and result paths, and ``-Result-Mesh-THz.dat`` with signed mesh frequencies.
Only ``complete`` confirms successful exports. The -0.1 THz imaginary-mode
reporting threshold is not a physical stability criterion; assess convergence
before interpreting negative modes. Al, Si and QE NiO example READMEs provide
concrete commands and cache requirements.

Workflow support
~~~~~~~~~~~~~~~~

The following table describes implemented workflow routes. It does not mean
that every material, input combination, or external-engine version has been
numerically validated. QE SOC means nonmagnetic semilocal calculations;
QE hybrid means ``HSE06``, ``HSE03``, or ``PBE0`` without SOC.

.. list-table:: Calculation-stage support
   :header-rows: 1
   :widths: 25 20 20 20 20

   * - Stage
     - GPAW semilocal
     - QE semilocal
     - QE hybrid
     - QE SOC
   * - Ground
     - Supported
     - Supported
     - Supported
     - Supported
   * - Atomic / cell relaxation
     - Supported
     - Supported
     - Unsupported
     - Supported
   * - DOS / PDOS
     - Supported
     - Supported
     - Supported
     - Supported (``l_j`` PDOS)
   * - Band / projected band
     - Supported
     - Supported
     - Supported
     - Supported (optional ``j`` selection)
   * - Density
     - Supported
     - Supported (pseudo-valence)
     - Supported (pseudo-valence)
     - Supported (total pseudo-valence)
   * - Elastic
     - Python ``elastic``
     - thermo_pw 2.1.0
     - Unsupported
     - Unsupported
   * - Phonon
     - Supported
     - Native DFPT
     - Unsupported
     - Unsupported
   * - Optical
     - RPA / BSE routes
     - ``epsilon.x`` RPA
     - Unsupported
     - Unsupported

GPAW hybrid stage validation allows ground, atomic relaxation, elastic,
DOS, band, density, and optical stages; hybrid cell relaxation and phonon
stages are rejected. GPAW SOC uses its own post-processing route and is
not equivalent to QE's self-consistent spinor workflow. In particular,
GPAW SOC DOS requires ``DOS_integration = 'smearing'``. Magnetic QE SOC,
QE hybrid-SOC, and spin-texture outputs are not implemented.

Use ``--check`` for the actual input's supported combinations, dependencies,
and required programs. External-engine smoke calculations remain necessary
to validate scientific results.

.. code-block:: console

   $ dftsolve -p <cores> -g <geometry.cif> -i <input.py>

or with auto mode:

.. code-block:: console

   $ dftsolve -p <cores> -g <geometry.cif> -a

Auto mode writes a compact input containing the selected engine, workflow,
resolved numeric cutoff, nondefault settings and explicit command-line
overrides. Standard pseudo selectors and unused hybrid controls need not
be repeated. Reuse the saved input with the geometry supplied through ``-g``.
Input files are read afresh on every load, so edits are applied immediately
and identically named inputs in different directories remain independent.
Imports from the input's own directory continue to work.

The initial k-point mesh uses ASE's reciprocal-space density conversion
(3 points per inverse Angstrom), with one point along directions identified
as possible vacuum by auto mode. This is a geometry heuristic, not a
determination of dimensionality or electrostatic boundary conditions.
Inspect the selected mesh, especially for non-orthogonal cells, large
supercells or slabs. Explicit mesh overrides are respected, and a supplied
``Ground_kpts_density`` takes precedence over the explicit mesh.

Auto mode starts with PBE. For QE, installed UPFs with positive wavefunction
cutoff recommendations supply the largest required starting value across the
elements, rounded upward to whole eV. All species must have usable hints to
choose a value below 450 eV. Missing hints retain at least 450 eV, and input
generation before dataset installation also retains 450 eV; preflight still
checks that the required datasets are installed. JTH UPFs can lack these
hints, so PAW alone does not imply a lower starting cutoff. No datasets are
downloaded or switched during this selection. An explicit
``--set Wavefunction_cutoff=...`` always wins. The saved input records the
selected numeric value for reuse, without selecting again.

GPAW auto mode retains 450 eV. A normal input file defaults to 340 eV and a
5 x 5 x 5 mesh when no sampling settings are supplied. Enlarging a periodic
cell reduces its mesh at fixed density. These are starting settings; cutoff
and k-point convergence still need to be checked for the chosen material.

.. _dftsolve-short-input:

Short QE inputs
~~~~~~~~~~~~~~~

An input only needs the requested workflow and the numerical settings that
should differ from the defaults. For a ground-state, DOS and band workflow:

.. code-block:: python

   Engine = 'QE'
   Ground_calc = True
   DOS_calc = True
   Band_calc = True
   Wavefunction_cutoff = 600  # eV; illustrative starting value
   Ground_kpts_density = 3.0

Run it with ``dftsolve -i input.py -g structure.cif``. Choose converged cutoff
and sampling values for the material, for example with ``dftconverge``.
The example does not imply convergence at 600 eV or this k-point density.

.. list-table:: Settings that can usually be omitted from a QE input
   :header-rows: 1
   :widths: 35 65

   * - Setting
     - Default or inherited choice
   * - ``Mode``, ``XC_calc``
     - PW and PBE.
   * - ``Pseudo_family``, ``Pseudo_relativistic``, ``Pseudo_dir``, ``Pseudopotentials``
     - Installed standard PseudoDojo files selected from XC and SOC; JTH PAW is opt-in.
   * - ``SCF_accuracy``, ``Electronic_solver``
     - Normal electronic convergence and the engine's default solver.
   * - ``Occupation_scheme``, ``Smearing_width``
     - Fermi--Dirac occupations with a 0.05 eV width, as in GPAW.
   * - ``DOS_integration``
     - Tetrahedra, independently of the SCF occupation scheme.
   * - ``Density_cutoff_ratio``
     - UPF-aware density cutoff with a fourfold baseline.
   * - ``Band_path``, ``Phonon_path``
     - ASE symmetry path for the final cell.
   * - DOS, optical and elastic k-point settings
     - Ground-state sampling, with independent overrides when needed.
   * - ``DOS_num_of_bands``, ``Band_num_of_bands``
     - Planned or saved ground-state allocation.
   * - ``Opt_num_of_bands``
     - Starting count from UPF valences, including empty bands.
   * - ``Opt_FD_smearing``
     - Ground occupation scheme and width.

Add ``Optical_calc=True``, ``Phonon_calc=True`` or ``Elastic_calc=True`` only
for stages that are wanted and supported by the chosen method. An omitted
calculation flag remains false. Stage-specific meshes, counts and other
explicit choices continue to override inherited values.

For orbital-projected bands, enable ``Band_calc=True`` and supply a nonempty
``Projections`` list. Use ``Projections=[]`` for plain bands. The same input
pattern applies to GPAW and QE; see :ref:`projected-band-selection` for atom
indices, orbital groups, colors and output interpretation. No band stage is
started when ``Band_calc=False``. GPAW SOC projected bands remain unsupported.

.. note::

   ``Projected_band_plot`` has been removed. Delete it from older input files
   and command-line overrides. A previous ``True`` request needs a nonempty
   ``Projections`` list; for the former all-orbital fallback, explicitly list
   every atom index and use ``orbital=None``. A previous ``False`` request
   should use an empty list. Store reusable but inactive groups under a
   private Python name such as ``_projections`` and assign
   ``Projections = _projections`` only when wanted.

   ``Pseudo_xc`` and ``Pseudo_accuracy`` have also been removed from DFT and
   convergence inputs. Delete these assignments; ``XC_calc`` and
   ``Pseudo_family`` select the supported reference and standard table.
   Existing explicit UPF files remain selectable through ``Pseudo_dir`` and
   ``Pseudopotentials``. No dataset family is changed during this resolution.

.. _dftsolve-paw-input:

PAW electronic calculations with QE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For managed PAW datasets, install JTH once:

.. code-block:: console

   $ nanoworks --install-qe-pseudos --pseudo-family jth

Add just ``Pseudo_family = 'jth'`` to a QE input. XC matching, file names and
paths are resolved automatically. A short bundled electronic example is:

.. literalinclude:: ../../nanoworks/examples/Si-2atoms-optical/Si-QE-PAW-electronic.py
   :language: python

From that example directory, run:

.. code-block:: console

   $ dftsolve -i Si-QE-PAW-electronic.py -g Si_mp-149_primitive_Example.cif

Its cutoff and mesh are illustrative starting settings. This input has not
been established as a PAW accuracy or memory benchmark. Converge the chosen
datasets for the required observable. PAW can reduce the wavefunction basis,
but the density grid and valence configuration also affect memory; lower
RAM use than NC is not guaranteed.

The existing PseudoDojo NC default remains available for workflows requiring
it. JTH is scalar-relativistic and cannot be used for the current QE SOC or
``epsilon.x`` optical workflows. Nanoworks rejects these combinations rather
than switching dataset families. Use separate result directories and compute
a new ground state when changing families. See :doc:`installation` for the
library details and :doc:`dftsolve_keywords` for advanced overrides.

Command-line keyword overrides
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``-E`` / ``--engine`` to select a backend for one invocation without
editing the input's ``Engine`` keyword. The lowercase ``-e`` / ``--energy``
continues to enable energy-consumption measurement.

.. code-block:: console

   $ dftsolve -g Si.cif -i input.py -E QE
   $ dftsolve -g Si.cif -i input.py -E QE -s "Wavefunction_cutoff=600" -s "DOS_calc=True"
   $ dftsolve -g Si.cif -i input.py --set "Engine='GPAW'" --set "Band_path='GXM'"

The repeatable ``-s`` / ``--set`` option accepts ``Keyword=value``. Values
can be numbers, ``True`` / ``False``, ``None``, quoted strings, lists, or
dictionaries. A single bare identifier such as ``QE`` is also accepted as
a string. Python expressions and function calls are not evaluated by this
option. Quote the entire assignment in the shell when it contains spaces,
lists, dictionaries, or string quotes.

Precedence is command-line override, explicit input value, then backend
default. Overrides are applied before configuration validation and backend
defaults are resolved. Explicit input values are preserved unless overridden;
switching engines does not automatically translate unsupported settings.
For repeated ``--set`` assignments to the same keyword, the last value wins.
Conflicting ``--engine`` and ``--set Engine=...`` selections are rejected,
as are unknown keywords and unsupported calculation combinations.

Overrides also apply to ``--check``, ``--check --json``, ``--dry-run`` and
``-a`` auto mode, and survive GPAW MPI and optical process relaunches.
Preflight reports and dry-run JSON plans record the supplied overrides.
Normal calculations print them and save
``*-CONFIG-<engine>-Input-Overrides.json``. Existing input files are never
edited. Auto mode's newly generated input includes the override assignments.

Preflight Check
~~~~~~~~~~~~~~~

Use ``--check`` to validate an input without starting calculations or creating
its output directory:

.. code-block:: console

   $ dftsolve --check -p 4 -g geometry.cif -i input.py

The report lists the resolved calculation stages, engine and mode, required
executables, MPI launcher, QE pseudopotentials, and saved ground-state
dependencies. It also rejects unsupported engine/stage combinations before a
job is submitted. A ready workflow exits with status ``0``; a blocked workflow
exits with status ``2``.

GPAW dependency checks do not import the numerical GPAW engine. If the
package is missing, ``--check`` reports it as a blocked dependency in the
same text or JSON report instead of stopping with an import traceback.

Use ``--json`` with ``--check`` for a versioned machine-readable report suitable
for CI and job-submission scripts:

.. code-block:: console

   $ dftsolve --check --json -p 4 -g geometry.cif -i input.py

QE Dry Run
~~~~~~~~~~

Use ``--dry-run`` to render native QE input files without launching any QE
program:

.. code-block:: console

   $ dftsolve --dry-run -p 4 -g geometry.cif -i input.py

The command writes the selected QE workflow inputs, a versioned JSON plan, and
an executable shell script in the normal result directory. The plan records job
dependencies, commands, input/output paths, working directories, and requested
process count. Semilocal workflows and the supported hybrid ground-state,
DOS/PDOS, band, and projected-band workflows can be prepared. Hybrid band plans
also record the physical band-point indices and the EXX helper-point range. QE
executables and an existing saved state are not required during preparation;
pseudopotentials are required when a ``pw.x`` input is rendered.

Slurm Script Generation
~~~~~~~~~~~~~~~~~~~~~~~

Use ``--scheduler slurm`` with ``--dry-run`` to generate an additional Slurm
batch script:

.. code-block:: console

   $ dftsolve --dry-run --scheduler slurm -p 48 \
       --slurm-time 2-00:00:00 --slurm-memory 64G \
       --slurm-account PROJECT --slurm-qos normal \
       --slurm-module gcc/13.2 \
       --slurm-module quantum-espresso/7.4.1 \
       -g geometry.cif -i input.py

The requested process count becomes both ``#SBATCH --ntasks`` and the task
count for each sequential ``srun`` step. Optional account, partition, memory,
wall-time, QoS, and job-name settings are written as ``#SBATCH`` directives.
Each ``--slurm-module`` value becomes a ``module load`` line and is also stored
in the JSON plan. Repeat the option when the site requires compiler, MPI, and
Quantum ESPRESSO modules. Use the QE 7.4.1 module and, for elastic workflows,
also load thermo_pw 2.1.0 if the site provides it separately. If the option is
omitted, add the site-specific environment setup to the generated ``.slurm``
file before submission.

Reusable Cluster Profiles
~~~~~~~~~~~~~~~~~~~~~~~~~

Slurm settings can be stored in a JSON profile instead of being repeated on
every command. Pass a file path directly or place a named profile at
``~/.config/nanoworks/clusters/<name>.json``:

.. code-block:: json

   {
     "slurm": {
       "time": "1-00:00:00",
       "memory": "64G",
       "partition": "compute",
       "account": "YOUR_PROJECT",
       "qos": "normal",
       "modules": ["quantum-espresso/7.4.1"],
       "job_name": "nanoworks-qe"
     }
   }

.. code-block:: console

   $ dftsolve --dry-run --cluster-profile truba -p 48 \
       -g geometry.cif -i input.py

A bundled template is available after ``nanoworks --install-examples`` at
``~/.nanoworks/examples/slurm-profiles/truba-example.json``. Edit its
placeholder project and site-specific scheduler/module values before use.

Supplying ``--cluster-profile`` selects Slurm automatically. Explicit
``--slurm-*`` options override the corresponding profile values. Profiles do
not accept arbitrary shell commands; module names and scheduler values pass
the same validation used for direct command-line options.

**Arguments:**

* -g, --geometry: Path to the geometry file (CIF format).
* -i, --input: Path to the python input file defining calculation parameters.
* -e, --energy: (Optional) Measure energy consumption (Intel CPUs only).
* -v, --version: Version information.
* -p, --parallel: Number of MPI processes (default: 1), with one numerical thread per process.
* -a, --auto: Auto mode. Automatically generate input parameters based on geometry.
* --check: Validate the workflow and dependencies without starting calculations.
* --json: Print ``--check`` results as machine-readable JSON.
* --dry-run: Write native QE inputs and an execution plan without running calculations.
* --scheduler: Select ``local`` or ``slurm`` script generation for ``--dry-run``.
* --cluster-profile: JSON Slurm profile path or a name from the user profile directory.
* --slurm-time: Slurm wall time in ``HH:MM:SS`` or ``D-HH:MM:SS`` form.
* --slurm-memory: Optional Slurm memory request such as ``64G``.
* --slurm-partition: Optional Slurm partition name.
* --slurm-account: Optional Slurm account or project name.
* --slurm-qos: Optional Slurm quality-of-service name.
* --slurm-module: Module to load; repeat for multiple modules.
* --slurm-job-name: Optional Slurm job name.


dftconverge
-----------

Run engine-independent cutoff, k-point, and lattice-scale optimization with
GPAW or Quantum ESPRESSO. Completed workflows save numerical results and
cutoff, k-point, and fitted energy-volume figures:

.. code-block:: console

   $ dftconverge --check -p 4 -g structure.cif -i convergence.py
   $ dftconverge -p 4 -g structure.cif -i convergence.py
   $ dftconverge --plot-results results/convergence-results.json

The last form regenerates figures from saved JSON without running GPAW or QE.
See :doc:`dftconverge` for input keywords, task dependencies, and outputs.


mdsolve (formerly asapsolve.py)
----------------------------------

Perform molecular dynamics calculations using ASAP3 or LAMMPS with OpenKIM interatomic potentials. ASAP currently provides NVT Langevin dynamics. LAMMPS provides NVT Langevin, NVE, and fully periodic 3D isotropic NPT dynamics through the same input workflow.

.. code-block:: console

   $ mdsolve -g <geometry.cif> -i <input.py>

**Arguments:**

* -g, --geometry: Path to the geometry file.
* -i, --input: Path to the input file overriding default parameters (e.g., potential selection).

mlsolve (New!)
-----------------

Run geometry optimizations, static, bulk EOS, 3D/2D elastic or bulk phonon calculations using Machine Learning Force Fields.

.. code-block:: console

   $ mlsolve -g <geometry.cif> -i <input.py>

**Arguments:**

* -g, --geometry: Input geometry file (cif, xyz, POSCAR, etc.).
* -i, --input: Path to the python input file defining calculation parameters.

**Example:**

Optimize a structure using MACE (assuming parameters are in `ml_input.py`)

.. code-block:: console

   $ mlsolve -g structure.cif -i ml_input.py


**Supported Models:** `mace`, `chgnet`, `sevennet`

Set ``task = 'static'`` to evaluate the total energy and maximum atomic force
without changing the structure. The result is printed and saved as
``<structure>-ML-STATIC-Result.dat`` in the output directory, with units,
model, device, Nanoworks version and calculation status. A failed evaluation
has status ``failed`` and missing numerical results (``nan``).

Set ``task = 'eos'`` for a 3D bulk volume scan with equilibrium volume, bulk
modulus and pressure derivative. The workflow saves raw data, sampled
structures, JSON metadata and a PNG graph. See :ref:`mlsolve_keywords` and the
``Bulk-Cu-ML-EOS`` example for settings and fit validity checks.

Set ``task = 'elastic'`` for a stress-strain tensor and mechanical diagnostics,
with optional fixed-cell internal relaxation. 3D results use GPa; 2D in-plane
results use N/m. See :ref:`mlsolve_keywords` and ``Bulk-Cu-ML-Elastic``.

Set ``task = 'phonon'`` for harmonic 3D bulk phonon bands and DOS from MLIP
finite-displacement forces. Signed THz frequencies, raw force caches, force
constants, JSON diagnostics and a PNG plot are retained. Start from a relaxed
cell; converge supercell size, displacement amplitude and q sampling. See
:ref:`mlsolve_keywords` and ``Bulk-Cu-ML-Phonon``.

Reading calculation results
---------------------------

Check the command's exit status and current log before interpreting saved
files. A previous calculation may have left results in the same directory.
A successful command does not by itself establish numerical convergence
with respect to all scientific parameters.

* DFT: engine input and log files, stage-specific result tables and plots,
  final structures and saved ground states. Inspect the ground-state log
  for energy, electronic settings and convergence.
* Convergence: ``convergence-results.dat`` contains the sampled energies;
  ``convergence-results.json`` records selections and sweep metadata.
* MD: ``*-Energy.dat`` contains the simulation energy, temperature and
  available pressure and volume records; trajectory and final structure
  files accompany the numerical data.
* ML: static result tables, optimization logs and structures, or the
  task-specific EOS, elastic and phonon result files described above.

Numerical ``.dat`` files use whitespace-separated columns with units in
their headers. ``Citations.md`` provides basic references for completed
work, not a guarantee of convergence or a complete methods record.

nanoworks
------------

A helper CLI to locate package resources, install examples and install the default Quantum ESPRESSO pseudopotential library.

.. code-block:: console

    (.venv-nw) $ nanoworks
    usage: nanoworks [-h] [-v] [--install-examples] [--install-qe-pseudos]
                     [--pseudo-family {pseudodojo,jth}]

    Nanoworks CLI tool

    options:
      -h, --help          show this help message and exit
      -v, --version       Show version and detailed library information
      --install-examples  Copy example files to ~/.nanoworks/examples
      --install-qe-pseudos
                          Install a managed Quantum ESPRESSO pseudopotential library
      --pseudo-family {pseudodojo,jth}
                          Dataset family (default: pseudodojo NC)

The QE pseudopotentials can be installed separately with:

.. code-block:: console

    (.venv-nw) $ nanoworks --install-qe-pseudos

To add the optional JTH v2.0 PBE and LDA-PW PAW tables:

.. code-block:: console

   $ nanoworks --install-qe-pseudos --pseudo-family jth

Use ``Pseudo_family='jth'`` in the QE input to select them; ``XC_calc``
selects PBE or LDA-PW. Without that keyword, PseudoDojo NC remains the
default. JTH does not support SOC or ``epsilon.x``/Yambo optical workflows.
See :doc:`installation` for installation and cutoff details.

qeconverter
-----------

``qeconverter`` converts a Quantum ESPRESSO ``pw.x`` input into a
Nanoworks Python input and a CIF geometry file.

The generated input contains enabled workflow flags and converted settings;
it omits redundant PW/PBE defaults and false stage flags. The normal result
directory uses the CIF stem. Supply ``--outdirname`` for a different directory
or ``--xc`` for an explicit functional choice; these overrides are retained.
Numerical source choices and conversion notices remain in the generated
input, including the native QE fourfold density-cutoff ratio when
``ecutrho`` was omitted.

.. code-block:: console

   $ qeconverter --input si.scf.in --output-dir example_folder --system-name SiliconQE

The converter recognizes SCF, NSCF, bands, relax, and variable-cell
relaxation inputs. It preserves commonly used plane-wave cutoff,
k-point, occupation, charge, band-count, geometry-relaxation, symmetry,
and collinear-spin settings.

Use ``--xc HSE06``, ``--xc HSE03``, or ``--xc PBE0`` to override the
exchange-correlation functional in the generated QE input. The resulting
input can use the native QE hybrid electronic workflows described above.

QE 7.4.1 ``HUBBARD`` cards containing on-site ``U`` terms are converted
to the common Nanoworks ``Hubbard_U`` syntax. For example:

.. code-block:: text

   HUBBARD (ortho-atomic)
   U O-2p 7.0
   U Zn-3d 10.0

is converted to:

.. code-block:: python

   Hubbard_U = {
       'O-2p': 7.0,
       'Zn-3d': 10.0,
   }

Split magnetic species such as ``Fe1`` and ``Fe2`` are merged into the
corresponding chemical element when their Hubbard corrections agree.
Unsupported projector definitions, inter-site ``V`` terms, conflicting
species corrections, and other non-exact conversions produce
``NOTICE`` comments rather than silently discarding the difference.

Pseudopotential files are not required for basic conversion. When the
source UPF files are available, ``qeconverter`` can use their
``z_valence`` values to reconstruct initial magnetic moments more
accurately.

vaspconverter
-------------

Command for creating nanoworks input and geometry files from VASP files

.. code-block:: console

   $ vaspconverter --poscar POSCAR --incar INCAR --kpoints KPOINTS --output-dir example_folder --system-name Silicon


Examples
--------

The ``nanoworks`` package provides a comprehensive set of examples demonstrating how to use the framework for various types of materials science calculations. To find these examples, firstly activate your virtual environment:

.. code-block:: console

    $ source ~/.venv_nw/bin/activate

then install examples with nanoworks command:

.. code-block:: console

    (.venv_nw) $ nanoworks --install-examples

Now your example folder is located in the ``~/.nanoworks/examples/``. For more information, please visit `Examples <https://nanoworks.readthedocs.io/en/latest/examples.html>`_ webpage.

Adapting inputs
---------------

.. toctree::
   :maxdepth: 1

   tutorials/adapt-a-material

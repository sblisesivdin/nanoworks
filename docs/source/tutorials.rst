.. _tutorials:
.. _tutorial-examples-setup:

Tutorials
=========

Choose an example. Each page shows the input, the run command and the results.
Comments beside the input lines explain their purpose.

If you are new to Nanoworks, start with
:doc:`silicon bands and DOS <tutorials/silicon-gpaw>` or
:ref:`a short QE input <dftsolve-short-input>` after installing the chosen
engine. For a different scientific task, consult :doc:`capabilities`.
The :doc:`input_file_keywords` reference explains how to adapt the examples.

Install the bundled examples once:

.. code-block:: bash

   nanoworks --install-examples

An existing examples directory is preserved. After upgrading Nanoworks,
if you need the new examples, rename the old directory to a backup name
of your choice before running the installation command again. Keep any
previous calculation results you need.

Use the inputs bundled with your installed version; keep the selected
engine and potentials installed. Adjust the process count in the commands
to your machine. For DFT inputs, append ``--check`` to the command to
check the calculation setup before running.

Work in separate copies of an example directory when comparing backends
or independent calculations that use the same result directory. Keep
the ground-state files with the corresponding input for later stages.
Check the current calculation logs before interpreting existing output files.

The figures and numerical values on these pages illustrate recorded
calculations; they are not a new validation of every software release.

.. toctree::
   :maxdepth: 1

   examples/wse2-qe-soc
   examples/wse2-gpaw-soc
   tutorials/fe-qe-spin
   examples/graphene-gpaw-vacancy
   examples/graphene-gpaw-charge
   examples/silicon-qe-optics
   examples/silicon-gpaw-rpa
   examples/silicon-gpaw-bse
   examples/gaas-gpaw
   tutorials/silicon-gpaw
   examples/mos2-gpaw-reference
   examples/si-qe-dfpt-phonons
   examples/al-qe-dfpt-phonons
   examples/si-gpaw-phonons
   examples/al-gpaw-phonons
   examples/si-hse-gpaw-dos
   examples/cr2o-gpaw-spin
   examples/zno-qe-hubbard
   examples/zno-gpaw-hubbard
   examples/nio-qe-hubbard-phonons
   tutorials/silicon-convergence
   tutorials/silicon-convergence-gpaw
   tutorials/cu-ml-eos
   tutorials/cu-ml-phonon
   tutorials/cu-ml-elastic
   tutorials/graphene-ml
   tutorials/si-hse-qe
   tutorials/silicon-rpa-matched-width
   tutorials/argon-md
   examples/tic-gpaw
   examples/si-qe-elastic-smoke
   tutorials/mos2-qe-d3
   tutorials/qe-conversion
   tutorials/vasp-conversion
   tutorials/slurm

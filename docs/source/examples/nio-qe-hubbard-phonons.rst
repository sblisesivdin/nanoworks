NiO: antiferromagnetic DFT+U phonons (QE)
=========================================

.. literalinclude:: ../../../nanoworks/examples/NiO-QE-Hubbard-phonon/NiO-QE-phonon.py
   :language: python
   :lines: 5-
   :caption: NiO-QE-phonon.py

:download:`Download NiO-QE-phonon.py <../../../nanoworks/examples/NiO-QE-Hubbard-phonon/NiO-QE-phonon.py>`.

Run
---

Requires QE, the managed pseudopotentials and Phonopy. The supplied
``Hubbard_U`` selects the finite-displacement phonon route rather than
native QE DFPT.

.. code-block:: bash

   cd ~/.nanoworks/examples/NiO-QE-Hubbard-phonon
   dftsolve -p 4 -i NiO-QE-phonon.py

Results
-------

.. note::

   This example is a qualitative demonstration. For reliable quantitative
   results, optimize the structure where appropriate and converge the
   numerical settings.

Results are in ``NiO-QE-phonon-results/``. First verify that opposite Ni
layers keep opposite magnetic moments after SCF. Read phonon bands and DOS
only for that magnetic state. The four-atom reference cell has 12 phonon branches; the larger displaced
supercell is used to calculate the force constants. Negative frequencies require
force, displacement and supercell convergence checks.

.. figure:: ../_static/examples/nio-qe-hubbard-phonons.svg
   :alt: NiO: antiferromagnetic DFT+U phonons (QE) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/nio-qe-hubbard-phonons>`.

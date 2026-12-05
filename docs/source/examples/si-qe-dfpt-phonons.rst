Silicon: phonons (QE)
=====================

.. literalinclude:: ../../../nanoworks/examples/Si-phonon/Si-phonon.py
   :language: python
   :lines: 5-
   :caption: Si-phonon.py

:download:`Download Si-phonon.py <../../../nanoworks/examples/Si-phonon/Si-phonon.py>`.

Run
---

Requires QE (``pw.x``, ``ph.x``, ``q2r.x`` and ``matdyn.x``) and the
managed pseudopotentials.

``-E QE`` selects native DFPT for this shared input. ``Phonon_supercell``
sets the DFPT q-grid, not a displaced supercell. QE reuses the ground-state
electronic cutoff and k mesh; the finite-displacement cutoff, k mesh and
``Phonon_displacement`` settings do not control this DFPT calculation.

.. code-block:: bash

   cd ~/.nanoworks/examples/Si-phonon
   dftsolve -E QE -p 4 -i Si-phonon.py -g Si_mp-149_primitive.cif

Results
-------

.. note::

   This example is a qualitative demonstration. For reliable quantitative
   results, optimize the structure where appropriate and converge the
   numerical settings.

The result directory uses the CIF stem. Read frequency versus reciprocal-space path distance in the band table;
the phonon DOS is a mode density as a function of frequency.
A two-atom primitive cell has three acoustic and three optical branches. Negative
frequencies indicate imaginary modes. Small acoustic residuals near Gamma
need numerical convergence checks before diagnosing an instability.
The recorded highest Gamma optical mode is about 15.09 THz after ASR.

.. figure:: ../_static/examples/si-qe-dfpt-phonons.svg
   :alt: Silicon: phonons (QE) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/si-qe-dfpt-phonons>`.

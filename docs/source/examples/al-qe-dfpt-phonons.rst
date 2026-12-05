Aluminium: phonons (QE)
=======================

.. literalinclude:: ../../../nanoworks/examples/Al-phonon/Al-phonon.py
   :language: python
   :lines: 5-
   :caption: Al-phonon.py

:download:`Download Al-phonon.py <../../../nanoworks/examples/Al-phonon/Al-phonon.py>`.

Run
---

Requires QE (``pw.x``, ``ph.x``, ``q2r.x`` and ``matdyn.x``) and the
managed pseudopotentials.

``-E QE`` selects native DFPT for this shared input. ``Phonon_supercell``
sets the DFPT q-grid, not a displaced supercell. QE reuses the ground-state
electronic cutoff and k mesh; the finite-displacement cutoff, k mesh and
``Phonon_displacement`` settings do not control this DFPT calculation.

.. code-block:: bash

   cd ~/.nanoworks/examples/Al-phonon
   dftsolve -E QE -p 4 -i Al-phonon.py -g Al_mp-134_primitive.cif

Results
-------

.. note::

   This example is a qualitative demonstration. For reliable quantitative
   results, optimize the structure where appropriate and converge the
   numerical settings.

The result directory uses the CIF stem. Read frequency versus reciprocal-space path distance in the band table;
the phonon DOS is a mode density as a function of frequency.
A one-atom primitive cell has three acoustic branches. Negative
frequencies indicate imaginary modes. Small acoustic residuals near Gamma
need numerical convergence checks before diagnosing an instability.
The thermal tables give harmonic free energy, entropy and heat capacity.

.. figure:: ../_static/examples/al-qe-dfpt-phonons.svg
   :alt: Aluminium: phonons (QE) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/al-qe-dfpt-phonons>`.

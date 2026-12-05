.. _al-gpaw-phonons:

Aluminium: phonons (GPAW)
=========================

.. literalinclude:: ../../../nanoworks/examples/Al-phonon/Al-phonon.py
   :language: python
   :lines: 5-
   :caption: Al-phonon.py

:download:`Download Al-phonon.py <../../../nanoworks/examples/Al-phonon/Al-phonon.py>`.

Run
---

Requires GPAW, its PAW datasets and Phonopy.

GPAW uses finite-displacement forces and Phonopy. Here ``Phonon_supercell``
defines the actual displaced supercell, and ``Phonon_displacement`` sets the
atomic displacement in angstrom. Converge these settings and the force
calculation before interpreting phonon frequencies.

.. code-block:: bash

   cd ~/.nanoworks/examples/Al-phonon
   dftsolve -E GPAW -p 4 -i Al-phonon.py -g Al_mp-134_primitive.cif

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

.. figure:: ../_static/examples/al-gpaw-phonons.png
   :alt: Aluminium: phonons (GPAW) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/al-gpaw-phonons>`.

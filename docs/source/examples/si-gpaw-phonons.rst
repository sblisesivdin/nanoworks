.. _si-gpaw-phonons:

Silicon: phonons (GPAW)
=======================

.. literalinclude:: ../../../nanoworks/examples/Si-phonon/Si-phonon.py
   :language: python
   :lines: 5-
   :caption: Si-phonon.py

:download:`Download Si-phonon.py <../../../nanoworks/examples/Si-phonon/Si-phonon.py>`.

Run
---

Requires GPAW, its PAW datasets and Phonopy.

GPAW uses finite-displacement forces and Phonopy. Here ``Phonon_supercell``
defines the actual displaced supercell, and ``Phonon_displacement`` sets the
atomic displacement in angstrom. Converge these settings and the force
calculation before interpreting phonon frequencies.

.. code-block:: bash

   cd ~/.nanoworks/examples/Si-phonon
   dftsolve -E GPAW -p 4 -i Si-phonon.py -g Si_mp-149_primitive.cif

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

.. figure:: ../_static/examples/si-gpaw-phonons.png
   :alt: Silicon: phonons (GPAW) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/si-gpaw-phonons>`.

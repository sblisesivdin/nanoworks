WSe2: spin-orbit coupling (GPAW)
================================

.. literalinclude:: ../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-with-SOC.py
   :language: python
   :lines: 5-
   :caption: WSe2-with-SOC.py

:download:`Download WSe2-with-SOC.py <../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-with-SOC.py>`.

**Companion input: WSe2-wo-SOC.py**

.. literalinclude:: ../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-wo-SOC.py
   :language: python
   :lines: 5-
   :caption: WSe2-wo-SOC.py

:download:`Download WSe2-wo-SOC.py <../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-wo-SOC.py>`.

Run
---

Requires GPAW and its PAW datasets. Use a separate copy of the example
if you also run the QE comparison, which shares the scalar result directory.

.. code-block:: bash

   cd ~/.nanoworks/examples/SOC-WSe2-noCIF
   dftsolve -p 4 -i WSe2-wo-SOC.py
   dftsolve -p 4 -i WSe2-with-SOC.py

Results
-------

.. note::

   This example is a qualitative demonstration. For reliable quantitative
   results, optimize the structure where appropriate and converge the
   numerical settings.

Compare bands in ``WSe2-wo-SOC/`` and ``WSe2-with-SOC/`` at the same K point.
The recorded SOC valence splitting is about 0.5012 eV. Measure splitting
within one spectrum; separate Fermi zeros do not align the two spectra absolutely.
GPAW evaluates SOC by postprocessing scalar-relativistic eigenstates,
not by making the charge density self-consistent with SOC. Use the bands
for the splitting comparison. The archived SOC DOS amplitudes have a known
historical weight-normalization limitation; see the detailed audit below.

.. figure:: ../_static/examples/wse2-gpaw-soc-bands.png
   :alt: WSe2: spin-orbit coupling (GPAW) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/wse2-gpaw-soc>`.

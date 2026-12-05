WSe2: spinor bands and orbital weights (QE)
===========================================

.. literalinclude:: ../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-QE-with-SOC.py
   :language: python
   :lines: 5-
   :caption: WSe2-QE-with-SOC.py

:download:`Download WSe2-QE-with-SOC.py <../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-QE-with-SOC.py>`.

**Companion input: WSe2-wo-SOC.py**

.. literalinclude:: ../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-wo-SOC.py
   :language: python
   :lines: 5-
   :caption: WSe2-wo-SOC.py

:download:`Download WSe2-wo-SOC.py <../../../nanoworks/examples/SOC-WSe2-noCIF/WSe2-wo-SOC.py>`.

Run
---

Requires QE and the scalar- and fully relativistic PBE PseudoDojo
pseudopotentials. The optional scalar-only JTH family is not suitable for SOC.

The first command uses the shared non-SOC input with QE selected explicitly.
Use a separate copy of the example directory if you also run the GPAW
comparison: the non-SOC input uses the same ``Outdirname`` for both engines.

.. code-block:: bash

   cd ~/.nanoworks/examples/SOC-WSe2-noCIF
   dftsolve -E QE -p 4 -i WSe2-wo-SOC.py -s DOS_integration=tetrahedron
   dftsolve -p 4 -i WSe2-QE-with-SOC.py

Results
-------

.. note::

   This example is a qualitative demonstration. For reliable quantitative
   results, optimize the structure where appropriate and converge the
   numerical settings.

The result directories are ``WSe2-wo-SOC/`` and ``WSe2-QE-with-SOC/``.
Compare the scalar and SOC band tables at K. The recorded SOC valence
splitting is 0.5034 eV and the conduction splitting is 7.0 meV.
The projected bands distinguish the selected angular-momentum components.
Measure splittings within the same calculation. The scalar and spinor
calculations use different pseudopotential datasets; the comparison does not
isolate SOC as the only numerical difference.

.. figure:: ../_static/examples/wse2-qe-band-edge-comparison.svg
   :alt: WSe2: spinor bands and orbital weights (QE) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/wse2-qe-soc>`.

.. _tutorial-fe-spin:

Iron: spin, projected bands and density (QE)
============================================

.. literalinclude:: ../../../nanoworks/examples/Fe-QE-spin-smoke/Fe-QE-spin-smoke.py
   :language: python
   :lines: 5-
   :caption: Fe-QE-spin-smoke.py

:download:`Download Fe-QE-spin-smoke.py <../../../nanoworks/examples/Fe-QE-spin-smoke/Fe-QE-spin-smoke.py>`.

Run
---

Requires QE and the managed pseudopotentials.

.. code-block:: bash

   cd ~/.nanoworks/examples/Fe-QE-spin-smoke
   dftsolve -p 4 -i Fe-QE-spin-smoke.py

.. _projected-band-selection:

Select atoms and orbitals for projected bands
---------------------------------------------

Only two settings control this part of the workflow:

.. code-block:: python

   Band_calc = True
   Projections = [
       {'atoms': [0], 'orbital': 'd', 'color': 'red', 'label': 'Fe-d'},
       {'atoms': [0], 'orbital': 's', 'color': 'orange', 'label': 'Fe-s'},
   ]

The list defines what to show and enables the projected-band output. Use
``Projections=[]`` to draw plain bands instead. ``Band_calc=False`` skips
bands even when the list is populated. The settings above are part of the
full input shown at the top of this page; geometry, ground state, cutoff,
sampling and any magnetic initialization are still needed for a fresh run.

Atom indices start at zero and follow the input structure's site order.
This example has one Fe atom, so ``[0]`` selects it. For another material,
list the desired sites in each group, such as ``[0, 1]`` to sum two atoms.
Choose an available ``s``, ``p``, ``d`` or ``f`` channel. ``orbital=None``
sums all available orbital channels on the selected sites. To show a total
contribution, put every atom index in one group and use ``orbital=None``.
Colors and legend labels can be set independently for each group.

Marker size represents orbital weight at each band and k-point. It is not
an additional energy curve. Spin-polarized runs write separate Up and Down
projected figures, with energies referenced to the same Fermi level as the
plain bands. The images below show the recorded Fe result; changing the
selection changes the displayed contributions, not the physical model.

The same ``Band_calc`` and ``Projections`` settings work with GPAW for its
supported scalar-relativistic workflows. QE uses ``projwfc.x`` for weights;
its SOC selections can additionally specify ``j``. GPAW SOC projected bands
are not supported. Different engines use different projectors, so equal
numerical weights are not guaranteed. See :doc:`../dftsolve_keywords` for
selection fields and :doc:`../result_tables` for exported projected weights.

Results
-------

.. note::

   This example is a qualitative demonstration. For reliable quantitative
   results, optimize the structure where appropriate and converge the
   numerical settings.

Results are in ``Fe-QE-spin-smoke-results/``. Compare Up and Down bands and
DOS to see the spin asymmetry. The downward DOS curve is a plotting convention.
The larger projected-band markers indicate greater Fe orbital weight.
The initial 2.2 Bohr magneton moment is a starting guess; read the final
magnetization from the SCF log. CUBE files contain the charge and spin densities.

.. figure:: ../_static/examples/tutorial-fe-qe-dos.png
   :alt: Iron: spin, projected bands and density (QE) recorded result.
   :width: 100%

   Recorded example output.

.. figure:: ../_static/examples/tutorial-fe-qe-projected-up.png
   :alt: Iron: spin, projected bands and density (QE) recorded result.
   :width: 100%

   Recorded example output.

:doc:`Detailed recorded results <../validation/fe-qe-spin>`.

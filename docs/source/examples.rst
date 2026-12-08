Examples
========

Properties of a nitrogen and oxygen mixture
-------------------------------------------

Use 0.8 mol of nitrogen and 0.2 mol of oxygen at 300 K and 1 bar. Doubling
both amounts doubles the total heat capacity in kJ/K. The molar mass in
g/mol stays the same.

.. code-block:: python

   import HGSpy as hgs

   species = ['N2', 'O2']
   mm, cp = hgs.prop(species, [0.8, 0.2], 300., 1., 'Mm', 'Cp')

Equilibrium at fixed temperature and pressure
---------------------------------------------

Start with one mole of carbon dioxide. Include carbon monoxide and oxygen
as possible products. Each has zero initial moles. The solver conserves
carbon and oxygen while minimising total Gibbs energy at 2500 K and 1 bar.

.. code-block:: python

   species, n, g_min = hgs.eq(['CO2', 'CO', 'O2'], [1., 0., 0.], 2500., 1.)

Worked examples
---------------

* :download:`Ex01_properties.py <../../Examples/Ex01_properties.py>`
* :download:`Ex04_eq_CO2.py <../../Examples/Ex04_eq_CO2.py>`
* :download:`Ex06_adiabatic_flame_T.py <../../Examples/Ex06_adiabatic_flame_T.py>`
* :download:`Ex14_Nozzle_expansion.py <../../Examples/Ex14_Nozzle_expansion.py>`

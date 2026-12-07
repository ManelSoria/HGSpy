API reference
=============

Species and mixtures
--------------------

.. _pair-id:

.. autofunction:: HGSpy.id

.. autofunction:: HGSpy.elements

.. _pair-find:

.. autofunction:: HGSpy.find

.. _pair-print_info:

.. autofunction:: HGSpy.print_info

.. _pair-add_mixture:

.. autofunction:: HGSpy.add_mixture

.. _pair-subt_mixture:

.. autofunction:: HGSpy.subt_mixture

.. _pair-rebuild:

.. autofunction:: HGSpy.rebuild

Thermodynamic properties
------------------------

.. _pair-single:

.. autofunction:: HGSpy.single

.. _pair-prop:

.. autofunction:: HGSpy.prop

.. autofunction:: HGSpy.cp

.. autofunction:: HGSpy.cv

.. autofunction:: HGSpy.h

.. autofunction:: HGSpy.s

.. autofunction:: HGSpy.g

Equilibrium and expansion
-------------------------

.. _pair-eq:

.. autofunction:: HGSpy.eq

.. _pair-tp:

.. autofunction:: HGSpy.Tp

.. _pair-isentropic:

.. autofunction:: HGSpy.isentropic

.. _pair-nozzle:

.. autofunction:: HGSpy.nozzle

Species database
----------------

.. autoclass:: HGSpy.HGSData
   :members:

.. autofunction:: HGSpy.data.download

Options and timing
------------------

.. autofunction:: HGSpy.set_options

.. autofunction:: HGSpy.get_options

.. autofunction:: HGSpy.cr_start

.. autofunction:: HGSpy.cr_stop

.. autofunction:: HGSpy.cr_info

.. autofunction:: HGSpy.cr_reset

Solver functions
----------------

.. autofunction:: HGSpy.eqcond

.. autofunction:: HGSpy.secant

.. autofunction:: HGSpy.hgs_eq.parameters_min

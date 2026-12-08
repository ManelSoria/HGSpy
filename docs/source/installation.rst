Installation
============

For a released version, install the package with pip. The project lists
Python 3.8 through 3.11 and depends on NumPy, SciPy and Matplotlib.

.. code-block:: console

   $ python -m pip install HGSpy

For a source checkout, run the following from the repository root.

.. code-block:: console

   $ python -m pip install -e .

.. code-block:: python

   import HGSpy as hgs
   cp = hgs.single('O2', 'cp', 300., 1.)

The result is the molar heat capacity of oxygen in kJ/(mol K). The species
database is included in the repository.

Build the manual
----------------

From the repository root, use Python 3.11 and run

.. code-block:: console

   $ python -m pip install -e .
   $ python -m pip install -r requirements_docs.txt
   $ python -m sphinx -W -b html docs/source docs/_build/html


Publish the manual
------------------

Pull requests build the HTML with warnings treated as errors. After a push
to ``master``, the Documentation workflow publishes the built site to the root of
``gh-pages``. In the repository's Pages settings, select **Deploy from a
branch**, then **gh-pages** and **/ (root)**. The workflow needs permission
to write repository contents.

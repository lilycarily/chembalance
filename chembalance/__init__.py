"""ChemBalance: exact balancing of chemical equations and stoichiometry.

The public API is small on purpose:

* :func:`chembalance.balancer.balance_equation` balances an equation string.
* :mod:`chembalance.parser` turns formulas and equations into data objects.
* :mod:`chembalance.stoich` computes limiting reagent, yield and percent yield.
"""

__version__ = "0.1.0"

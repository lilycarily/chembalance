"""Size limits that keep every run fast and bounded on hostile input.

Anything above a limit is rejected with :class:`InputTooLargeError` before
any expensive work starts, so the program fails fast instead of hanging.
"""

#: Maximum length of an equation string, in characters.
MAX_EQUATION_LENGTH = 1000
#: Maximum number of species (terms) on each side of the arrow.
MAX_SPECIES_PER_SIDE = 20
#: Maximum length of one species (formula plus charge), in characters.
MAX_FORMULA_LENGTH = 200
#: Maximum number of digits in any subscript, multiplier or coefficient.
MAX_NUMBER_DIGITS = 4
#: Maximum value of a subscript or hydrate multiplier.
MAX_SUBSCRIPT = 9999
#: Maximum nesting depth of ``()`` and ``[]`` groups.
MAX_NESTING_DEPTH = 20
#: Maximum number of hydrate parts separated by ``·`` or ``*``.
MAX_HYDRATE_PARTS = 10

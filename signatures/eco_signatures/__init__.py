"""Signature analysis of the ECO response library (stage 3) and the signature atlas (stage 4).

The package reads the version-1 response library read-only through :mod:`eco_signatures.adapter`,
measures signatures with explicit numerical evidence, and assembles the atlas.  It never writes into
``baseline/`` or ``response-library/`` (see :mod:`eco_signatures.paths`).
"""

__version__ = "0.1.0"

# Every labelling threshold lives in eco_signatures.rules.  Changing any of them must change this
# string, which is written into every output, so that no label can change silently.
RULES_VERSION = "signature-rules/1"

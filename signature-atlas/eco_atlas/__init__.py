"""The signature atlas (stage 4): traceable claims, the per-entry summary and the figures, built from the stage-3
signature measurements (``eco_signatures``, ``signatures/results``).

The atlas measures nothing itself: every number it states is read from the stage-3 results, which it accepts only
when they come from the current analysis code, rules and library and every raw input they record still re-hashes to
its recorded SHA-256 (``atlas.staleness_report``).  Both stages share one release version and one rule set
(``eco_signatures.__version__``, ``eco_signatures.RULES_VERSION``).  It writes only its own outputs in
``signature-atlas/`` (see :mod:`eco_atlas.paths`).
"""
from eco_signatures import RULES_VERSION, __version__

__all__ = ["RULES_VERSION", "__version__"]

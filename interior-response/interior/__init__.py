"""Response of the interior of a compact object at its surface, and what the wave of an encounter needs to know of it.  G = c = 1, mass of the object 1."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.append(str(HERE.parent/"close-encounter"))                         # read only: waves of the hole, orbits, gravastars

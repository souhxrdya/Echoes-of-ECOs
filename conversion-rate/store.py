"""Results of this folder as readable files, and the number of worker processes.  Every script imports this module before numpy: one thread per process in the linear algebra.
It also makes the finished folder hidden-structure/ available for import; nothing there is changed."""
import json
import os
import sys
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(name, "1")

HERE = Path(__file__).resolve().parent
WORKERS = int(os.environ.get("WORKERS", 3))
sys.path.append(str(HERE.parent/"hidden-structure"))


def plain(x):
    if isinstance(x, complex):
        return [x.real, x.imag]
    if hasattr(x, "tolist"):
        return x.tolist()
    raise TypeError(f"cannot store {type(x)}")


def save(name, data):
    """One entry of a long list per line."""
    one = lambda v: json.dumps(v, default=plain)                             # noqa: E731
    if isinstance(data, list):
        text = "[\n " + ",\n ".join(map(one, data)) + "\n]"
    else:
        text = "{\n" + ",\n".join(f' "{k}": ' + ("[\n  " + ",\n  ".join(map(one, v)) + "\n ]" if isinstance(v, list) and v and isinstance(v[0], (dict, list)) else one(v)) for k, v in data.items()) + "\n}"
    (HERE/"results").mkdir(exist_ok=True)
    (HERE/"results"/f"{name}.json").write_text(text + "\n", encoding="utf-8", newline="\n")


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text(encoding="utf-8"))

import json
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore", category=RuntimeWarning)


@pytest.fixture(scope="session")
def e0():
    """The 14 accepted E0 entries through the checked stage-3 adapter (the library is part of the repository; the
    library's own audit is not repeated here)."""
    from eco_distinguish import inputs
    return inputs.load_e0(run_library_audit=False)


@pytest.fixture(scope="session")
def results():
    from eco_distinguish import study
    if not study.RESULTS_FILE.exists():
        pytest.skip("no stored results file")
    return json.loads(study.RESULTS_FILE.read_text(encoding="utf8"))


@pytest.fixture(scope="session")
def signatures():
    from eco_distinguish import study
    return json.loads(study.SIGNATURES_JSON.read_text(encoding="utf8"))


@pytest.fixture(scope="session")
def grid():
    from eco_distinguish import conventions as C
    return np.arange(C.N_SAMPLES) * C.DT


def packet(t, t0, width, omega, phase=0.0, amp=1.0):
    """A smooth Gaussian-modulated sinusoid (exact, analytic)."""
    return amp * np.exp(-0.5 * ((t - t0) / width) ** 2) * np.cos(omega * (t - t0) + phase)

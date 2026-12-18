"""Optional artifact-only review: enforce the author's no-PDE rerun instruction.

Enable with FECD_ARCHIVE_ONLY=1. Historical solver tests remain intact and are
reported as skipped at their numerical entry point; archived-result assertions
run independently. This mode does not claim a fresh solver validation.
"""
import os

import pytest


def pytest_configure(config):
    if os.environ.get('FECD_ARCHIVE_ONLY') != '1':
        return
    import scipy.integrate

    def no_new_simulation(*args, **kwargs):
        pytest.skip('Phase 4R3 archive-only review: new PDE/BVP execution forbidden')

    scipy.integrate.solve_ivp = no_new_simulation
    scipy.integrate.solve_bvp = no_new_simulation
    # Block the transient orchestration before opening any mutable PDE caches.
    import cornea_model.mechanisms as mechanisms
    import cornea_model.identifiability as identifiability
    import cornea_model.phase1_audit as phase1

    for module, names in [(mechanisms, ['periodic', 'equilibrium', 'treatment']),
                          (identifiability, ['fisher']),
                          (phase1, ['verification', 'circadian'])]:
        for name in names:
            setattr(module, name, no_new_simulation)

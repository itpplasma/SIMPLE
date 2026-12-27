"""The names of the versions before v2.1 in pysimple, which end with v3.0."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

pysimple = pytest.importorskip("pysimple")

SETTINGS = dict(ntestpart=4, trace_time=1e-5, multharm=3, deterministic=True)


def loss_state(vmec_file, **settings):
    pysimple.init(vmec_file, **SETTINGS, **settings)
    return pysimple.trace_parallel(pysimple.sample())["final_positions"]


def test_old_and_new_names_trace_the_same_orbits(vmec_file):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        new = loss_state(vmec_file, integ_coords="boozer", integrator="rk4", start="volume",
                         steps_per_turn=64, n_output_times=5, skip_passing_below=-1e10,
                         particle_mass=3)
    with pytest.warns(FutureWarning, match="steps_per_turn = 64") as caught:
        old = loss_state(vmec_file, integ_coords=2, integmode=23, startmode=5, npoiper2=64,
                         ntimstep=5, contr_pp=-1e10, n_d=3)
    assert not any("b'" in str(w.message) or 'b"' in str(w.message) for w in caught)
    assert {w.filename for w in caught} == {__file__}
    np.testing.assert_array_equal(new, old)
    other = loss_state(vmec_file, integ_coords="boozer", integrator="midpoint",
                       start="volume", steps_per_turn=64, n_output_times=5,
                       skip_passing_below=-1e10, particle_mass=3)
    assert not np.array_equal(new, other)


def test_params_have_both_names(vmec_file):
    pysimple.init(vmec_file, **SETTINGS, integ_coords="boozer", steps_per_turn=48)
    assert pysimple.params.steps_per_turn == 48
    with pytest.warns(FutureWarning, match="params.steps_per_turn"):
        assert pysimple.params.npoiper2 == 48
    pysimple.params.n_output_times = 7
    with pytest.warns(FutureWarning):
        assert pysimple.params.ntimstep == 7


def test_integrator_as_name_and_number(vmec_file):
    pysimple.init(vmec_file, **SETTINGS, integ_coords="boozer", steps_per_turn=64,
                  skip_passing_below=-1e10)
    start = pysimple.sample()
    names = {name: pysimple.trace_parallel(start, integrator=name)["final_positions"]
             for name in ("midpoint", "gauss2", "vern7")}
    number = pysimple.trace_parallel(start, integrator=pysimple.MIDPOINT)
    np.testing.assert_array_equal(names["midpoint"], number["final_positions"])
    assert not np.array_equal(names["midpoint"], names["gauss2"])
    assert not np.array_equal(names["gauss2"], names["vern7"])
    with pytest.raises(ValueError, match="midpoint"):
        pysimple.trace_parallel(start, integrator="midpiont")

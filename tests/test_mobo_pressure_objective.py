"""Pareto search extensions: compressor-split range, pure fluids and a maximum-pressure objective."""

import itertools

import numpy as np
import pytest

from rhp_frontier_stability import assess, frontier
from rhp_local_pareto_search import choose_anchors, front_indices, hypervolume
from rhp_mobo_search import ParetoBOSearch
from HeatPumpLab.cycles.RecuperativeHeatPump.optimisation._types import COMP2_POWER_FRAC_BOUNDS

LIFT = 123.33333333333333


def dominated_free(values):
    """Brute-force nondominated set of positive rows (maximisation), for checking front_indices."""
    y = np.asarray(values, dtype=float)
    keep = []
    for i, row in enumerate(y):
        if not (np.isfinite(row).all() and (row > 0).all()):
            continue
        if not any((y[j] >= row).all() and (y[j] > row).any() for j in range(len(y)) if j != i):
            keep.append(i)
    return sorted(keep)


def test_default_split_bounds_are_unchanged():
    search = ParetoBOSearch(LIFT)
    assert search.split_bounds == COMP2_POWER_FRAC_BOUNDS
    assert search.objectives == 2
    assert search.decode([0., 0., 0., .5])[2] == pytest.approx(COMP2_POWER_FRAC_BOUNDS[0])


def test_split_bounds_map_the_unit_interval():
    search = ParetoBOSearch(LIFT, split_bounds=(.3, .7))
    assert search.decode([0., 0., 0., .5])[2] == pytest.approx(.3)
    assert search.decode([0., 0., 1., .5])[2] == pytest.approx(.7)
    x = [10., 20., .62, .25, .75]
    assert np.allclose(search.decode(search.encode(x)), x)
    for bad in ((.7, .3), (-.1, .5), (.2, 1.2)):
        with pytest.raises(ValueError, match='split_bounds'):
            ParetoBOSearch(LIFT, split_bounds=bad)


def test_pure_fluid_search_has_lifts_and_split_only():
    search = ParetoBOSearch(LIFT, components=1, split_bounds=(.3, .7))
    assert search.dimension == 3 and len(search.comp) == 0
    assert len(search._admissible(search.initial)) == len(search.initial) == 32
    x = search.ask()
    assert len(x) == 4 and x[3] == 1.
    assert .3 <= x[2] <= .7 and x[0]+x[1] <= LIFT+1e-9
    search.tell(x, 2.5, 1.8, True, pmax=None)
    assert search.y[-1] == [2.5, 1.8]
    with pytest.raises(ValueError, match='pure fluid'):
        ParetoBOSearch(LIFT, components=1, min_fraction=.01)


def test_pressure_objective_is_stored_against_the_reference():
    search = ParetoBOSearch(LIFT, pmax_reference=8.)
    assert search.objectives == 3
    search.tell([0., 0., .5, .5, .5], 2.6, 1.5, True, pmax=3.)
    search.tell([10., 0., .5, .5, .5], 2.6, 1.5, True, pmax=9.)        # above the reference: kept, negative
    search.tell([20., 0., .5, .5, .5], 2.6, 1.5, True)                 # no pressure: not usable
    search.tell([30., 0., .5, .5, .5], 2.6, 1.5, False, pmax=3.)
    assert search.y == [[2.6, 1.5, 5.], [2.6, 1.5, -1.], [0., 0., 0.], [0., 0., 0.]]
    assert search.success == [True, True, False, False]


def test_two_objective_front_is_unchanged():
    rng = np.random.default_rng(1)
    y = rng.random((300, 2))
    y[::17] = 0.
    assert sorted(front_indices(y)) == dominated_free(y)


@pytest.mark.parametrize('seed', range(3))
def test_three_objective_front_matches_brute_force(seed):
    rng = np.random.default_rng(seed)
    y = rng.random((250, 3))
    y[::13, 2] = -.5                    # above the pressure reference
    y[5] = y[6]                         # exact duplicates stay together
    assert sorted(front_indices(y)) == dominated_free(y)


def test_three_objective_hypervolume():
    assert hypervolume([[2., 3., 4.]]) == pytest.approx(24.)
    # Two boxes overlapping in [0,1]x[0,1]x[0,2]: 2*1*2 + 1*2*2 - 1*1*2.
    assert hypervolume([[2., 1., 2.], [1., 2., 2.]]) == pytest.approx(6.)
    # A dominated point and one below the reference change nothing.
    assert hypervolume([[2., 1., 2.], [1., 2., 2.], [1., 1., 1.], [5., 5., -1.]]) == pytest.approx(6.)
    rng = np.random.default_rng(4)
    y = rng.random((40, 3))
    samples = rng.random((200_000, 3))
    covered = (samples[:, None, :] <= y[None, :, :]).all(-1).any(-1).mean()
    assert hypervolume(y) == pytest.approx(covered, abs=5e-3)


def records_from(points):
    return [dict(x=[0., 0., .5, w, 1.-w], success=True, COP=c, VHC_MJ_per_m3=v, Pmax_MPa=p, T_air_tar=150.)
            for w, c, v, p in points]


def test_frontier_and_assess_with_pressure():
    records = records_from([(.5, 2.0, 1.0, 2.0), (.5, 2.5, 1.0, 3.5), (.5, 2.4, 0.9, 3.6),
                            (.5, 3.0, 1.2, 9.0), (.5, 1.5, 2.0, 5.0)])
    front = frontier(records, pmax_reference=8.)
    assert [r['evaluation'] for r in front] == [2, 1, 5]          # by VHC then COP; 3 dominated; 4 above 8 MPa
    snapshot = assess(records, pmax_reference=8., pressure_caps=(2.5, 4.))
    assert snapshot['reference_point'] == [0., 0., 0.]
    assert len(snapshot['cop_at_vhc_thresholds']) == 3*101
    no_cap, cap25, cap40 = (snapshot['cop_at_vhc_thresholds'][k*101] for k in range(3))
    assert (no_cap, cap25, cap40) == (2.5, 2.0, 2.5)
    assert snapshot['hypervolume'] == pytest.approx(hypervolume([[2., 1., 6.], [2.5, 1., 4.5], [1.5, 2., 3.]]))
    # Without the pressure objective the old two-objective result is unchanged.
    assert [r['evaluation'] for r in frontier(records)] == [4, 5]


def test_anchors_for_pure_and_three_objective_searches():
    rng = np.random.default_rng(2)
    pure = [dict(x=[float(a), float(b), .5, 1.], success=True, COP=float(c), VHC_MJ_per_m3=float(v),
                 Pmax_MPa=float(p)) for a, b, c, v, p in
            zip(rng.choice([0., 20.], 60), rng.choice([0., 30.], 60), rng.random(60)+2, rng.random(60)+1,
                rng.random(60)*6+1)]
    chosen = choose_anchors(pure, pmax_reference=8.)
    assert len(chosen) == 6 and len(set(chosen)) == 6
    values = np.asarray([[r['COP'], r['VHC_MJ_per_m3'], 8.-r['Pmax_MPa']] for r in pure])
    front = set(front_indices(values))
    # The lowest-pressure front point is an anchor.
    assert max(front, key=lambda i: values[i, 2]) in chosen


def synthetic(x):
    """Smooth stand-in for the cycle: COP falls with VHC, pressure rises with the first fraction."""
    r1, r2, split, w = x[0]/100, x[1]/100, x[2], x[3]
    vhc = 1.+r1+.5*w
    cop = 3.-.8*r1+.4*r2-(split-.5)**2+.3*w*(1-w)
    pmax = 2.+4.*w+r2
    return cop, vhc, pmax


def test_three_objective_search_proposes_inside_the_domain():
    search = ParetoBOSearch(LIFT, seed=7, split_bounds=(.3, .7), pmax_reference=8.)
    for _ in range(len(search.initial)+3):
        x = search.ask()
        assert .3 <= x[2] <= .7 and x[0]+x[1] <= LIFT+1e-9 and 0 <= x[3] <= 1
        cop, vhc, pmax = synthetic(x)
        search.tell(x, cop, vhc, True, pmax=pmax)
    assert not any(d['stage'] == 'acquisition fallback' for d in search.diagnostics)
    assert np.asarray(search.y).shape == (len(search.initial)+3, 3)


def test_existing_tell_calls_still_work():
    """Callers that pass four positional values and margins are unaffected."""
    search = ParetoBOSearch(LIFT)
    search.tell([0., 0., .5, .5, .5], 2.4, 3., True, None)
    assert search.y == [[2.4, 3.]]


def test_combinations_of_options_construct():
    for components, split, pref in itertools.product((1, 2, 3), (None, (.3, .7)), (None, 8.)):
        search = ParetoBOSearch(LIFT, components=components, split_bounds=split, pmax_reference=pref)
        assert search.objectives == (2 if pref is None else 3)
        assert len(search._admissible(search.initial)) == len(search.initial)

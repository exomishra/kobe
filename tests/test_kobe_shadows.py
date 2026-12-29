"""
Standalone checks for KOBE-Shadows. Run with plain python from the repository root:

    python tests/test_kobe_shadows.py

1. grazing_transits=False must give the full-transit probability (R* - Rp)/a,
   grazing_transits=True the probability including grazing transits (R* + Rp)/a.
2. Different systems must be observed from different (independent) observer
   directions, and the CDPP values drawn for them must differ; a run seeded once
   with np.random.seed must be reproducible.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))

import numpy as np
import pandas as pd
from astropy import constants as astropy_constants

import kobe
from kobe_columns import (col_system, col_planet, col_planetmultiplicity, col_r_star, col_r_planet,
                          col_sma, col_ecc, col_inc, col_long_node, col_long_peri)


def make_population(nsystem, r_planet, sma):
    """nsystem identical single-planet systems (circular, i = 0) around a 1 R_sun star."""
    return pd.DataFrame({col_system: np.arange(nsystem) + 1,
                         col_planet: np.ones(nsystem, dtype=int),
                         col_planetmultiplicity: np.ones(nsystem, dtype=int),
                         col_r_star: np.ones(nsystem),
                         col_r_planet: r_planet * np.ones(nsystem),
                         col_sma: sma * np.ones(nsystem),
                         col_ecc: np.zeros(nsystem),
                         col_inc: np.zeros(nsystem),
                         col_long_node: np.zeros(nsystem),
                         col_long_peri: np.zeros(nsystem)})


def test_grazing_flag():
    r_planet = astropy_constants.R_jup.value / astropy_constants.R_earth.value  # 1 R_J in R_earth
    sma = 0.1  # au
    df = make_population(1, r_planet, sma)
    r_star = astropy_constants.R_sun.value
    rp = r_planet * astropy_constants.R_earth.value
    a = sma * astropy_constants.au.value
    npoints = 1e6
    for grazing, expected in [(False, (r_star - rp) / a), (True, (r_star + rp) / a)]:
        df_shadow, _ = kobe.calculate_shadows(df_input=df, system_id=1, npoints=npoints, seed=1,
                                              print_probability=False, grazing_transits=grazing)
        prob = df_shadow['planet 1'].mean()
        print('grazing_transits=%s: transit probability %.5f, expected %.5f' % (grazing, prob, expected))
        assert abs(prob - expected) < 1e-3, 'wrong transit probability for grazing_transits=%s' % grazing


def test_independent_views():
    nsystem, nviews = 3, 500
    df = make_population(nsystem, 2.0, 0.05)
    cdpp = np.linspace(20., 500., 1000)
    kobe.simulate_nstars = nsystem * nviews
    kobe.print_details = False
    kobe.print_fine_details = False
    kobe.break_after_system = None

    np.random.seed(42)
    theta = [kobe.calculate_shadows(df_input=df, system_id=i + 1, npoints=nviews,
                                    print_probability=False)[0]['theta'].to_numpy() for i in range(nsystem)]
    print('first observer azimuth per system:', [round(t[0], 4) for t in theta])
    assert not np.allclose(theta[0], theta[1]), 'systems 1 and 2 are observed from the same directions'
    assert not np.allclose(theta[1], theta[2]), 'systems 2 and 3 are observed from the same directions'

    results = []
    for _ in range(2):
        np.random.seed(42)
        out, _ = kobe.kobe_shadows(df_input=df, cdpp=cdpp)
        results.append(out)
    out = results[0]
    first = out.groupby(col_system).head(3)
    incl = first.groupby(col_system)['kobe_inclination'].apply(list)
    noise = first.groupby(col_system)['kobe_cdpp [ppm]'].apply(list)
    print('first 3 transiting views, observer inclination per system:', incl.apply(lambda x: np.round(x, 4).tolist()).to_dict())
    print('first 3 transiting views, CDPP per system:', noise.apply(lambda x: np.round(np.array(x) * 1e6, 1).tolist()).to_dict())
    assert not np.allclose(incl.iloc[0], incl.iloc[1]), 'identical observer inclinations in two systems'
    assert not np.allclose(noise.iloc[0], noise.iloc[1]), 'identical CDPP sequence in two systems'
    pd.testing.assert_frame_equal(results[0], results[1])  # reproducible with a single seed


if __name__ == '__main__':
    failed = 0
    for test in [test_grazing_flag, test_independent_views]:
        try:
            test()
            print('PASS', test.__name__)
        except AssertionError as err:
            failed += 1
            print('FAIL', test.__name__, '-', err)
    sys.exit(1 if failed else 0)

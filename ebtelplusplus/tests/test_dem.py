"""
Tests related to different DEM options.
"""
import astropy.units as u
import numpy as np
import pytest

import ebtelplusplus

from ebtelplusplus.models import DemModel, HeatingModel, TriangularHeatingEvent


@pytest.mark.parametrize('use_new_tr_method', [True, False])
@pytest.mark.parametrize('use_c1_tr_correction', [True, False])
def test_dem_options(use_new_tr_method, use_c1_tr_correction):
    dem = DemModel(
        calculate_dem=True,
        use_new_tr_method=use_new_tr_method,
        use_c1_tr_correction=use_c1_tr_correction,
        temperature_bins=401,
        temperature_min=10**4.5*u.K,
        temperature_max=10**8.5*u.K,
    )
    heating = HeatingModel(
        background=1e-6*u.Unit('erg cm-3 s-1'),
        events=[TriangularHeatingEvent(0.0*u.s, 200*u.s, 0.1*u.Unit('erg cm-3 s-1'))]
    )
    results = ebtelplusplus.run(5e3*u.s, 40*u.Mm, heating=heating, dem=dem)

    expected_shape = (results.time.size, dem.temperature_bins)
    assert results.dem_tr.shape == expected_shape
    assert results.dem_corona.shape == expected_shape
    assert np.any(results.dem_tr.value != 0)
    assert np.any(results.dem_corona.value != 0)

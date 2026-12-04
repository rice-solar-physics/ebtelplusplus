"""
Compare output of EBTEL IDL and ebtel++
"""
import astropy.units as u
import pytest

import ebtelplusplus

from ebtelplusplus.models import (
    HeatingModel,
    PhysicsModel,
    SolverModel,
    TriangularHeatingEvent,
)

from .helpers import plot_comparison, read_idl_test_data

# Tolerated error between IDL and C++ results
RTOL = 0.01


@pytest.fixture(params=[
    pytest.param((1, 1, 1, 0), marks=pytest.mark.xfail),
    pytest.param((3, 1, 1, 0.15), marks=pytest.mark.xfail),
    pytest.param((3, 2, 1, 0.15), marks=pytest.mark.xfail),
    pytest.param((1, 1, 1, 0.15), marks=pytest.mark.xfail),
])
def physics_model(request):
    A_c, A_0, A_tr, loop_length_ratio_tr_total = request.param
    return PhysicsModel(
        force_single_fluid=True,
        loop_length_ratio_tr_total=loop_length_ratio_tr_total,
        area_ratio_tr_corona=A_tr/A_c,
        area_ratio_0_corona=A_0/A_c,
    )


@pytest.fixture()
def solver_model():
    return SolverModel(
        tau=0.5*u.s,
        use_adaptive_solver=False,
    )


@pytest.fixture()
def heating_model():
    return HeatingModel(
        background=1e-6*u.erg/(u.cm**3*u.s),
        partition=0.5,
        events=[TriangularHeatingEvent(0.0*u.s, 200*u.s, 0.1*u.Unit('erg cm-3 s-1'))]
    )


@pytest.fixture()
def idl_env(ebtel_idl_path, idl_executable):
    if ebtel_idl_path is None or idl_executable is None:
        return None
    try:
        import hissw
    except ImportError:
        return None
    else:
        return hissw.Environment(
            idl_home=idl_executable,
            extra_paths=[ebtel_idl_path],
            idl_only=True,
        )


def test_compare_idl(physics_model,
                     solver_model,
                     heating_model,
                     idl_env,
                     plot_idl_comparisons):
    total_time = 5e3 * u.s
    loop_length = 40 * u.Mm
    r_cpp = ebtelplusplus.run(total_time,
                              loop_length,
                              heating=heating_model,
                              physics=physics_model,
                              solver=solver_model)

    data_filename = (
        f'idl_A_tr_c={physics_model.area_ratio_tr_corona:.2f}_'
        f'A_0_c={physics_model.area_ratio_0_corona:.2f}_'
        f'l_tr_total={physics_model.loop_length_ratio_tr_total:.2f}.txt'
    )
    r_idl = read_idl_test_data(data_filename, idl_env, r_cpp.inputs)
    if plot_idl_comparisons:
        plot_comparison(r_cpp, r_idl)
    assert u.allclose(r_cpp.electron_temperature, r_idl['temperature'], rtol=RTOL)
    assert u.allclose(r_cpp.ion_temperature, r_idl['temperature'], rtol=RTOL)
    assert u.allclose(r_cpp.density, r_idl['density'], rtol=RTOL)
    assert u.allclose(r_cpp.total_pressure, r_idl['pressure'], rtol=RTOL)
    assert u.allclose(r_cpp.velocity, r_idl['velocity'], rtol=RTOL)
    assert u.allclose(r_cpp.tr_corona_radiative_loss_ratio, r_idl['c_1_ratio'], rtol=RTOL)

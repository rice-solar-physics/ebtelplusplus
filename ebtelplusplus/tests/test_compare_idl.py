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
RTOL = 0.05


@pytest.fixture(scope="module", params=[
    (1, 1, 1, 0),
    (3, 1, 1, 0.15),
    (3, 2, 1, 0.15),
    (1, 1, 1, 0.15),
])
def physics_model(request):
    A_c, A_0, A_tr, loop_length_ratio_tr_total = request.param
    return PhysicsModel(
        force_single_fluid=True,
        loop_length_ratio_tr_total=loop_length_ratio_tr_total,
        area_ratio_tr_corona=A_tr/A_c,
        area_ratio_0_corona=A_0/A_c,
    )


@pytest.fixture(scope="module")
def solver_model():
    return SolverModel(
        tau=0.1*u.s,
        use_adaptive_solver=False,
    )


@pytest.fixture(scope="module")
def heating_model():
    return HeatingModel(
        background=1e-6*u.erg/(u.cm**3*u.s),
        partition=0.5,
        events=[TriangularHeatingEvent(0.0*u.s, 200*u.s, 0.1*u.Unit('erg cm-3 s-1'))]
    )


@pytest.fixture(scope="module")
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


@pytest.fixture(scope="module")
def cpp_result(physics_model,
               solver_model,
               heating_model):
    total_time = 5e3 * u.s
    loop_length = 40 * u.Mm
    return ebtelplusplus.run(total_time,
                             loop_length,
                             heating=heating_model,
                             physics=physics_model,
                             solver=solver_model)


@pytest.fixture(scope="module")
def idl_result(cpp_result, idl_env):
    data_filename = (
        f"idl_A_tr_c={cpp_result.inputs['area_ratio_tr_corona']:.2f}_"
        f"A_0_c={cpp_result.inputs['area_ratio_0_corona']:.2f}_"
        f"l_tr_total={cpp_result.inputs['loop_length_ratio_tr_total']:.2f}.txt"
    )
    return read_idl_test_data(data_filename, idl_env, cpp_result)


@pytest.mark.parametrize(('cpp_name', 'idl_name'), [
    ('electron_temperature', 'temperature'),
    ('ion_temperature', 'temperature'),
    ('density', 'density'),
    ('total_pressure', 'pressure'),
    pytest.param('velocity', 'velocity', marks=pytest.mark.xfail),
    ('tr_corona_radiative_loss_ratio', 'c_1_ratio'),
])
def test_compare_idl_quantities(cpp_result, idl_result, idl_name, cpp_name):
    assert u.allclose(getattr(cpp_result, cpp_name), idl_result[idl_name], rtol=RTOL)


def test_compare_idl_plot(cpp_result, idl_result, plot_idl_comparisons):
    # This is a separate test because they are named differently and also to enable a
    # single plot comparison.
    if plot_idl_comparisons:
        plot_comparison(cpp_result, idl_result)
    else:
        pytest.skip()

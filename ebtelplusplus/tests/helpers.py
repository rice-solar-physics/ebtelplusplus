"""
Helper functions for tests
"""
import astropy.units as u
import numpy as np
import pathlib

from astropy.utils.data import get_pkg_data_path

# For mapping units to HYDRAD and IDL results
_UNITS_MAPPING = {
    'time': 's',
    'temperature': 'K',
    'electron_temperature': 'K',
    'ion_temperature': 'K',
    'density': 'cm-3',
    'pressure': 'dyne cm-2',
    'electron_pressure': 'dyne cm-2',
    'ion_pressure': 'dyne cm-2',
    'velocity': 'cm s-1',
}


def generate_idl_test_data(idl_env, result, save_vars=None):
    # Import here to avoid making this a hard dependency for this whole
    # script.
    flags = []
    if not result.inputs['dem_use_new_tr_method']:
        flags += ['dem_old']
    if not result.inputs['use_flux_limiting']:
        flags += ['classical']
    # Set expansions keywords
    # NOTE: It is assumed that A_TR is always 1 here which we can do wlog
    keywords = {
        'a_tr': 1.0,
        'a_c': 1/result.inputs['area_ratio_tr_corona'],
        'a_0': result.inputs['area_ratio_0_corona']/result.inputs['area_ratio_tr_corona'],
        'l_fact': 1.0 - result.inputs['loop_length_ratio_tr_total'],
    }
    args = {
        'time': result.time,
        'loop_length': result.inputs['loop_length'],
        'heat': result.heat,
        'flags': flags,
        **keywords,
    }
    script = """time = {{ time | to_unit('s') | force_double_precision }}
heat = {{ heat | to_unit('erg cm-3 s-1') | force_double_precision }}
loop_length = {{ loop_length | force_double_precision }}
ebtel2,time,heat,loop_length,temperature,density,pressure,velocity,$
    ta,na,pa,c_1_ratio,$
    a_tr={{ a_tr | force_double_precision }},$
    a_c={{ a_c | force_double_precision }},$
    a_0={{ a_0 | force_double_precision }},$
    l_fact={{ l_fact | force_double_precision }}{% if flags %}, /{{ flags | join(', /') }}{% endif %}
    """
    return idl_env.run(script, args=args, save_vars=save_vars)


def read_test_data(data_filename, variables):
    """
    Read test data from text files in test data module

    Parameters
    ----------
    data_filename: `str` or path-like
        Name of file in ebtelplusplus.tests to read
    variables: `list`
        List of variable names to assign to the columns of the array

    Returns
    -------
    : `dict`
        Dictionary of `~astropy.units.Quantity` objects containing the resulting
        test data with units assigned.
    """
    data_dir = pathlib.Path(get_pkg_data_path('data', package='ebtelplusplus.tests'))
    data = np.loadtxt(data_dir / data_filename)
    return {v: u.Quantity(data[:, i], _UNITS_MAPPING.get(v, '')) for i, v in enumerate(variables)}


def read_idl_test_data(data_filename, idl_env, result):
    varnames = ['time', 'temperature', 'density', 'pressure', 'velocity', 'c_1_ratio']
    # Generate and save if it does not exist
    if idl_env is not None:
        data = generate_idl_test_data(idl_env, result, save_vars=varnames)
        data_array = np.zeros(data['time'].shape+(len(data),))
        for i, v in enumerate(varnames):
            data_array[:, i] = data[v]
        data_dir = pathlib.Path(get_pkg_data_path('data', package='ebtelplusplus.tests'))
        np.savetxt(data_dir / data_filename, data_array)
    # Load data into a dictionary
    return read_test_data(data_filename, varnames)


def read_hydrad_test_data(tau, heating):
    data_filename = f'hydrad_{heating}_tau{tau:.0f}.txt'
    variables = ['time', 'electron_temperature', 'ion_temperature', 'density']
    return read_test_data(data_filename, variables)


def plot_comparison(r_cpp, r_idl):
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(10,12),layout='constrained')
    ax = fig.add_subplot(511)
    ax.plot(r_cpp.time, r_cpp.electron_temperature, label='ebtel++')
    ax.plot(r_idl['time'], r_idl['temperature'], label='IDL')
    ax.set_xlabel('$t$ [s]')
    ax.set_ylabel('$T$ [K]')
    ax.legend()
    ax.label_outer()
    ax = fig.add_subplot(512,sharex=ax)
    ax.plot(r_cpp.time, r_cpp.density)
    ax.plot(r_idl['time'], r_idl['density'])
    ax.set_ylabel('$n$ [cm$^{-3}$]')
    ax.label_outer()
    ax = fig.add_subplot(513)
    ax.plot(r_cpp.time, r_cpp.tr_corona_radiative_loss_ratio)
    ax.plot(r_idl['time'], r_idl['c_1_ratio'])
    ax.set_ylabel(r'$c_1$')
    ax.label_outer()
    ax = fig.add_subplot(514)
    ax.plot(r_cpp.time, r_cpp.velocity)
    ax.plot(r_idl['time'], r_idl['velocity'])
    ax.set_ylabel(r'$v$')
    ax.label_outer()
    ax = fig.add_subplot(515, sharex=ax)
    with np.errstate(divide='ignore'):
        ax.plot(r_cpp.time, (r_cpp.electron_temperature-r_idl['temperature'])/r_idl['temperature'],
                label='$T$')
        ax.plot(r_cpp.time, (r_cpp.density-r_idl['density'])/r_idl['density'],
                label='$n$')
        ax.plot(r_cpp.time, (r_cpp.tr_corona_radiative_loss_ratio-r_idl['c_1_ratio'])/r_idl['c_1_ratio'],
                label='$c_1$')
        ax.plot(r_cpp.time, (r_cpp.velocity-r_idl['velocity'])/r_idl['velocity'],
                label='$v$')
    ax.axhline(y=0, color='k', ls='--')
    ax.axhline(y=0.01, color='k', ls=':')
    ax.axhline(y=-0.01, color='k', ls=':')
    ax.set_ylim(-.1, .1)
    ax.set_xlabel('$t$ [s]')
    ax.set_ylabel(r'$(q_\mathrm{C++} - q_\mathrm{IDL}) / q_\mathrm{IDL}$')
    ax.legend()
    plt.show()

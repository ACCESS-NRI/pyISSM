"""
Tests for pyissm.model.io.export_gridded_model:

- #19: 3D models are reduced to the 2D mesh before gridding (issmLayer: base / surface / depth_average / number).
- #22: output_interval aggregates transient output (state variables: last output in each interval;
  flux variables: step-weighted mean), with time_bounds written.
"""

import numpy as np
import pandas as pd
import pytest

netCDF4 = pytest.importorskip('netCDF4')

from pyissm.model import io, mesh
from pyissm.tools import wrappers


def _wrappers_installed():
    try:
        return bool(wrappers.check_wrappers_installed())
    except Exception:
        return False


requires_wrappers = pytest.mark.skipif(not _wrappers_installed(), reason = 'ISSM Python wrappers not installed')

NLAYERS = 4
COLUMNS = ['issmModelGroup', 'issmModelSubgroup', 'issmVariableName', 'issmVariableUnit',
           'outputVariableName', 'outputVariableLongName', 'outputVariableUnit']


def _map(rows, extra_columns = True):
    """Variable map with the same input/output units (no conversion)."""
    records = []
    for row in rows:
        group, subgroup, name, out_name = row[:4]
        record = dict(zip(COLUMNS, [group, subgroup, name, 'm', out_name, out_name, 'm']))
        if extra_columns:
            record['issmLayer'] = row[4] if len(row) > 4 else np.nan
            record['outputVariableType'] = row[5] if len(row) > 5 else 'ST'
        records.append(record)
    return pd.DataFrame(records)


def _base_model():
    from pyissm.model import Model
    md = mesh.square_mesh(Model(), 1.e5, 1.e5, 6, 6)
    nv, ne = md.mesh.numberofvertices, md.mesh.numberofelements
    md.geometry.thickness = 1000. * np.ones(nv)
    md.geometry.base = -500. * np.ones(nv)
    md.geometry.surface = md.geometry.base + md.geometry.thickness
    md.geometry.bed = -600. * np.ones(nv)
    md.mask.ice_levelset = -np.ones(nv)
    md.mask.ocean_levelset = np.ones(nv)
    md.materials.rheology_B = 1.e8 * np.ones(nv)
    md.materials.rheology_n = 3. * np.ones(ne)
    return md


def _add_results(md, times, vel_of_step, scalar_of_step):
    from pyissm.model.classes import results
    steps = []
    for i, t in enumerate(times):
        step = results.solutionstep()
        step.time = float(t)
        step.step = i + 1
        step.Vel = vel_of_step(i)
        step.IceVolume = float(scalar_of_step(i))
        step.TotalSmb = float(scalar_of_step(i))
        steps.append(step)
    md.results.TransientSolution = results.solution(steps)
    return md


def _grid():
    return np.meshgrid(np.linspace(1e4, 9e4, 9), np.linspace(1e4, 9e4, 7))


def _export(md, tmp_path, var_map, **kwargs):
    grid_x, grid_y = _grid()
    path = str(tmp_path / 'out.nc')
    io.export_gridded_model(md, path, grid_x, grid_y, variable_map = var_map, **kwargs)
    return netCDF4.Dataset(path)


@requires_wrappers
class TestExport2D:

    def test_static_and_transient(self, tmp_path):
        md = _base_model()
        nv = md.mesh.numberofvertices
        md = _add_results(md, [1., 2., 3.], lambda i: (i + 1.) * np.ones(nv), lambda i: 10. * (i + 1))
        var_map = _map([('geometry', np.nan, 'thickness', 'thk'),
                        ('results', 'TransientSolution', 'Vel', 'vel'),
                        ('results', 'TransientSolution', 'IceVolume', 'vol')], extra_columns = False)
        with _export(md, tmp_path, var_map) as ds:
            np.testing.assert_allclose(ds['time'][:], [1., 2., 3.])
            np.testing.assert_allclose(ds['thk'][:], 1000.)
            assert ds['vel'].shape == (3, 7, 9)
            for i in range(3):
                np.testing.assert_allclose(ds['vel'][i], i + 1.)
            np.testing.assert_allclose(ds['vol'][:], [10., 20., 30.])
            assert 'time_bounds' not in ds.variables


@requires_wrappers
class TestExport3D:

    @pytest.fixture
    def md3d(self):
        md = _base_model().extrude(NLAYERS, 1.)
        nv2d = md.mesh.numberofvertices2d
        # Vertex layer k (1 = base) has value k, times the step number
        layered = np.repeat(np.arange(1., NLAYERS + 1), nv2d)
        return _add_results(md, [1., 2.], lambda i: (i + 1.) * layered, lambda i: 5. * (i + 1))

    @pytest.mark.parametrize('layer, expected', [(np.nan, 1.), ('base', 1.), ('surface', float(NLAYERS)),
                                                 ('depth_average', (NLAYERS + 1) / 2.), (3, 3.), ('2', 2.)])
    def test_layer_choice(self, md3d, tmp_path, layer, expected):
        var_map = _map([('results', 'TransientSolution', 'Vel', 'vel', layer)])
        with _export(md3d, tmp_path, var_map) as ds:
            assert ds['vel'].shape == (2, 7, 9)
            np.testing.assert_allclose(ds['vel'][0], expected)
            np.testing.assert_allclose(ds['vel'][1], 2 * expected)

    def test_static_geometry_and_timeseries(self, md3d, tmp_path):
        var_map = _map([('geometry', np.nan, 'thickness', 'thk'),
                        ('results', 'TransientSolution', 'IceVolume', 'vol')], extra_columns = False)
        with _export(md3d, tmp_path, var_map) as ds:
            np.testing.assert_allclose(ds['thk'][:], 1000.)
            np.testing.assert_allclose(ds['vol'][:], [5., 10.])

    def test_bad_layer(self, md3d, tmp_path):
        with pytest.raises(ValueError, match = 'issmLayer'):
            _export(md3d, tmp_path, _map([('results', 'TransientSolution', 'Vel', 'vel', 'middle')]))
        with pytest.raises(ValueError, match = 'outside'):
            _export(md3d, tmp_path, _map([('results', 'TransientSolution', 'Vel', 'vel', NLAYERS + 1)]))
        assert not (tmp_path / 'out.nc').exists()  # removed after a failed export


@requires_wrappers
class TestExportOutputInterval:

    @pytest.fixture
    def md_quarterly(self):
        md = _base_model()
        nv = md.mesh.numberofvertices
        md.timestepping.start_time = 0.
        times = 0.25 * np.arange(1, 9)  # 0.25 ... 2.0 yr
        return _add_results(md, times, lambda i: (i + 1.) * np.ones(nv), lambda i: i + 1.)

    def test_yearly_state_and_flux(self, md_quarterly, tmp_path):
        var_map = _map([('results', 'TransientSolution', 'Vel', 'vel', np.nan, 'ST'),
                        ('results', 'TransientSolution', 'IceVolume', 'vol', np.nan, 'ST'),
                        ('results', 'TransientSolution', 'TotalSmb', 'smb', np.nan, 'FL')])
        with _export(md_quarterly, tmp_path, var_map, output_interval = 1.) as ds:
            np.testing.assert_allclose(ds['time'][:], [1., 2.])
            np.testing.assert_allclose(ds['time_bounds'][:], [[0., 1.], [1., 2.]])
            assert ds['time'].bounds == 'time_bounds'
            # State: last output of each year (steps 4 and 8)
            np.testing.assert_allclose(ds['vel'][0], 4.)
            np.testing.assert_allclose(ds['vel'][1], 8.)
            np.testing.assert_allclose(ds['vol'][:], [4., 8.])
            # Flux: mean over each year (equal steps): (1+2+3+4)/4, (5+6+7+8)/4
            np.testing.assert_allclose(ds['smb'][:], [2.5, 6.5])

    def test_flux_gridded_field(self, md_quarterly, tmp_path):
        var_map = _map([('results', 'TransientSolution', 'Vel', 'vel', np.nan, 'FL')])
        with _export(md_quarterly, tmp_path, var_map, output_interval = 2.) as ds:
            np.testing.assert_allclose(ds['time'][:], [2.])
            np.testing.assert_allclose(ds['vel'][0], 4.5)

    def test_default_keeps_model_times(self, md_quarterly, tmp_path):
        var_map = _map([('results', 'TransientSolution', 'IceVolume', 'vol')])
        with _export(md_quarterly, tmp_path, var_map) as ds:
            np.testing.assert_allclose(ds['time'][:], 0.25 * np.arange(1, 9))
            np.testing.assert_allclose(ds['vol'][:], np.arange(1., 9.))

    @pytest.mark.parametrize('interval', [0., -1., np.nan])
    def test_bad_interval(self, md_quarterly, tmp_path, interval):
        with pytest.raises(ValueError, match = 'output_interval'):
            _export(md_quarterly, tmp_path, _map([('results', 'TransientSolution', 'IceVolume', 'vol')]), output_interval = interval)


class TestTimeHelpers:

    def test_bins(self):
        t = np.array([0.5, 1., 1.0000000001 - 1e-10, 1.5, 3.])
        bins = io._time_bins(t, 1.)
        np.testing.assert_array_equal(bins['end'], [1., 2., 3.])
        np.testing.assert_array_equal(bins['start'], [0., 1., 2.])
        np.testing.assert_array_equal(bins['index'], [1., 1., 1., 2., 3.])

    def test_flux_weighted_by_step_length(self):
        t = np.array([0.5, 1.])  # steps of 0.5 and 0.5 from start_time 0
        bins = io._time_bins(t, 1.)
        np.testing.assert_allclose(io._aggregate_in_time([2., 4.], t, bins, 'FL', start_time = 0.), [3.])
        t = np.array([0.2, 1.])  # steps of 0.2 and 0.8
        bins = io._time_bins(t, 1.)
        np.testing.assert_allclose(io._aggregate_in_time([1., 6.], t, bins, 'FL', start_time = 0.), [0.2 * 1. + 0.8 * 6.])

    def test_state_takes_last(self):
        t = np.array([0.5, 1., 1.5])
        bins = io._time_bins(t, 1.)
        values = np.array([[1., 1.], [2., 2.], [3., 3.]])
        np.testing.assert_allclose(io._aggregate_in_time(values, t, bins, 'ST'), [[2., 2.], [3., 3.]])

    def test_variable_type(self):
        assert io._variable_type(pd.Series({'outputVariableType': 'FL'})) == 'FL'
        assert io._variable_type(pd.Series({'outputVariableType': ' flux '})) == 'FL'
        assert io._variable_type(pd.Series({'outputVariableType': np.nan})) == 'ST'
        assert io._variable_type(pd.Series({})) == 'ST'


@requires_wrappers
class TestDepthAverageElements:

    def test_element_field(self):
        md = _base_model().extrude(NLAYERS, 1.)
        ne2d = md.mesh.numberofelements2d
        layered = np.repeat(np.arange(1., NLAYERS), ne2d)  # element layer k has value k
        np.testing.assert_allclose(mesh.depth_average(md, layered), NLAYERS / 2.)

    def test_field_to_2d_elements_surface(self):
        md = _base_model().extrude(NLAYERS, 1.)
        ne2d = md.mesh.numberofelements2d
        layered = np.repeat(np.arange(1., NLAYERS), ne2d)
        np.testing.assert_allclose(io._field_to_2d(md, layered, 'surface'), NLAYERS - 1.)
        np.testing.assert_allclose(io._field_to_2d(md, layered, 'base'), 1.)

"""
Regression tests:

- save_model / load_model must keep non-transient results. A single-step solution (e.g.
  StressbalanceSolution) used to be written as its list of steps, which became the string
  'ISSM - solutionstep Class', so every result field was lost on reload.
- Model() must work when $USER is unset (containers, CI): tools.config.get_username() used
  os.environ['USER'] and raised KeyError.
"""

import numpy as np
import pytest

netCDF4 = pytest.importorskip('netCDF4')

from pyissm.model import Model, io
from pyissm.model.classes import results
from pyissm.tools import config
from pyissm.tools.general import compare_models


def _step(**fields):
    step = results.solutionstep()
    for name, value in fields.items():
        setattr(step, name, value)
    return step


def _round_trip(md, tmp_path):
    path = str(tmp_path / 'model.nc')
    io.save_model(md, path)
    return io.load_model(path), path


class TestNonTransientResults:

    def test_single_step_solution(self, tmp_path):
        md = Model()
        md.results.StressbalanceSolution = results.solution([
            _step(Vel = np.arange(4.), Vx = np.ones(4), IceVolume = 5e11, SolutionType = 'StressbalanceSolution', step = 1, time = 0.)])
        md2, _ = _round_trip(md, tmp_path)
        sol = md2.results.StressbalanceSolution
        assert isinstance(sol, results.solution)
        assert len(sol.steps) == 1 and isinstance(sol.steps[0], results.solutionstep)
        np.testing.assert_array_equal(sol.steps[0].Vel, np.arange(4.))
        assert sol.steps[0].IceVolume == 5e11 and isinstance(sol.steps[0].IceVolume, float)
        assert sol.steps[0].SolutionType == 'StressbalanceSolution'
        np.testing.assert_array_equal(sol.Vel, np.arange(4.))  # field-major dot access
        assert compare_models(md, md2, fields = ['results'], verbose = False) == []

    def test_single_step_without_time(self, tmp_path):
        """No time field: must not be expanded into one step per vertex."""
        md = Model()
        md.results.StressbalanceSolution = results.solution([_step(Vel = np.arange(6.))])
        md2, _ = _round_trip(md, tmp_path)
        assert len(md2.results.StressbalanceSolution.steps) == 1
        np.testing.assert_array_equal(md2.results.StressbalanceSolution.steps[0].Vel, np.arange(6.))

    def test_multi_step_non_transient(self, tmp_path):
        md = Model()
        md.results.SteadystateSolution = results.solution([_step(time = float(i), step = i + 1, Vel = i * np.ones(3)) for i in range(2)])
        md2, _ = _round_trip(md, tmp_path)
        sol = md2.results.SteadystateSolution
        assert isinstance(sol, results.solution) and len(sol.steps) == 2
        np.testing.assert_array_equal(sol.steps[1].Vel, np.ones(3))

    def test_transient_unchanged(self, tmp_path):
        md = Model()
        md.results.TransientSolution = results.solution([
            _step(time = float(i + 1), step = i + 1, Vel = i * np.ones(4), IceVolume = 1e12 + 1e3 * i) for i in range(3)])
        md2, path = _round_trip(md, tmp_path)
        sol = md2.results.TransientSolution
        assert len(sol.steps) == 3
        np.testing.assert_allclose(np.diff(sol.IceVolume), [1e3, 1e3])
        assert compare_models(md, md2, fields = ['results'], verbose = False) == []
        with netCDF4.Dataset(path) as ds:
            assert ds['results']['TransientSolution'].getncattr('__RESULTS_LAYOUT__') == 'collapsed'

    def test_no_internal_cache_or_step_strings_written(self, tmp_path):
        md = Model()
        md.results.StressbalanceSolution = results.solution([_step(Vel = np.ones(3))])
        md.results.StressbalanceSolution.Vel  # builds the field-major cache
        _, path = _round_trip(md, tmp_path)
        with netCDF4.Dataset(path) as ds:
            grp = ds['results']['StressbalanceSolution']
            assert grp.getncattr('__RESULTS_LAYOUT__') == 'single_step'
            assert '_field_major_cache' not in grp.groups and 'steps' not in grp.variables
            assert grp.getncattr('classtype') == 'results.solutionstep'

    def test_layout_attribute_not_loaded_as_field(self, tmp_path):
        md = Model()
        md.results.StressbalanceSolution = results.solution([_step(Vel = np.ones(3))])
        md2, _ = _round_trip(md, tmp_path)
        assert '__RESULTS_LAYOUT__' not in vars(md2.results.StressbalanceSolution.steps[0])


class TestUsername:

    def test_user_variable(self, monkeypatch):
        monkeypatch.setattr(config.platform, 'system', lambda: 'Linux')
        monkeypatch.setenv('USER', 'someone')
        assert config.get_username() == 'someone'

    def test_user_unset_falls_back_to_getpass(self, monkeypatch):
        monkeypatch.setattr(config.platform, 'system', lambda: 'Linux')
        monkeypatch.delenv('USER', raising = False)
        monkeypatch.setattr(config.getpass, 'getuser', lambda: 'from-getpass')
        assert config.get_username() == 'from-getpass'

    def test_no_user_anywhere(self, monkeypatch):
        monkeypatch.setattr(config.platform, 'system', lambda: 'Linux')
        monkeypatch.delenv('USER', raising = False)

        def fail():
            raise OSError('no user')
        monkeypatch.setattr(config.getpass, 'getuser', fail)
        assert config.get_username() == ''

    def test_model_without_user(self, monkeypatch):
        monkeypatch.delenv('USER', raising = False)
        monkeypatch.delenv('USERNAME', raising = False)
        md = Model()
        assert isinstance(md.cluster.login, str)

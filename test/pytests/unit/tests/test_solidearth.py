"""
Unit tests for pyissm.model.classes.solidearth module.

Tests cover Solid Earth parameterization classes.
"""

import numpy as np
import pytest
from types import SimpleNamespace

try:
    from pyissm.model.classes import solidearth
    SOLIDEARTH_AVAILABLE = True
except ImportError:
    SOLIDEARTH_AVAILABLE = False

pytestmark = pytest.mark.skipif(
    not SOLIDEARTH_AVAILABLE,
    reason="Solidearth classes not available"
)


class TestSolidEarthSettings:
    """Tests for solidearth settings class."""

    def test_init_defaults(self):
        """Test default initialization."""
        s = solidearth.settings()
        assert hasattr(s, 'reltol')
        assert hasattr(s, 'abstol')
        assert hasattr(s, 'maxiter')
        assert hasattr(s, 'selfattraction')
        assert hasattr(s, 'elastic')
        assert hasattr(s, 'viscous')
        assert hasattr(s, 'rotation')

    def test_repr(self):
        """Test string representation."""
        s = solidearth.settings()
        r = repr(s)
        assert 'solid' in r.lower() or 'earth' in r.lower()

    def test_str(self):
        """Test short string."""
        s = solidearth.settings()
        assert 'solid' in str(s).lower() or 'earth' in str(s).lower() or 'setting' in str(s).lower()


class TestSolidEarthSolution:
    """Tests for solidearth solution class."""

    def test_init_defaults(self):
        """Test default initialization."""
        s = solidearth.solution()
        # Check it has some solution-related attributes

    def test_repr(self):
        """Test string representation."""
        s = solidearth.solution()
        r = repr(s)
        assert 'solid' in r.lower() or 'earth' in r.lower() or 'solution' in r.lower()

    def test_str(self):
        """Test short string."""
        s = solidearth.solution()
        assert 'solid' in str(s).lower() or 'earth' in str(s).lower() or 'solution' in str(s).lower()


class TestSolidEarthEarth:
    """Tests for solidearth earth class."""

    def test_init_defaults(self):
        """Test default initialization."""
        e = solidearth.earth()
        # Should have earth-related settings

    def test_repr(self):
        """Test string representation."""
        e = solidearth.earth()
        r = repr(e)
        assert 'earth' in r.lower()

    def test_str(self):
        """Test short string."""
        e = solidearth.earth()
        assert 'earth' in str(e).lower()


class TestSolidEarthEuropa:
    """Tests for solidearth europa class."""

    def test_init_defaults(self):
        """Test default initialization."""
        e = solidearth.europa()
        # Should have europa-related settings

    def test_repr(self):
        """Test string representation."""
        e = solidearth.europa()
        r = repr(e)
        assert 'europa' in r.lower() or 'solid' in r.lower()

    def test_str(self):
        """Test short string."""
        e = solidearth.europa()
        assert 'europa' in str(e).lower()


def _ivins_md(materials_obj):
    """Minimal md for an Ivins GRD (grdmodel = 2) settings check on a 2D mesh."""
    from pyissm.model.classes import mesh
    settings = solidearth.settings()
    settings.isgrd = 1
    settings.grdmodel = 2
    settings.maxiter = 5
    settings.degacc = 0.01
    settings.timeacc = 1
    settings.cross_section_shape = 1
    md = SimpleNamespace()
    md.mesh = mesh.mesh2d()
    md.transient = SimpleNamespace(isslc = 1)
    md.materials = materials_obj
    md.solidearth = SimpleNamespace(settings = settings)
    md.private = SimpleNamespace(isconsistent = True)
    md._messages = []
    def check_message(s):
        md.private.isconsistent = False
        md._messages.append(s)
    md.check_message = check_message
    return md


class TestSolidEarthIvinsLitho:
    """Ivins GRD (grdmodel = 2) needs a litho material: without one the ISSM solver segfaults."""

    def test_ice_only_raises(self):
        from pyissm.model.classes import materials
        md = _ivins_md(materials.ice())
        with pytest.raises(Exception, match = 'requires a litho material'):
            md.solidearth.settings.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])

    def test_composite_without_litho_raises(self):
        from pyissm.model.classes import materials
        md = _ivins_md(materials.composite('ice'))
        with pytest.raises(Exception, match = 'requires a litho material'):
            md.solidearth.settings.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])

    def test_composite_with_litho_passes(self):
        from pyissm.model.classes import materials
        md = _ivins_md(materials.composite('ice', 'litho'))
        md.solidearth.settings.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])
        assert md.private.isconsistent, md._messages

    def test_single_layer_flagged(self):
        from pyissm.model.classes import materials
        m = materials.composite('ice', 'litho')
        m.numlayers = 1
        m.radius = [1e3, 6378e3]
        m.lame_mu = [6.7e10]
        m.density = [5.5e3]
        m.viscosity = [1e21]
        md = _ivins_md(m)
        md.solidearth.settings.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])
        assert not md.private.isconsistent
        assert any('numlayers' in message for message in md._messages)

    def test_layer_array_length_flagged(self):
        from pyissm.model.classes import materials
        m = materials.composite('ice', 'litho')
        m.density = [5.5e3]
        md = _ivins_md(m)
        md.solidearth.settings.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])
        assert any('density' in message for message in md._messages)

    def test_grdmodel_zero_does_not_need_litho(self):
        from pyissm.model.classes import materials
        md = _ivins_md(materials.ice())
        md.solidearth.settings.grdmodel = 0
        md.solidearth.settings.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])

    def test_default_love_numbers_not_required(self):
        # ISSM only reads love numbers for elastic GRD (grdmodel = 1), so Ivins runs must not need them
        from pyissm.model.classes import materials
        md = _ivins_md(materials.composite('ice', 'litho'))
        earth = solidearth.earth()
        earth.settings = md.solidearth.settings
        md.solidearth = earth
        earth.check_consistency(md, 'TransientSolution', ['SealevelchangeAnalysis'])
        assert md.private.isconsistent, md._messages

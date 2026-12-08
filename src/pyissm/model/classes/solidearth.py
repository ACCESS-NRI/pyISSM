import numpy as np
import warnings
from pyissm.model.classes import class_utils
from pyissm.model.classes import class_registry
from pyissm.model.classes import rotational
from pyissm.model.classes import lovenumbers
from pyissm.model.classes import mesh
from pyissm import tools
from pyissm.model import execute

## ------------------------------------------------------
## solidearth.earth
## ------------------------------------------------------
@class_registry.register_class
class earth(class_registry.manage_state):
    """
    Earth solid earth configuration class for ISSM.

    This class configures the solid earth response model for Earth, including
    glacial isostatic adjustment (GIA), sea level changes, and rotational feedbacks.
    It handles the coupling between ice sheet dynamics and solid earth deformation
    through Love numbers, rotational parameters, and partition vectors.

    Parameters
    ----------
    other : any, optional
        Any other class object that contains common fields to inherit from. If values 
        in `other` differ from default values, they will override the default values.

    Attributes
    ----------
    settings : settings
        Solid earth settings object containing solver parameters and physical options.
    external : any, default=None
        External solution of the type solidearthsolution.
    lovenumbers : lovenumbers
        Love numbers object defining elastic and viscous earth response.
    rotational : rotational
        Rotational parameters object for polar motion calculations.
    planetradius : float
        Earth's radius [m]. Automatically set using tools.general.planetradius('earth').
    requested_outputs : ilst, default=['default']
        Additional outputs requested from the solid earth model.
    transfercount : str, default='List of transfer count'
        Number of ice caps that vertices are part of.
    transitions : str, default='List of transitions'
        Indices into parts of the mesh that will be ice caps.
    partitionice : str, default='List of partionice'
        Ice partition vector for barystatic contribution.
    partitionhydro : str, default='List of partitionhydro'
        Hydro partition vector for barystatic contribution.
    partitionocean : str, default='List of partitionocean'
        Ocean partition vector for barystatic contribution.

    Methods
    -------
    __init__(self, other=None)
        Initializes the Earth solid earth parameters, optionally inheriting from another instance.
    __repr__(self)
        Returns a detailed string representation of the solid earth parameters.
    __str__(self)
        Returns a short string identifying the class.
    _process_outputs(self, md=None, return_default_outputs=False)
        Process requested outputs, expanding 'default' to appropriate outputs.
    marshall_class(self, fid, prefix, md=None)
        Marshall parameters to a binary file

    Notes
    -----
    This class is specifically configured for Earth with the appropriate planetary
    radius. For other planetary bodies, use the corresponding classes (e.g., europa).
    
    The solid earth model computes glacial isostatic adjustment effects including:
    - Elastic and viscous deformation
    - Self-attraction and loading effects
    - Rotational feedbacks
    - Sea level redistribution

    Examples
    --------
    md.solidearth = pyissm.model.classes.solidearth.earth()
    md.solidearth.settings.elastic = 1
    md.solidearth.settings.viscous = 1
    """

    # Initialise with default parameters
    def __init__(self, other = None):
        self.settings          = settings()
        self.external          = []
        self.lovenumbers       = lovenumbers()
        self.rotational        = rotational()
        self.planetradius      = tools.general.planetradius('earth')
        self.requested_outputs = []
        self.transfercount     = [0]
        self.transitions       = []
        self.partitionice      = []
        self.partitionhydro    = []
        self.partitionocean    = []

        # Inherit matching fields from provided class
        super().__init__(other)

    # Define repr
    def __repr__(self):
        s = '   solidearth inputs, forcings, and settings:\n'
        s += '{}\n'.format(class_utils._field_display(self, 'planetradius', 'planet radius [m]'))
        s += '{}\n'.format(class_utils._field_display(self, 'transitions', 'indices into parts of the mesh that will be icecaps'))
        s += '{}\n'.format(class_utils._field_display(self, 'transfercount', 'number of icecaps vertices are part of'))
        s += '{}\n'.format(class_utils._field_display(self, 'requested_outputs', 'additional outputs requested'))
        s += '{}\n'.format(class_utils._field_display(self, 'partitionice', 'ice partition vector for barystatic contribution'))
        s += '{}\n'.format(class_utils._field_display(self, 'partitionhydro', 'hydro partition vector for barystatic contribution'))
        s += '{}\n'.format(class_utils._field_display(self, 'partitionocean', 'ocean partition vector for barystatic contribution'))
        if not self.external:
            s += '{}\n'.format(class_utils._field_display(self, 'external', 'external solution, of the type solidearthsolution'))
        return s

    # Define class string
    def __str__(self):
        s = 'ISSM - solidearth.earth Class'
        return s
    
    # Extrude to 3D mesh
    def _extrude(self, md):
        """
        Extrude [solidearth.earth] fields to 3D
        """
        warnings.warn('pyissm.model.classes.solidearth.earth._extrude: 3D extrusion not implemented for solidearth.earth. Returning unchanged (2D) solidearth fields.')

        return self

    # Check model consistency
    def check_consistency(self, md, solution, analyses):
        """
        Check consistency of the [solidearth.earth] parameters.

        Parameters
        ----------
        md : :class:`pyissm.model.Model`
            The model object to check.
        solution : :class:`str`
            The solution name to check.
        analyses : list of :class:`str`
            List of analyses to check consistency for.

        Returns 
        -------
        md : :class:`pyissm.model.Model`
            The model object with any consistency errors noted.
        """
        # Early return if required analyses/solution not present
        if ('SealevelchangeAnalysis' not in analyses) or (solution == 'TransientSolution' and not md.transient.isslc):
            return md

        class_utils._check_field(md, fieldname = 'solidearth.requested_outputs', string_list = True)

        self.settings.check_consistency(md, solution, analyses)
        self.lovenumbers.check_consistency(md, solution, analyses)
        self.rotational.check_consistency(md, solution, analyses)
        if self.external:
            if not isinstance(self.external, solution):
                raise Exception('pyissm.model.classes.solidearth.earth.check_consistency: external field should be a pyissm.model.classes.solidearth.solution')
            self.external.check_consistency(md, solution, analyses)
        return md

    # Process requested outputs, expanding 'default' to appropriate outputs
    def _process_outputs(self,
                        md = None,
                        return_default_outputs = False):
        """
        Process requested outputs, expanding 'default' to appropriate outputs.

        Parameters
        ----------
        md : ISSM model object, optional
            Model object containing mesh information.
        return_default_outputs : bool, default=False
            Whether to also return the list of default outputs.
            
        Returns
        -------
        outputs : list
            List of output strings with 'default' expanded to actual output names.
        default_outputs : list, optional
            Returned only if `return_default_outputs=True`.
        """

        outputs = []

        ## Set default_outputs
        default_outputs = ['Sealevel']

        ## Loop through all requested outputs
        for item in self.requested_outputs:
            
            ## Process default outputs
            if item == 'default':
                    outputs.extend(default_outputs)

            ## Append other requested outputs (not defaults)
            else:
                outputs.append(item)

        if return_default_outputs:
            return outputs, default_outputs
        return outputs
        
    # Marshall method for saving the solidearth.earth parameters
    def marshall_class(self, fid, prefix, md = None):
        """
        Marshall [solidearth.earth] parameters to a binary file.

        Parameters
        ----------
        fid : file object
            The file object to write the binary data to.
        prefix : str
            Prefix string used for data identification in the binary file.
        md : ISSM model object, optional.
            ISSM model object needed in some cases.

        Returns
        -------
        None
        """

        ## Calculate conditional fields
        if len(self.partitionice):
            npartice = np.max(self.partitionice) + 2
        else:
            npartice = 0

        if len(self.partitionhydro):
            nparthydro = np.max(self.partitionhydro) + 2
        else:
            nparthydro = 0

        if len(self.partitionocean):
            npartocean = np.max(self.partitionocean) + 2
        else:
            npartocean = 0

        ## Write fields
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'planetradius', format = 'Double')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'transitions', format = 'MatArray')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'transfercount', format = 'DoubleMat', mattype = 1)
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'partitionice', mattype = 1, format = 'DoubleMat')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.npartice', data = npartice, format = 'Integer')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'partitionhydro', mattype = 1, format = 'DoubleMat')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.nparthydro', data = nparthydro, format = 'Integer')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'partitionocean', mattype = 1, format = 'DoubleMat')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.npartocean', data = npartocean, format = 'Integer')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.requested_outputs', data = self._process_outputs(md), format = 'StringArray')

        ## Marshall sub-objects
        self.settings.marshall_class(fid, prefix, md)
        self.lovenumbers.marshall_class(fid, prefix, md)
        self.rotational.marshall_class(fid, prefix, md)

        ## Write conditional fields
        if self.external:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.isexternal', data = 1, format = 'Integer')

            ## If external exists, it will contain a marshall_class() function.
            self.external.marshall_class(prefix, md, fid)
        else:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.isexternal', data = 0, format = 'Integer')

## ------------------------------------------------------
## solidearth.europa
## ------------------------------------------------------
@class_registry.register_class
class europa(class_registry.manage_state):
    """
    Europa solid earth configuration class for ISSM.

    This class configures the solid earth response model for Jupiter's moon Europa,
    including tidal heating, ice shell dynamics, and subsurface ocean interactions.
    It handles the coupling between ice dynamics and solid body deformation with
    parameters appropriate for Europa's smaller size and different composition.

    Parameters
    ----------
    other : any, optional
        Any other class object that contains common fields to inherit from. If values 
        in `other` differ from default values, they will override the default values.

    Attributes
    ----------
    settings : settings
        Solid earth settings object containing solver parameters and physical options.
    external : any, default=None
        External solution of the type solidearthsolution.
    lovenumbers : lovenumbers
        Love numbers object defining elastic and viscous body response for Europa.
    rotational : rotational
        Rotational parameters object for Europa's rotation and tidal effects.
    planetradius : float
        Europa's radius [m]. Automatically set using tools.general.planetradius('europa').
    requested_outputs : list, default=['default']
        Additional outputs requested from the solid body model.
    transfercount : str, default='List of transfer count'
        Number of ice caps that vertices are part of.
    transitions : str, default='List of transitions'
        Indices into parts of the mesh that will be ice caps.
    partitionice : str, default='List of partionice'
        Ice partition vector for barystatic contribution.
    partitionhydro : str, default='List of partitionhydro'
        Hydro partition vector for barystatic contribution.
    partitionocean : str, default='List of partitionocean'
        Ocean partition vector for barystatic contribution.

    Methods
    -------
    __init__(self, other=None)
        Initializes the Europa solid body parameters, optionally inheriting from another instance.
    __repr__(self)
        Returns a detailed string representation of the solid body parameters.
    __str__(self)
        Returns a short string identifying the class.
    _process_outputs(self, md=None, return_default_outputs=False)
        Process requested outputs, expanding 'default' to appropriate outputs.
    marshall_class(self, fid, prefix, md=None)
        Marshall parameters to a binary file

    Notes
    -----
    This class is specifically configured for Europa with the appropriate planetary
    radius and physical parameters. Europa's smaller size and different composition
    require different Love numbers and rotational parameters compared to Earth.
    
    The solid body model for Europa accounts for:
    - Tidal heating and deformation
    - Ice shell-ocean coupling
    - Smaller gravitational field effects
    - Different material properties

    Examples
    --------
    md.solidearth = pyissm.model.classes.solidearth.europa()
    md.solidearth.settings.elastic = 1
    md.solidearth.lovenumbers = custom_europa_lovenumbers
    """

    # Initialise with default parameters
    def __init__(self, other = None):
        self.settings          = settings()
        self.external          = None
        self.lovenumbers       = lovenumbers()
        self.rotational        = rotational()
        self.planetradius      = tools.general.planetradius('europa')
        self.requested_outputs = ['default']
        self.transfercount     = [0]
        self.transitions       = []
        self.partitionice      = []
        self.partitionhydro    = []
        self.partitionocean    = []

        # Inherit matching fields from provided class
        super().__init__(other)

    # Define repr
    def __repr__(self):
        s = '   solidearth inputs, forcings, and settings:\n'
        s += '{}\n'.format(class_utils._field_display(self, 'planetradius', 'planet radius [m]'))
        s += '{}\n'.format(class_utils._field_display(self, 'transitions', 'indices into parts of the mesh that will be icecaps'))
        s += '{}\n'.format(class_utils._field_display(self, 'transfercount', 'number of icecaps vertices are part of'))
        s += '{}\n'.format(class_utils._field_display(self, 'requested_outputs', 'additional outputs requested'))
        s += '{}\n'.format(class_utils._field_display(self, 'partitionice', 'ice partition vector for barystatic contribution'))
        s += '{}\n'.format(class_utils._field_display(self, 'partitionhydro', 'hydro partition vector for barystatic contribution'))
        s += '{}\n'.format(class_utils._field_display(self, 'partitionocean', 'ocean partition vector for barystatic contribution'))
        if not self.external:
            s += '{}\n'.format(class_utils._field_display(self, 'external', 'external solution, of the type solidearthsolution'))
        return s

    # Define class string
    def __str__(self):
        s = 'ISSM - solidearth.europa Class'
        return s
    
    # Extrude to 3D mesh
    def _extrude(self, md):
        """
        Extrude [solidearth.europa] fields to 3D
        """
        warnings.warn('pyissm.model.classes.solidearth.europa._extrude: 3D extrusion not implemented for solidearth.europa. Returning unchanged (2D) solidearth fields.')

        return self
    
    # Check model consistency
    def check_consistency(self, md, solution, analyses):
        """
        Check consistency of the [solidearth.europa] parameters.

        Parameters
        ----------
        md : :class:`pyissm.model.Model`
            The model object to check.
        solution : :class:`str`
            The solution name to check.
        analyses : list of :class:`str`
            List of analyses to check consistency for.

        Returns 
        -------
        md : :class:`pyissm.model.Model`
            The model object with any consistency errors noted.
        """
        # Early return if required analyses/solution not present
        if ('SealevelchangeAnalysis' not in analyses) or (solution == 'TransientSolution' and not md.transient.isslc):
            return md

        class_utils._check_field(md, fieldname = 'solidearth.requested_outputs', string_list = True)

        self.settings.check_consistency(md, solution, analyses)
        self.lovenumbers.check_consistency(md, solution, analyses)
        self.rotational.check_consistency(md, solution, analyses)
        if self.external:
            if not isinstance(self.external, solution):
                raise Exception('pyissm.model.classes.solidearth.europa.check_consistency: external field should be a pyissm.model.classes.solidearth.solution')
            self.external.check_consistency(md, solution, analyses)
        return md
    
    # Process requested outputs, expanding 'default' to appropriate outputs
    def _process_outputs(self,
                        md = None,
                        return_default_outputs = False):
        """
        Process requested outputs, expanding 'default' to appropriate outputs.

        Parameters
        ----------
        md : ISSM model object, optional
            Model object containing mesh information.
        return_default_outputs : bool, default=False
            Whether to also return the list of default outputs.
            
        Returns
        -------
        outputs : list
            List of output strings with 'default' expanded to actual output names.
        default_outputs : list, optional
            Returned only if `return_default_outputs=True`.
        """

        outputs = []

        ## Set default_outputs
        default_outputs = ['Sealevel']

        ## Loop through all requested outputs
        for item in self.requested_outputs:
            
            ## Process default outputs
            if item == 'default':
                    outputs.extend(default_outputs)

            ## Append other requested outputs (not defaults)
            else:
                outputs.append(item)

        if return_default_outputs:
            return outputs, default_outputs
        return outputs

    # Marshall method for saving the solidearth.europa parameters
    def marshall_class(self, fid, prefix, md = None):
        """
        Marshall [solidearth.europa] parameters to a binary file.

        Parameters
        ----------
        fid : file object
            The file object to write the binary data to.
        prefix : str
            Prefix string used for data identification in the binary file.
        md : ISSM model object, optional.
            ISSM model object needed in some cases.

        Returns
        -------
        None
        """

        ## Calculate conditional fields
        if len(self.partitionice):
            npartice = np.max(self.partitionice) + 2
        else:
            npartice = 0

        if len(self.partitionhydro):
            nparthydro = np.max(self.partitionhydro) + 2
        else:
            nparthydro = 0

        if len(self.partitionocean):
            npartocean = np.max(self.partitionocean) + 2
        else:
            npartocean = 0

        ## Write fields
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'planetradius', format = 'Double')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'transitions', format = 'MatArray')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'transfercount', format = 'DoubleMat', mattype = 1)
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'partitionice', mattype = 1, format = 'DoubleMat')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.npartice', data = npartice, format = 'Integer')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'partitionhydro', mattype = 1, format = 'DoubleMat')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.nparthydro', data = nparthydro, format = 'Integer')
        execute._write_model_field(fid, prefix, obj = self, fieldname = 'partitionocean', mattype = 1, format = 'DoubleMat')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.npartocean', data = npartocean, format = 'Integer')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.requested_outputs', data = self._process_outputs(md), format = 'StringArray')

        ## Marshall sub-objects
        self.settings.marshall_class(fid, prefix, md)
        self.lovenumbers.marshall_class(fid, prefix, md)
        self.rotational.marshall_class(fid, prefix, md)

        ## Write conditional fields
        if self.external:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.isexternal', data = 1, format = 'Integer')

            ## If external exists, it will contain a marshall_class() function.
            self.external.marshall_class(prefix, md, fid)
        else:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.isexternal', data = 0, format = 'Integer')

## ------------------------------------------------------
## solidearth.settings
## ------------------------------------------------------
@class_registry.register_class
class settings(class_registry.manage_state):
    """
    Solid earth solver settings and physical options for ISSM.

    This class contains all the configuration parameters for the solid earth solver,
    including convergence criteria, physical process toggles, numerical accuracy
    settings, and model type selection for glacial isostatic adjustment calculations.

    Parameters
    ----------
    other : any, optional
        Any other class object that contains common fields to inherit from. If values 
        in `other` differ from default values, they will override the default values.

    Attributes
    ----------
    reltol : float, default=0.01
        Sea level change relative convergence criterion. NaN: not applied.
    abstol : float, default=np.nan
        Sea level change absolute convergence criterion. NaN: not applied.
    maxiter : int, default=5
        Maximum number of nonlinear iterations.
    selfattraction : int, default=1
        Enables surface mass load to perturb the gravity field (0 or 1).
    elastic : int, default=1
        Enables elastic deformation from surface loading (0 or 1).
    viscous : int, default=1
        Enables viscous deformation from surface loading (0 or 1).
    rotation : int, default=1
        Enables polar motion to feedback on the GRD fields (0 or 1).
    grdocean : int, default=1
        Does this planet have an ocean. If 1: global water mass is conserved in GRD module.
    ocean_area_scaling : float, default=0
        Correction for model representation of ocean area. Default 0: no correction.
    runfrequency : int, default=1
        How many time steps to skip before running solid earth solver during transient.
    sealevelloading : int, default=1
        Enables surface loading from sea-level change (0 or 1).
    isgrd : int, default=0
        Compute GRD patterns (0 or 1). Default 0: not computed.
    compute_bp_grd : int, default=0
        Compute GRD patterns for bottom pressure loads (0 or 1). Default 0: not computed.
    degacc : float, default=0.01
        Accuracy for numerical discretization of Green's functions [degrees]. Default: 0.01 deg.
    timeacc : float, default=1
        Time accuracy for numerical discretization of Green's functions [years]. Default: 1 year.
    horiz : int, default=0
        Horizontal displacement calculation flag.
    grdmodel : int, default=0
        Type of deformation model. 0: no GRD, 1: spherical GRD (SESAW), 2: half-space planar GRD (Ivins).
    cross_section_shape : int, default=1
        Cross-section shape for loading. 1: square-edged (default), 2: elliptical.

    Methods
    -------
    __init__(self, other=None)
        Initializes the solid earth settings, optionally inheriting from another instance.
    __repr__(self)
        Returns a detailed string representation of the solid earth settings.
    __str__(self)
        Returns a short string identifying the class.
    marshall_class(self, fid, prefix, md=None)
        Marshall parameters to a binary file

    Notes
    -----
    The solid earth solver supports multiple deformation models:
    - grdmodel=0: No glacial isostatic adjustment
    - grdmodel=1: Spherical earth model (SESAW approach)
    - grdmodel=2: Half-space planar model (visco-elastic, Ivins approach)

    The solver can be configured to include various physical processes:
    - Elastic deformation (instantaneous response)
    - Viscous deformation (time-dependent response)  
    - Self-attraction and loading effects
    - Rotational feedbacks and polar motion

    Examples
    --------
    md.solidearth.settings = pyissm.model.classes.solidearth.settings()
    md.solidearth.settings.elastic = 1
    md.solidearth.settings.viscous = 1
    md.solidearth.settings.grdmodel = 1
    """

    # Initialise with default parameters
    def __init__(self, other = None):
        self.reltol = 0.01
        self.abstol = np.nan
        self.maxiter = 5
        self.selfattraction = 1
        self.elastic = 1
        self.viscous = 1
        self.rotation = 1
        self.grdocean = 1
        self.ocean_area_scaling = 0
        self.runfrequency = 1
        self.sealevelloading = 1
        self.isgrd = 0
        self.compute_bp_grd = 0
        self.degacc = 0.01
        self.timeacc = 1
        self.horiz = 0
        self.grdmodel = 0
        self.cross_section_shape = 1

        # Inherit matching fields from provided class
        super().__init__(other)

    # Define repr
    def __repr__(self):
        s = '   solidearth settings:\n'

        s += '{}\n'.format(class_utils._field_display(self, 'reltol', 'sea level change relative convergence criterion (default, NaN: not applied)'))
        s += '{}\n'.format(class_utils._field_display(self, 'abstol', 'sea level change absolute convergence criterion (default, NaN: not applied)'))
        s += '{}\n'.format(class_utils._field_display(self, 'maxiter', 'maximum number of nonlinear iterations'))
        s += '{}\n'.format(class_utils._field_display(self, 'grdocean', 'does this planet have an ocean, if set to 1: global water mass is conserved in GRD module (default: 1)'))
        s += '{}\n'.format(class_utils._field_display(self, 'ocean_area_scaling', 'correction for model representation of ocean area (default: No correction)'))
        s += '{}\n'.format(class_utils._field_display(self, 'sealevelloading', 'enables surface loading from sea-level change (default: 1)'))
        s += '{}\n'.format(class_utils._field_display(self, 'isgrd', 'compute GRD patterns (default: 1'))
        s += '{}\n'.format(class_utils._field_display(self, 'compute_bp_grd', 'compute GRD patterns for bottom pressure loads (default 1)'))
        s += '{}\n'.format(class_utils._field_display(self, 'runfrequency', 'how many time steps we skip before we run solidearthsettings solver during transient (default: 1)'))
        s += '{}\n'.format(class_utils._field_display(self, 'selfattraction', 'enables surface mass load to perturb the gravity field'))
        s += '{}\n'.format(class_utils._field_display(self, 'elastic', 'enables elastic deformation from surface loading'))
        s += '{}\n'.format(class_utils._field_display(self, 'viscous', 'enables viscous deformation from surface loading'))
        s += '{}\n'.format(class_utils._field_display(self, 'rotation', 'enables polar motion to feedback on the GRD fields'))
        s += '{}\n'.format(class_utils._field_display(self, 'degacc', 'accuracy (default: .01 deg) for numerical discretization of the Green\'s functions'))
        s += '{}\n'.format(class_utils._field_display(self, 'timeacc', 'time accuracy (default: 1 year) for numerical discretization of the Green\'s functions'))
        s += '{}\n'.format(class_utils._field_display(self, 'grdmodel', 'type of deformation model, 0 for no GRD, 1 for spherical GRD model (SESAW model), 2 for half-space planar GRD (visco-elastic model from Ivins)'))
        s += '{}\n'.format(class_utils._field_display(self, 'cross_section_shape', '1: square-edged (default). 2: elliptical. See iedge in GiaDeflectionCore'))
        return s

    # Define class string
    def __str__(self):
        s = 'ISSM - solidearth.settings Class'
        return s
    
    # Extrude to 3D mesh
    def _extrude(self, md):
        """
        Extrude [solidearth.settings] fields to 3D
        """
        warnings.warn('pyissm.model.classes.solidearth.settings._extrude: 3D extrusion not implemented for solidearth.settings. Returning unchanged (2D) solidearth fields.')

        return self
    
    # Check model consistency
    def check_consistency(self, md, solution, analyses):
        """
        Check consistency of the [solidearth.settings] parameters.

        Parameters
        ----------
        md : :class:`pyissm.model.Model`
            The model object to check.
        solution : :class:`str`
            The solution name to check.
        analyses : list of :class:`str`
            List of analyses to check consistency for.

        Returns 
        -------
        md : :class:`pyissm.model.Model`
            The model object with any consistency errors noted.
        """
        # Early return if required analyses/solution not present
        if ('SealevelchangeAnalysis' not in analyses) or (solution == 'TransientSolution' and not md.transient.isslc):
            return md

        class_utils._check_field(md, fieldname = 'solidearth.settings.reltol', scalar = True)
        class_utils._check_field(md, fieldname = 'solidearth.settings.abstol', scalar = True)
        class_utils._check_field(md, fieldname = 'solidearth.settings.maxiter', scalar = True, ge = 1)
        class_utils._check_field(md, fieldname = 'solidearth.settings.runfrequency', scalar = True, ge = 1)
        class_utils._check_field(md, fieldname = 'solidearth.settings.degacc', scalar = True, ge = 1e-10)
        class_utils._check_field(md, fieldname = 'solidearth.settings.timeacc', scalar = True, gt = 0)
        class_utils._check_field(md, fieldname = 'solidearth.settings.horiz', values = [0, 1], allow_nan = False, allow_inf = False)
        class_utils._check_field(md, fieldname = 'solidearth.settings.grdmodel', ge = 0, le = 2)
        class_utils._check_field(md, fieldname = 'solidearth.settings.cross_section_shape', scalar = True, values = [1, 2])

        if self.elastic and not self.selfattraction:
            raise Exception('pyissm.model.classes.solidearth.settings.check_consistency: need selfattraction on if elastic flag is set')
        if self.viscous and not self.elastic:
            raise Exception('pyissm.model.classes.solidearth.settings.check_consistency: need elastic on if viscous flag is set')

        # A GRD computation has been requested, make some checks on the nature of the meshes provided
        if self.isgrd:
            if isinstance(md.mesh, mesh.mesh3dsurface):
                if self.grdmodel == 2:
                    raise Exception('pyissm.model.classes.solidearth.settings.check_consistency: model requires a 2D mesh to run gia Ivins computations (change mesh from mesh3dsurface to mesh2d)')
            else:
                if self.grdmodel == 1:
                    raise Exception('pyissm.model.classes.solidearth.settings.check_consistency: model requires a 3D surface mesh to run GRD computations (change mesh from mesh2d to mesh3dsurface)')
            # ISSM's Ivins core dereferences the litho material without a NULL check (a missing litho segfaults the solver)
            # and reads its top two layers (lithosphere and mantle)
            if self.grdmodel == 2:
                if 'litho' not in getattr(md.materials, 'nature', []):
                    raise Exception("pyissm.model.classes.solidearth.settings.check_consistency: grdmodel = 2 (Ivins) requires a litho material, e.g. md.materials = pyissm.model.classes.materials.composite('ice', 'litho', other = md.materials)")
                class_utils._check_field(md, fieldname = 'materials.numlayers', scalar = True, ge = 2, allow_nan = False, allow_inf = False)
                class_utils._check_field(md, fieldname = 'materials.radius', numel = md.materials.numlayers + 1, gt = 0, allow_nan = False, allow_inf = False)
                class_utils._check_field(md, fieldname = 'materials.density', numel = md.materials.numlayers, gt = 0, allow_nan = False, allow_inf = False)
                for fieldname in ['lame_mu', 'viscosity']:
                    class_utils._check_field(md, fieldname = 'materials.' + fieldname, numel = md.materials.numlayers, ge = 0, allow_nan = False, allow_inf = False)
            if self.sealevelloading and not self.grdocean:
                raise Exception('solidearthsettings checkconsistency error message: need grdocean on if sealevelloading flag is set')

        if self.compute_bp_grd and not md.solidearth.settings.isgrd:
            raise Exception('pyissm.model.classes.solidearth.settings.check_consistency: if bottom pressure grd patterns are requested, solidearth settings class should have isgrd flag on')

        return md

    # Marshall method for saving the solidearth.settings parameters
    def marshall_class(self, fid, prefix, md = None):
        """
        Marshall [solidearth.settings] parameters to a binary file.

        Parameters
        ----------
        fid : file object
            The file object to write the binary data to.
        prefix : str
            Prefix string used for data identification in the binary file.
        md : ISSM model object, optional.
            ISSM model object needed in some cases.

        Returns
        -------
        None
        """

        ## Write Double fields
        fieldnames = ['reltol', 'abstol', 'degacc']
        for field in fieldnames:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.settings.' + field, data = getattr(self, field), format = 'Double')

        ## Write Integer fields
        fieldnames = ['maxiter', 'runfrequency', 'horiz', 'sealevelloading', 'isgrd', 'compute_bp_grd', 'grdmodel', 'cross_section_shape']
        for field in fieldnames:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.settings.' + field, data = getattr(self, field), format = 'Integer')

        ## Write Boolean fields
        fieldnames = ['selfattraction', 'elastic', 'viscous', 'rotation', 'grdocean', 'ocean_area_scaling']
        for field in fieldnames:
            execute._write_model_field(fid, prefix, name = 'md.solidearth.settings.' + field, data = getattr(self, field), format = 'Boolean')
        
        ## Write other fields
        execute._write_model_field(fid, prefix, name = 'md.solidearth.settings.timeacc', data = getattr(self, 'timeacc'), format = 'Double', scale = md.constants.yts)

## ------------------------------------------------------
## solidearth.solution
## ------------------------------------------------------
@class_registry.register_class
class solution(class_registry.manage_state):
    """
    Solid earth solution container class for ISSM.

    This class stores the time series results from solid earth deformation
    calculations, including bedrock displacement components and geoid changes.
    All solutions are time series data with units specified for each field.

    Parameters
    ----------
    other : any, optional
        Any other class object that contains common fields to inherit from. If values 
        in `other` differ from default values, they will override the default values.

    Attributes
    ----------
    displacementeast : str, default='displacementeast timeseries'
        Solid-earth eastwards bedrock displacement time series [m].
    displacementnorth : str, default='displacementsnorth timeseries'  
        Solid-earth northwards bedrock displacement time series [m].
    displacementup : str, default='displacementup timeseries'
        Solid-earth bedrock uplift time series [m].
    geoid : str, default='geoid timeseries'
        Solid-earth geoid time series [m].

    Methods
    -------
    __init__(self, other=None)
        Initializes the solution container, optionally inheriting from another instance.
    __repr__(self)
        Returns a detailed string representation of the solution fields.
    __str__(self)
        Returns a short string identifying the class.
    marshall_class(self, fid, prefix, md=None)
        Marshall parameters to a binary file

    Notes
    -----
    All time series have units of years (yr) for time and meters (m) for displacements
    and geoid heights. The solution represents the solid earth response to surface
    loading from ice mass changes.
    
    The displacement fields represent:
    - displacementeast: Horizontal movement in eastward direction
    - displacementnorth: Horizontal movement in northward direction  
    - displacementup: Vertical movement (positive upward)
    - geoid: Changes in geoid height due to mass redistribution

    Examples
    --------
    # Solution is typically populated by the solver
    sol = md.solidearth.solution
    east_disp = sol.displacementeast
    uplift = sol.displacementup
    """

    # Initialise with default parameters
    def __init__(self, other = None):
        self.displacementeast = 'displacementeast timeseries'
        self.displacementnorth = 'displacementsnorth timeseries'
        self.displacementup = 'displacementup timeseries'
        self.geoid = 'geoid timeseries'

        # Inherit matching fields from provided class
        super().__init__(other)

    # Define repr
    def __repr__(self):
        s = '   solidearth solution:\n'
        s += '         units for time series is (yr)\n'

        s += '{}\n'.format(class_utils._field_display(self, 'displacementeast', 'solid-Earth Eastwards bedrock displacement series (m)'))
        s += '{}\n'.format(class_utils._field_display(self, 'displacementnorth', 'solid-Earth Northwards bedrock displacement time series (m)'))
        s += '{}\n'.format(class_utils._field_display(self, 'displacementup', 'solid-Earth bedrock uplift time series (m)'))
        s += '{}\n'.format(class_utils._field_display(self, 'geoid', 'solid-Earth geoid time series (m)'))
        return s

    # Define class string
    def __str__(self):
        s = 'ISSM - solidearth.solution Class'
        return s
    
    # Extrude to 3D mesh
    def _extrude(self, md):
        """
        Extrude [solidearth.solution] fields to 3D
        """
        warnings.warn('pyissm.model.classes.solidearth.solution._extrude: 3D extrusion not implemented for solidearth.solution. Returning unchanged (2D) solidearth fields.')

        return self
    
    # Check model consistency
    def check_consistency(self, md, solution, analyses):
        """
        Check consistency of the [solidearth.solution] parameters.

        Parameters
        ----------
        md : :class:`pyissm.model.Model`
            The model object to check.
        solution : :class:`str`
            The solution name to check.
        analyses : list of :class:`str`
            List of analyses to check consistency for.

        Returns 
        -------
        md : :class:`pyissm.model.Model`
            The model object with any consistency errors noted.
        """
        class_utils._check_field(md, fieldname = 'solidearth.external.displacementeast', timeseries = True, allow_inf = False)
        class_utils._check_field(md, fieldname = 'solidearth.external.displacementnorth', timeseries = True, allow_inf = False)
        class_utils._check_field(md, fieldname = 'solidearth.external.displacementup', timeseries = True, allow_inf = False)
        class_utils._check_field(md, fieldname = 'solidearth.external.geoid', timeseries = True, allow_inf = False)

        return md

    # Marshall method for saving the solidearth.solution parameters
    def marshall_class(self, fid, prefix, md = None):
        """
        Marshall [solidearth.solution] parameters to a binary file.

        Parameters
        ----------
        fid : file object
            The file object to write the binary data to.
        prefix : str
            Prefix string used for data identification in the binary file.
        md : ISSM model object, optional.
            ISSM model object needed in some cases.

        Returns
        -------
        None
        """

        ## Transform time series into time series rates
        # NOTE: Taken from $ISSM_DIR/src/classes/solidearthsolution.py
        if np.shape(self.displacementeast)[1] == 1:
            print('solidearth.solution::marshall_class -- Warning: only one time step provided, assuming the values are rates per year')
            displacementeast_rate = np.append(np.array(self.displacementeast).reshape(-1, 1), 0)
            displacementnorth_rate = np.append(np.array(self.displacementnorth).reshape(-1, 1), 0)
            displacementup_rate = np.append(np.array(self.displacementup).reshape(-1, 1), 0)
            geoid_rate = np.append(np.array(self.geoid).reshape(-1, 1), 0)
        else:
            time = self.displacementeast[-1, :]
            dt = np.diff(time, axis = 0)
            displacementeast_rate = np.diff(self.displacementeast[0:-2, :], 1, 1) / dt
            displacementeast_rate = np.append(displacementeast_rate,time[:-1].reshape(1,-1),axis = 0)
            displacementnorth_rate = np.diff(self.displacementnorth[0:-2, :], 1, 1) / dt
            displacementnorth_rate = np.append(displacementnorth_rate,time[:-1].reshape(1,-1),axis = 0)
            displacementup_rate = np.diff(self.displacementup[0:-2, :], 1, 1) / dt
            displacementup_rate = np.append(displacementup_rate,time[:-1].reshape(1,-1),axis = 0)
            geoid_rate = np.diff(self.geoid[0:-2, :], 1, 1) / dt
            geoid_rate = np.append(geoid_rate,time[:-1].reshape(1,-1),axis = 0)

        ## Write fields
        execute._write_model_field(fid, prefix, name = 'md.solidearth.external.nature', data = 0, format = 'Integer')
        execute._write_model_field(fid, prefix, name = 'md.solidearth.external.displacementeast', data = displacementeast_rate, format = 'DoubleMat',  mattype = 1, scale = 1. / md.constants.yts, timeserieslength = md.mesh.numberofvertices + 1, yts = md.constants.yts)
        execute._write_model_field(fid, prefix, name = 'md.solidearth.external.displacementup', data = displacementup_rate, format = 'DoubleMat', mattype = 1, scale = 1. / md.constants.yts, timeserieslength = md.mesh.numberofvertices + 1, yts = md.constants.yts)
        execute._write_model_field(fid, prefix, name = 'md.solidearth.external.displacementnorth', data = displacementnorth_rate, format = 'DoubleMat', mattype = 1, scale = 1. / md.constants.yts, timeserieslength = md.mesh.numberofvertices + 1, yts = md.constants.yts)
        execute._write_model_field(fid, prefix, name = 'md.solidearth.external.geoid', data = geoid_rate, format = 'DoubleMat', mattype = 1, scale = 1. / md.constants.yts, timeserieslength = md.mesh.numberofvertices + 1, yts = md.constants.yts)


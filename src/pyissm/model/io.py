"""
Functions for reading and writing ISSM models.

This module contains functions for reading and writing ISSM models to and from files.
"""

import netCDF4 as nc
import numpy as np
import pandas as pd
import os
import math
import subprocess
import warnings
import sys
import shutil
import collections
import types

from pyissm import analysis, model, tools

def load_model(path):
    """
    Load an ISSM model from a NetCDF file.
    
    This function reads an ISSM model that has been saved in NetCDF format,
    reconstructing all model components including mesh, materials, geometry,
    boundary conditions, and results. The function handles nested objects
    and properly deserializes the complete model state.
    
    Parameters
    ----------
    path : str
        Path to the NetCDF file containing the ISSM model data.
    
    Returns
    -------
    model.Model
        The reconstructed ISSM model object with all components loaded
        from the NetCDF file.
    
    Raises
    ------
    FileNotFoundError
        If the specified NetCDF file does not exist.
    ValueError
        If the NetCDF file is corrupted or missing required metadata.
    
    Notes
    -----
    - The function automatically handles different data types and converts
      NaN values to numpy.nan for consistency
    - TransientSolution results are automatically expanded from collapsed
      format back to individual timesteps
    - Missing or corrupted groups are skipped with warning messages
    
    See Also
    --------
    save_model : Save an ISSM model to NetCDF format
    
    Examples
    --------
    >>> md = load_model('my_model.nc')
    >>> print(f"Model loaded with {md.mesh.numberofvertices} vertices")
    """

    # Helper function to load different variables
    def _get_variables(state, group, group_name):
        for var_name, var in group.variables.items():
            try:
                data = var[:]
                # Numeric Python lists are stored as arrays tagged with their element type; restore the list
                if "__LIST_TYPE__" in var.ncattrs():
                    values = np.array(data).reshape(-1).tolist()
                    state[var_name] = [bool(v) for v in values] if var.getncattr("__LIST_TYPE__") == "bool" else values
                # If it's a scalar, extract the item, otherwise make numpy array
                elif isinstance(data, np.ndarray) and data.shape == ():
                    state[var_name] = data.item()
                else:
                    state[var_name] = np.array(data)
            except Exception as e:
                print(f"⚠️ Failed to read variable '{group_name}.{var_name}': {e}")
                continue
        return state

    # Helper function to load attributes
    def _get_attributes(state, group):
        for attr in group.ncattrs():
            
            ## Skip special attributes used for metadata (e.g., classtype, __IS_DICT__)
            if attr in ("classtype", "__IS_DICT__", "__RESULTS_LAYOUT__"):
                continue
            val = group.getncattr(attr)
            
            ## Convert "__EMPTY_LIST" (modern pyISSM handling) or "emptycell"/"emptystruct" (legacy MATLAB handling) back to an empty list
            if isinstance(val, str) and val in ("__EMPTY_LIST__", "emptycell", "emptystruct"):
                val = []

            state[attr] = val

        return state
    
    # Helper function to recursively load nested groups (dicts / nested objects)
    def _get_subgroups(state, group, group_name):
        for sub_name, sub_group in group.groups.items():

            # If subgroup represents a serialized class
            if "classtype" in sub_group.ncattrs():

                # Instantiate the class
                classtype, obj = _get_class(sub_group)
                if obj is None:
                    continue
                
                # Build state dictionary from attributes, variables, and subgroups
                sub_state = {}
                sub_state = _get_attributes(sub_state, sub_group)
                sub_state = _get_variables(sub_state, sub_group, f"{group_name}.{sub_name}")
                sub_state = _get_subgroups(sub_state, sub_group, f"{group_name}.{sub_name}")

                # Normalize NumPy scalar types and NaN values
                sub_state = _normalize_items(sub_state)

                # Reconstruct object using __setstate__
                try:
                    obj.__setstate__(sub_state)
                except Exception as e:
                    print(f"⚠️ Failed to set state for '{group_name}.{sub_name}': {e}")
                    continue
                
                # Normalize loaded attributes
                _normalize_loaded_attributes(obj)

                # Attach reconstructed object to state
                state[sub_name] = obj

            elif "__IS_DICT__" in sub_group.ncattrs(): # If subgroup is a dictionary (marked by special attribute)

                # Build state dictionary from attributes, variables, and subgroups
                sub_state = {}
                sub_state = _get_attributes(sub_state, sub_group)
                sub_state = _get_variables(sub_state, sub_group, f"{group_name}.{sub_name}")
                sub_state = _get_subgroups(sub_state, sub_group, f"{group_name}.{sub_name}")

                # Normalize NumPy scalar types and NaN values
                sub_state = _normalize_items(sub_state)
                
                # Attach reconstructed object to state
                state[sub_name] = sub_state
            
            else:
                print(f"⚠️ No classtype or __IS_DICT__ attribute found for {group_name}.{sub_name}. Unexpected group type. This subgroup will be skipped.")

        return state

    # Helper function to retrieve classtype and create new instance object
    def _get_class(group):
        classtype = group.getncattr("classtype")
        obj = model.classes.class_registry.create_instance(classtype)
        return classtype, obj

    # Helper function to recursively normalise items loaded from NetCDF
    def _normalize_items(obj):
        """
        Recursively normalize items loaded from a NetCDF-derived state.

        This function ensures consistency between NumPy-derived types and native
        Python types after loading a model from NetCDF. It traverses nested containers
        and applies the following conversions:

        - NumPy scalar types (e.g., ``np.int64``, ``np.float64``, ``np.bool_``) are
        converted to native Python scalars using ``.item()``.
        - Floating-point NaN values are normalized to ``np.nan`` for consistency.
        - Dictionaries, lists, and tuples are processed recursively.
        - NumPy arrays are preserved, with floating-point NaNs normalized in-place.
        - String values "True" and "False" are converted to integer 1 and 0, respectively.

        Parameters
        ----------
        obj : any
            The object or container to normalize. Can be a scalar, NumPy scalar,
            NumPy array, dictionary, list, tuple, or any nested combination of these.

        Returns
        -------
        any
            The normalized object with consistent Python-native scalar types and
            recursively processed container elements.

        Notes
        -----
        - This function is typically applied to raw state dictionaries before calling
        ``__setstate__`` on model objects.
        - Ensures that NetCDF-loaded NumPy scalar types do not propagate into model
        attributes or nested dictionaries, preventing issues with type mismatches.
        - Floating NaNs are converted in arrays and scalars to maintain consistent
        representation across platforms and Python versions.
        """

        if isinstance(obj, dict):
            return {k: _normalize_items(v) for k, v in obj.items()}
        
        elif isinstance(obj, list):
            return [_normalize_items(item) for item in obj]
        
        elif isinstance(obj, tuple):
            return tuple(_normalize_items(item) for item in obj)
        
        elif isinstance(obj, np.ndarray):
            if np.issubdtype(obj.dtype, np.floating):
                obj = np.where(np.isnan(obj), np.nan, obj)
            return obj
        
        elif isinstance(obj, float) and math.isnan(obj):
            return np.nan
        
        elif isinstance(obj, np.generic):
            return obj.item()
        
        elif isinstance(obj, str):
            if obj == "True":
                return 1
            elif obj == "False":
                return 0
            else:
                return obj
            
        else:
            return obj
        
    def _normalize_loaded_attributes(obj):
        """
        Normalize a loaded model object by converting data types for consistency.
        
        This function performs post-loading normalization on model objects to ensure
        data types are consistent with Python conventions. It handles various data
        type conversions that may be necessary after loading from NetCDF format.
        
        Parameters
        ----------
        obj : object
            The model object to normalize. Must have a __dict__ attribute containing
            the attributes to be normalized.
        
        Notes
        -----
        The function performs the following normalizations:
        
        - NumPy integers are converted to Python int for consistency
        - 1D object arrays containing strings are converted to Python lists
        - Legacy character arrays are converted to lists of strings:
          
          - 1D char arrays become single-element lists: ['string']
          - 2D char arrays (MATLAB-style) become lists of strings
          
        - Nested objects with __dict__ attributes are recursively processed
        
        The function modifies the object in-place by updating its attributes
        using setattr().
        """
        
        ## Helper function to unpack MATLAB-style 2D char arrays
        def _unpack_char_cell(char_arr):
            """
            Convert MATLAB-style 2D char array (num_strings x max_len) to list of Python strings
            """
            num_strings, max_len = char_arr.shape
            str_list = []
            for i in range(num_strings):
                row = char_arr[i, :]
                # decode bytes if needed
                if row.dtype.kind == 'S':
                    s = b"".join(row.astype('S1')).decode('utf-8').rstrip()
                else:
                    s = "".join(row).rstrip()
                if s:
                    str_list.append(s)
            return str_list

        ## Iterate through all attributes of the object
        for attr_name, value in vars(obj).items():

            ### Convert NumPy integers to Python integers
            if isinstance(value, np.integer):
                setattr(obj, attr_name, int(value))

            ### Convert 1D object arrays to Python lists
            elif isinstance(value, np.ndarray) and value.dtype == object and value.ndim == 1:
                setattr(obj, attr_name, value.tolist())

            ### Convert legacy Char arrays to lists of strings
            elif isinstance(value, np.ndarray) and value.dtype.kind in ['S','U']:

                if value.ndim == 2:
                    #### MATLAB-style 2D char array: convert to list of strings
                    str_list = _unpack_char_cell(value)
                    setattr(obj, attr_name, str_list)

                elif value.ndim == 1:
                    #### 1D char array: single string, put in a list
                    s = b"".join(value.astype('S1')).decode('utf-8') if value.dtype.kind == 'S' else "".join(value)
                    setattr(obj, attr_name, [s])

            ### Recursively normalize nested objects
            elif hasattr(value, "__dict__"):
                _normalize_loaded_attributes(value)

    # Initialise empty model class
    md = model.Model()

    # Open the model netcdf file
    with nc.Dataset(path, 'r') as ds:

        ## Iterate through all top-level groups in the NetCDF file...
        for grp_name in ds.groups:
            grp = ds.groups[grp_name]

            ## --------------------------------------------------------
            ## Process the 'results' group
            ## - 'results' doesn't have a classtype attribute, but it contains
            ## various subgroups, like 'TransientSolution', 'StressbalanceSolution' etc.
            ## --------------------------------------------------------

            if grp_name == "results":

                ## Process indivdiual subgroups...
                for sub_grp_name, sub_grp in grp.groups.items():
                    print(f"ℹ️ Processing results group: {sub_grp_name}")

                    ## Check that a valid classtype exists:
                    if "classtype" in sub_grp.ncattrs():

                        ## Get the classtype for the subgroup & create new instance
                        classtype, obj = _get_class(sub_grp)
                        # If obj is None, carry on (a warning is printed by create_instance in get_class)
                        if obj is None:
                            continue

                        ## Create empty state
                        state = {}

                        ## Get scalar attributes (those that are not stored as variables) and add to state
                        state = _get_attributes(state, sub_grp)

                        ## Get variables
                        state = _get_variables(state, sub_grp, sub_grp_name)

                        ## Get nested groups
                        state = _get_subgroups(state, sub_grp, sub_grp_name)

                        ## Convert all NaN values to np.nan
                        state = _normalize_items(state)

                        ## Set the state for the model class
                        try:
                            obj.__setstate__(state)
                        except Exception as e:
                            print(f"⚠️ Failed to set state for '{sub_grp_name}': {e}")
                            continue

                        ## Rebuild the solution from the stored step: expand collapsed steps (TransientSolution, and other
                        ## multi-step solutions), wrap a single step, as loading ISSM output gives results.solution objects
                        if isinstance(obj, model.classes.results.solutionstep):
                            layout = sub_grp.getncattr("__RESULTS_LAYOUT__") if "__RESULTS_LAYOUT__" in sub_grp.ncattrs() else None
                            if sub_grp_name == "TransientSolution" or layout == "collapsed":
                                obj = _expand_step_to_solution(obj)
                            elif layout == "single_step":
                                _normalize_loaded_attributes(obj)
                                obj = model.classes.results.solution([obj])

                        ## Normalize data types
                        _normalize_loaded_attributes(obj)

                        ## Assign the object to the model                        
                        setattr(md.results, sub_grp_name, obj)

                    else:
                        print(f"⚠️️ classtype does not exist for group {grp_name}. Skipping...")
                        continue

            else:
                ## --------------------------------------------------------
                ## Process other model groups
                ## --------------------------------------------------------

                ## Check that a valid classtype exists:
                if "classtype" in grp.ncattrs():
                    ## Get the classtype for the group & create new instance
                    classtype, obj = _get_class(grp)

                    # If obj is None, carry on (a warning is printed by create_instance in get_class)
                    if obj is None:
                        continue

                    ## Create empty state
                    state = {}

                    ## Get scalar attributes (those that are not stored as variables) and add to state
                    state = _get_attributes(state, grp)

                    ## Get variables
                    state = _get_variables(state, grp, grp_name)

                    ## Get nested groups
                    state = _get_subgroups(state, grp, grp_name)

                    ## Convert all NaN values to np.nan
                    state = _normalize_items(state)

                    ## Set the state for the model class
                    try:
                        obj.__setstate__(state)
                    except Exception as e:
                        print(f"⚠️ Failed to set state for '{grp_name}': {e}")
                        continue

                    ## Normalize data types
                    _normalize_loaded_attributes(obj)

                    ## Assign the object to the model (e.g., md.mesh)
                    setattr(md, grp_name, obj)

                else:
                    print(f"⚠️️ classtype does not exist for group {grp_name}. Skipping...")
                    continue

    return md


def _numeric_list_type(values):
    """
    Return 'bool', 'int' or 'float' if every element of a list is a number of that kind, else None.

    Used by save_model so that lists such as md.inversion.cost_functions = [101, 501] are written as
    numbers (and read back as a list of numbers) rather than as strings.
    """
    if not values:
        return None
    if all(isinstance(v, (bool, np.bool_)) for v in values):
        return 'bool'
    if any(isinstance(v, (bool, np.bool_)) for v in values):
        return None
    if all(isinstance(v, (int, np.integer)) for v in values):
        return 'int'
    if all(isinstance(v, (int, float, np.integer, np.floating)) for v in values):
        return 'float'
    return None

def save_model(md, path, verbose = 0):
    """
    Save an ISSM model to a NetCDF file.

    This function serializes an ISSM model and all its components into a
    NetCDF4 file, preserving the complete model state for later reconstruction.
    It supports nested objects, dictionaries, arrays, lists, scalars, and
    NumPy scalar types. Boolean values are converted to integers, and object
    arrays or string arrays are appropriately converted for NetCDF storage.

    Parameters
    ----------
    md : model.Model
        The ISSM model object to be saved, including components such as mesh,
        geometry, materials, boundary conditions, and results.
    path : str
        Path to the output NetCDF file where the model will be written.
    verbose : int, optional
        Verbosity level for warnings (default is 0). If >0, warnings are printed
        for skipped attributes, None values, or unsupported types.

    Raises
    ------
    OSError
        If the output file cannot be created or written to.
    ValueError
        If the model contains unregistered classes that cannot be serialized.

    Notes
    -----
    - Handles Python scalar types (``int``, ``float``, ``str``, ``bool``) and NumPy scalar types
      (``np.int32``, ``np.int64``, ``np.float32``, ``np.float64``, etc.).
    - Handles 1D and 2D string arrays (including MATLAB-style char arrays) and object arrays.
    - Empty lists are stored as the special string `"__EMPTY_LIST__"`.
    - Lists of numbers (e.g. ``md.inversion.cost_functions``) are stored as numeric variables tagged with
      a ``__LIST_TYPE__`` attribute, so that :func:`load_model` returns them as lists of numbers. Other
      lists are stored as strings.
    - Nested dictionaries and OrderedDicts are serialized recursively into NetCDF groups.
    - Nested objects with `__getstate__()` or `__dict__` are serialized recursively.
    - The 'results' attribute is treated specially:
        - `TransientSolution` (and any other multi-step solution) is collapsed to a single step for storage.
        - A single-step solution (e.g. `StressbalanceSolution`) is stored as that step.
        - `load_model` rebuilds both as :class:`results.solution` objects (``__RESULTS_LAYOUT__`` attribute).
    - Compression (`zlib=True`) is enabled for numeric variables; string arrays are uncompressed.
    - Any attribute that cannot be serialized is skipped, with a warning printed if `verbose > 0`.

    See Also
    --------
    load_model : Load an ISSM model from NetCDF format.

    Examples
    --------
    >>> save_model(md, "my_model.nc", verbose=1)
    """

    # Helper function to convert character array to string for NetCDF writing
    def _char_array_to_strings(arr):
        arr = np.asarray(arr)  # Ensure it's a NumPy array
        if arr.ndim == 1:
            # Convert 1D string to single byte string array
            return np.array(["".join(arr.astype(str))], dtype='S')
        elif arr.ndim == 2:
            # Convert 2D strings to multiple byte string array
            return np.array(["".join(row.astype(str)) for row in arr], dtype='S')
        else:
            raise ValueError("Input must be a 1D or 2D char array with dtype='S1'")
    
    # Helper function to handle serialisation of scalar values
    def _serialize_scalars(value, group, attr_name):
        if isinstance(value, (int, float, str, bool)) or np.isscalar(value):
            ## If it's a boolean, convert to int for NetCDF writing
            if isinstance(value, (bool)):
                value = int(value)
            ## Convert NumPy scalars to native Python types
            elif isinstance(value, np.generic):
                value = value.item()
            group.setncattr(attr_name, value)
            return True
        return False
    
    # Helper function to handle serialisation of arrays and lists
    def _serialize_arrays_lists(value, group, attr_name):
        # Handle arrays and lists (convert lists to arrays)
        if isinstance(value, np.ndarray) or isinstance(value, list):

            # Handle empty lists by writing a special string (since NetCDF can't store empty arrays)
            if isinstance(value, list) and len(value) == 0:
                # Handle empty list case
                group.setncattr(attr_name, "__EMPTY_LIST__")
                return True
            
            # If it's a list, convert to an array. Lists of numbers keep their numeric type (tagged so that
            # load_model returns a list again); other lists are stored as strings.
            list_type = None
            if isinstance(value, list):
                list_type = _numeric_list_type(value)
                if list_type == 'bool':
                    value = np.array(value, dtype = np.int8)
                elif list_type is not None:
                    value = np.array(value)
                else:
                    value = np.array(value, dtype='S')
            # Otherwise, check the array type
            else:
                # If it's an object array, convert to a string array (object arrays can't be written to NetCDF)
                if value.dtype == object:
                    value = np.array(value, dtype='S')
                # Special handling for 'S1' datatype (these come from NetCDF Char variables when output from MATLAB)
                elif value.dtype.kind == 'S':
                    value = _char_array_to_strings(value)
                else:
                    value = value

            # Handle the dimensions -- define a name from the size. If it doesn't already exist, create it.
            dim_names = []
            for i, size in enumerate(value.shape):
                dim_name = f"dim_{i}_{size}"
                if dim_name not in defined_dimensions:
                    ds.createDimension(dim_name, size)
                    defined_dimensions[dim_name] = size
                dim_names.append(dim_name)

            # Create variable.
            # If it's a string array, turn off zlib compression
            if value.dtype.kind == 'S':
                var = group.createVariable(attr_name, value.dtype, dimensions=dim_names, zlib=False)
            else:
                var = group.createVariable(attr_name, value.dtype, dimensions=dim_names, zlib=True)

            ## Add data to variable
            var[:] = value
            if list_type is not None:
                var.setncattr("__LIST_TYPE__", list_type)

            return True
        return False
    
    # Helper function to handle serialisation of dictionaries (including OrderedDicts)
    def _serialize_dict(dict, group, attr_name):
        group.setncattr("__IS_DICT__", 1) # Mark this group as a dictionary for correct deserialization later

        for key, value in dict.items():
            key_name = str(key)

            ## Handle scalars
            if _serialize_scalars(value, group, key_name):
                continue
            
            ## Handle arrays and lists
            if _serialize_arrays_lists(value, group, key_name):
                continue
            
            ## Handle nested dicts / OrderedDicts
            if isinstance(value, collections.abc.Mapping):
                sub_group = group.createGroup(key_name)
                _serialize_dict(value, sub_group, key_name)
                continue

            ## Handle nested objects
            if hasattr(value, '__getstate__') or hasattr(value, '__dict__'):
                sub_group = group.createGroup(key_name)
                _serialize_object(value, sub_group, key_name)
                continue

            if value is None:
                if verbose > 0:
                    print(f"⚠️  {attr_name}.{key_name} is NoneType. This will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")
                continue

            print(f"⚠️  Skipping unsupported field in dictionary: {attr_name}.{key_name} ({type(value).__name__}). This will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")
    
    # Helper function to serialize an object's state
    def _serialize_object(obj, group, path = ''):
        """
        Serializes an object's state, including nested objects.
        """
        
        # If the object is None, skip it.
        if obj is None:
            print(f"⚠️  {path} is NoneType. This will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")
            return
        
        ## Attach class type metadata on the group (but only if it's not a Mapping, since we want to treat those as dicts, not classes, even if they have a classtype)
        if not isinstance(obj, collections.abc.Mapping):
            try:
                class_name = _get_registered_name(obj)
                group.setncattr("classtype", class_name)
            except Exception:
                    if verbose > 0:
                        print(f"⚠️  Failed to get registered class name for {path}. This object will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")

        # Get state from the object
        state = None
        if hasattr(obj, '__getstate__'):
            state = obj.__getstate__()
        elif hasattr(obj, '__dict__'):
            state = obj.__dict__

        ## Is state is still None (failed above conditions), or not a dictionary, skip it
        if state is None or not isinstance(state, dict):
            if verbose > 0:
                print(f"⚠️  {path} is NoneType or not a dictionary. This will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")
            return

        ## For each item, write attributes and variables...
        for attr_name, value in state.items():

            # Build path of item
            full_path = f"{path}.{attr_name}" if path else attr_name

            # Handle scalars
            if _serialize_scalars(value, group, attr_name):
                continue

            # Handle arrays and lists
            if _serialize_arrays_lists(value, group, attr_name):
                continue

            # Handle nested dict / OrderedDict
            if isinstance(value, collections.abc.Mapping):
                nested_group = group.createGroup(attr_name)
                _serialize_dict(value, nested_group, attr_name)
                continue

            # Handle nested objects
            if hasattr(value, '__getstate__') or hasattr(value, '__dict__'):
                nested_group = group.createGroup(attr_name)
                _serialize_object(value, nested_group, full_path)
                continue
                
            # None / unsupported
            if value is None:
                if verbose > 0:
                 print(f"⚠️  {full_path} is NoneType. This will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")
                continue
            
            print(f"⚠️  Skipping unsupported field: {full_path} ({type(value).__name__}). This will be skipped from saving and re-initialised (default) when re-loading the NetCDF file.")
            
    def _get_registered_name(obj):
        classname = obj.__class__
        matching_keys = [k for k, v in model.classes.class_registry.CLASS_REGISTRY.items() if v is classname]
        if not matching_keys:
            raise ValueError(f"Class {classname} is not registered.")
        registered_name = min(matching_keys, key=len)
        return registered_name

    # Create the NetCDF file
    with nc.Dataset(path, 'w', format='NETCDF4') as ds:

        ## Initialise dictionary to track existing dimension sizes & names
        defined_dimensions = {}

        ## Loop through model attributes (top-level groups)
        for name, obj in vars(md).items():
            ## Handle 'results' group specially
            if name == "results":
                results_group = ds.createGroup("results")

                ## Loop through each solution type in md.results
                for solution_name, solution_obj in vars(md.results).items():
                    if solution_obj is None:
                        print(f"⚠️  Skipping solution type: {solution_name})")
                        continue

                    ## Create subgroup for this solution (e.g., TransientSolution)
                    solution_group = results_group.createGroup(solution_name)

                    ## Write solutions through their steps (a solution's own state is a list of step objects plus a cache).
                    ## TransientSolution and other multi-step solutions are collapsed to a single step (fields stacked
                    ## over time); a single-step solution (e.g. StressbalanceSolution) writes its step directly.
                    if isinstance(solution_obj, model.classes.results.solution):
                        steps = solution_obj.steps or []
                        if solution_name == "TransientSolution" or len(steps) != 1:
                            solution_obj = _collapse_solution_to_step(solution_obj)
                            solution_group.setncattr("__RESULTS_LAYOUT__", "collapsed")
                        else:
                            solution_obj = steps[0]
                            solution_group.setncattr("__RESULTS_LAYOUT__", "single_step")

                    _serialize_object(solution_obj, solution_group, solution_name)

            else:
                ## For regular model components (e.g., mesh, materials, geometry)
                if obj is None:
                    continue

                ## Create group for the model component
                group = ds.createGroup(name)

                ## Serialize the component state
                _serialize_object(obj, group, name)

def _collapse_solution_to_step(solution):
    """
    Collapse a solution object with multiple timesteps into a single solutionstep for NetCDF storage.
    
    This function combines multiple solutionstep objects from a solution into a single
    solutionstep object with time-stacked arrays and consolidated metadata. This is used
    to efficiently store transient solutions in NetCDF format by reducing the complexity
    of nested timestep structures.
    
    Parameters
    ----------
    solution : model.classes.results.solution
        A solution object containing a list of solutionstep instances, one for each
        timestep, with individual arrays and metadata that need to be consolidated.
    
    Returns
    -------
    model.classes.results.solutionstep
        A collapsed solutionstep object containing time-stacked arrays and metadata
        from all timesteps, suitable for NetCDF storage.
    
    Notes
    -----
    - Arrays from individual timesteps are stacked along axis 0 (time dimension)
    - Time and step metadata are collected into arrays
    - Scalar values that are consistent across timesteps are stored as single values
    - Arrays with consistent shapes across timesteps are stacked into higher-dimensional arrays
    - Inconsistent data falls back to list storage
    - Empty solutions return an empty solutionstep
    - This function is the inverse operation of `_expand_step_to_solution`
    
    See Also
    --------
    _expand_step_to_solution : The inverse operation that expands a collapsed 
        solutionstep back into a solution with multiple timesteps
    """
    
    # Create empty solutionstep
    step = model.classes.results.solutionstep()
    steps = solution.steps or []

    # Skip if there are no steps
    if not steps:
        return step

    # Collect all fields across all steps
    all_fields = set()
    for s in steps:
        all_fields.update(s.__dict__.keys())

    # Loop over all fields and consolidate
    for field in sorted(all_fields):
        values = [getattr(s, field, None) for s in steps]
        non_none = [v for v in values if v is not None]

        # Skip if all values are none
        if not non_none:
            continue

        # Handle time and steps
        if field.lower() in ['time', 'step']:
            arr = np.array(non_none, dtype = float if field.lower() == 'time' else int)
            setattr(step, field, arr)
            continue

        # Handle single consistent scalar value
        if len(non_none) == 1:
            setattr(step, field, non_none[0])
            continue

        # Handle arrays with consistent shapes
        if all(isinstance(v, np.ndarray) for v in non_none):
            shapes = {v.shape for v in non_none}
            if len(shapes) == 1:
                stacked = np.stack(non_none, axis=0)
                setattr(step, field, stacked.squeeze())
                continue

        # Fallback: store as list
        setattr(step, field, values)

    return step

def _expand_step_to_solution(step_obj):
    """
    Expand a collapsed solutionstep back into a solution object with multiple timesteps.
    
    This function reverses the collapse operation performed by `_collapse_solution_to_step`,
    converting a single solutionstep object (with time-stacked arrays) back into a solution
    object containing a list of individual solutionstep instances for each timestep.
    
    Parameters
    ----------
    step_obj : model.classes.results.solutionstep
        A collapsed solutionstep object containing time-stacked arrays and metadata
        from multiple timesteps that were previously collapsed for NetCDF storage.
    
    Returns
    -------
    model.classes.results.solution
        A solution object containing a list of solutionstep instances, one for each
        timestep, with arrays split along the time axis and metadata appropriately 
        distributed.
    
    Notes
    -----
    - Time-varying arrays are split along axis 0 (time dimension)
    - Scalar values are propagated to all timesteps, except for metadata fields
      like 'SolutionType' which are assigned only to the first timestep
    - Arrays with singleton dimensions are flattened to match original format
    - If no time information is available, creates a single-timestep solution
    - This function is the inverse operation of `_collapse_solution_to_step`
    
    See Also
    --------
    _collapse_solution_to_step : The inverse operation that collapses multiple 
        timesteps into a single solutionstep for NetCDF storage
    """

    # Determine number of timesteps
    nt = None
    if hasattr(step_obj, 'time'):
        if isinstance(step_obj.time, (np.ndarray, list)):
            nt = len(step_obj.time)
        else:
            # Scalar time -- single step
            nt = 1
    else:
        # Fallback: find first array with first dimension >= 1
        for v in step_obj.__dict__.values():
            if isinstance(v, np.ndarray) and v.ndim >= 1:
                nt = v.shape[0]
                break

    if nt is None:
        # No time dimension -- set on step
        nt = 1

    # Create empty solution and steps
    sol = model.classes.results.solution([])
    sol.steps = [model.classes.results.solutionstep() for _ in range(nt)]

    # Loop over all fields in step_obj
    for field, value in step_obj.__dict__.items():
        if value is None:
            continue

        # Handle time / step fields
        if field.lower() in ['time', 'step']:
            if isinstance(value, (np.ndarray, list)):
                for t in range(nt):
                    val = value[t]
                    # Flatten single arrays
                    if isinstance(val, np.ndarray) and val.shape == (1,):
                        val = val[0]
                    sol.steps[t].__dict__[field] = val
            else:
                # Single value -- assign to first step
                sol.steps[0].__dict__[field] = value
            continue

        # Handle arrays of shape (nt, ...)
        if isinstance(value, np.ndarray):
            if value.shape[0] == nt:
                for t in range(nt):
                    val_t = value[t]
                    # Flatten single dimensions (0D arrays or [1,] arrays)
                    if isinstance(val_t, np.ndarray):
                        if val_t.ndim == 0:
                            val_t = val_t.item()
                        elif val_t.shape == (1,):
                            val_t = val_t[0]
                    sol.steps[t].__dict__[field] = val_t
                continue

        # Handle lists of length nt
        if isinstance(value, list) and len(value) == nt:
            for t in range(nt):
                val_t = value[t]
                # Flatten single arrays
                if isinstance(val_t, np.ndarray) and val_t.shape == (1,):
                    val_t = val_t[0]
                sol.steps[t].__dict__[field] = val_t
            continue

        # Handle scalar values
        if isinstance(value, (int, float, str, bool)):
            # Metadata like SolutionType: assign only to first step
            if field.lower() == 'solutiontype':
                sol.steps[0].__dict__[field] = value
            else:
                for t in range(nt):
                    sol.steps[t].__dict__[field] = value
            continue

        # Fallback: assign entire value to first step
        sol.steps[0].__dict__[field] = value

    return sol

def _mesh_2d_view(md):
    """The 2D (base) mesh of an extruded model, in the form grid_model_field expects."""
    return types.SimpleNamespace(mesh = types.SimpleNamespace(x = md.mesh.x2d,
                                                              y = md.mesh.y2d,
                                                              elements = md.mesh.elements2d,
                                                              numberofvertices = md.mesh.numberofvertices2d,
                                                              numberofelements = md.mesh.numberofelements2d))

def _field_to_2d(md, field, layer = None):
    """
    Reduce a field on a 3D mesh to the 2D mesh.

    ``field`` is a vertex or element field, either static (n,) or with one row per time step (nt, n);
    anything else (scalars, scalar time series) is returned unchanged. ``layer`` is 'base' (default),
    'surface', 'depth_average' or a layer number (1 = base).
    """
    if layer is None or (isinstance(layer, float) and np.isnan(layer)) or (isinstance(layer, str) and not layer.strip()):
        layer = 'base'
    if isinstance(layer, str):
        layer = layer.strip().lower()

    sizes = (md.mesh.numberofvertices, md.mesh.numberofelements)

    def reduce(values):
        on_elements = values.shape[0] == md.mesh.numberofelements
        nlayers = md.mesh.numberoflayers - 1 if on_elements else md.mesh.numberoflayers
        if layer == 'depth_average':
            return model.mesh.depth_average(md, values)
        if layer == 'base':
            k = 1
        elif layer == 'surface':
            k = nlayers
        else:
            try:
                k = int(float(layer))
            except (TypeError, ValueError):
                raise ValueError(f"export_gridded_model: issmLayer must be 'base', 'surface', 'depth_average' or a layer number, got {layer!r}.")
            if not 1 <= k <= nlayers:
                raise ValueError(f"export_gridded_model: issmLayer {k} is outside 1-{nlayers} for this {'element' if on_elements else 'vertex'} field.")
        return model.mesh._project_2d(md, values, k)

    if field.ndim == 1 and field.shape[0] in sizes:
        return reduce(field)
    if field.ndim == 2 and field.shape[1] in sizes:
        return np.stack([reduce(values) for values in field])
    return field

def _variable_type(row):
    """'FL' for flux variables, 'ST' (state, the default) otherwise, from the optional outputVariableType column."""
    kind = row.get('outputVariableType')
    if isinstance(kind, str) and kind.strip().upper() in ('FL', 'FLUX'):
        return 'FL'
    return 'ST'

def _time_bins(model_time, interval):
    """Group output times into intervals ((k - 1) * interval, k * interval]; keep intervals that contain an output."""
    if interval is None or not np.isfinite(interval) or interval <= 0:
        raise ValueError(f'export_gridded_model: output_interval must be a positive number of years, got {interval}.')
    index = np.ceil(model_time / interval - 1e-9)  # tolerance so that e.g. 0.9999999999 yr falls in (0, 1]
    keys = np.unique(index)
    return {'index': index, 'keys': keys, 'start': (keys - 1) * interval, 'end': keys * interval}

def _aggregate_in_time(values, model_time, bins, kind, start_time = None):
    """
    Aggregate values with one entry (or row) per model output time into the intervals of ``bins``.

    State variables ('ST') take the last output in each interval. Flux variables ('FL') take the mean,
    weighted by the length of each model step (from the previous output, or from ``start_time`` for the
    first one).
    """
    values = np.asarray(values, dtype = float)
    if len(model_time) > 1:
        first_step = model_time[1] - model_time[0]
    else:
        first_step = 1.
    if start_time is not None and np.isfinite(start_time) and start_time < model_time[0]:
        first_previous = start_time
    else:
        first_previous = model_time[0] - first_step
    step_length = model_time - np.concatenate(([first_previous], model_time[:-1]))

    aggregated = []
    for key in bins['keys']:
        members = np.where(bins['index'] == key)[0]
        if kind == 'FL':
            weights = step_length[members]
            aggregated.append(np.tensordot(weights, values[members], axes = (0, 0)) / weights.sum())
        else:
            aggregated.append(values[members[np.argmax(model_time[members])]])
    return np.array(aggregated)

def export_gridded_model(md,
                         out_file,
                         grid_x,
                         grid_y,
                         variable_map = None,
                         method = 'linear',
                         domain_mask = None,
                         fill_value = np.nan,
                         output_interval = None):
    """
    Export gridded model variables to a NetCDF file based on a variable mapping specification.

    This function interpolates ISSM model output variables onto a regular 2D grid and writes the
    results to a NetCDF file. Variables are defined in a variable map which specifies the
    desired output name, source location in the model, and optional unit conversions.

    Parameters
    ----------
    md : object
        The ISSM model object containing simulation results and mesh information.
    out_file : str
        Path to the output NetCDF file.
    grid_x : ndarray
        2D array of X coordinates for the regular grid.
    grid_y : ndarray
        2D array of Y coordinates for the regular grid.
    variable_map : str or pd.DataFrame, optional
        Custom variable mapping specification. If a string, it should be the path to a CSV file
        mapping model variables to output variable names and metadata. If a DataFrame, it should
        contain the same columns as the CSV file. If not provided, a default variable map will
        be used located in `../assets/default_variable_map.csv` relative to this script.
    method : str, optional
        Interpolation method used to grid model data. Specific variables override this option.
        Options are `'linear'`, `'nearest'`, etc. Default is `'linear'`.
    domain_mask : ndarray, optional
        A boolean or numerical mask to apply to the output grid. If provided, values outside
        the domain are masked or set to `fill_value`.
    fill_value : float, optional
        Value to use for missing or masked data in the NetCDF output. Default is `np.nan`.
    output_interval : float, optional
        Aggregate transient output into intervals of this length [yr] (e.g. ``1`` for the yearly output the
        ISMIP6 data request asks for). Each interval ``((k - 1) * output_interval, k * output_interval]`` is
        written at its end time, with its bounds in ``time_bounds``. State variables (``outputVariableType``
        ``ST``, the default) take the last model output in the interval; flux variables (``FL``) take the
        mean over the interval, weighted by the length of each model step (a step is assigned to the interval
        containing its end time). Only intervals containing at least one model output are written. Default is
        None: every model output time is written as is.

    Raises
    ------
    FileNotFoundError
        If the variable map CSV file does not exist.
    ValueError
        If the variable map file contains duplicate output variable names.
    Exception
        If any unexpected error occurs during export. The output file is removed in this case.

    Notes
    -----
    - Supports both static and time-dependent model fields.
    - Handles custom unit conversions as defined in the variable map.
    - Includes ISMIP-specific variable logic where applicable.
    - Output NetCDF will contain `grid_x`, `grid_y`, and optionally `time` dimensions.
    - 3D models are supported: each field is reduced to the 2D mesh before gridding, according to the
      optional ``issmLayer`` column of the variable map: ``base`` (default when blank, as used by
      ``Model.collapse``), ``surface``, ``depth_average``, or a layer number (1 = base). For element
      fields, ``surface`` is the top element layer.
    - The optional ``outputVariableType`` column (``ST`` or ``FL``) selects how ``output_interval``
      aggregates each variable. Variable maps without these columns behave as before.

    """

    ## Define list of variable to force nearest-neighbour interpolation
    nn_interp_list = ['ice_levelset', 'ocean_levelset', 'MaskOceanLevelset', 'MaskIceLevelset']

    ## Get variable map
    # If not defined, use default map in ../files
    if variable_map is None:
        variable_map = os.path.join(os.path.dirname(__file__), '../assets/default_variable_map.csv')
        variable_map = os.path.abspath(variable_map)

    # If it's a string, read the CSV file
    if isinstance(variable_map, str):
        if not os.path.exists(variable_map):
            raise FileNotFoundError(f"export_gridded_model: Variable map file {variable_map} does not exist.")
        
        # Read the variable map CSV file
        var_map = pd.read_csv(variable_map)
    
    # If it's a DataFrame, use it directly
    elif isinstance(variable_map, pd.DataFrame):
        var_map = variable_map

    ## Error Checks
    # Check that all outputVariableNames are unique
    if any(var_map['outputVariableName'].duplicated()):
        raise ValueError(f"export_gridded_model: Duplicate outputVariableName found in {variable_map}.")

    ## Wrap in try so that file can be removed if any error occurs allowing easy re-try
    try:
        ## Create NetCDF file & dimensions
        ny, nx = grid_x.shape
        nc_file = nc.Dataset(out_file, 'w', format = 'NETCDF4')
        nc_file.createDimension('grid_x', nx)
        nc_file.createDimension('grid_y', ny)
        # Add variables
        var_x = nc_file.createVariable('grid_x', 'f4', ('grid_x'), fill_value=fill_value)
        var_y = nc_file.createVariable('grid_y', 'f4', ('grid_y'), fill_value=fill_value)
        var_x[:] = grid_x[0,:]
        var_y[:] = grid_y[:,0]

        # If TransientSolution is in the request and exists in the model, create the time dimension
        model_time = time_bins = None
        if 'TransientSolution' in var_map['issmModelSubgroup'].values and tools.general.has_nested_attr(md, 'results', 'TransientSolution'):
            model_time = np.atleast_1d(np.asarray(getattr(md.results.TransientSolution, 'time'), dtype = float))
            if output_interval is None:
                out_time = model_time
            else:
                time_bins = _time_bins(model_time, output_interval)
                out_time = time_bins['end']
            nc_file.createDimension('time', len(out_time))
            var_time = nc_file.createVariable('time', 'f4', ('time'), fill_value=fill_value)
            var_time[:] = out_time
            if time_bins is not None:
                nc_file.createDimension('bnds', 2)
                var_bounds = nc_file.createVariable('time_bounds', 'f4', ('time', 'bnds'))
                var_bounds[:] = np.column_stack((time_bins['start'], time_bins['end']))
                var_time.bounds = 'time_bounds'

        # 3D models are gridded on the 2D mesh, after reducing each field to it
        is3d = md.mesh.domain_type().lower() == '3d'
        md_grid = _mesh_2d_view(md) if is3d else md
        mesh_sizes = (md_grid.mesh.numberofvertices, md_grid.mesh.numberofelements)

        ## Loop over each row of the var_map dataframe.
        for _, row in var_map.iterrows():

            ## Extract relevant group / sub-group / variable information
            issm_group = row['issmModelGroup']
            issm_subgroup = row['issmModelSubgroup']
            issm_variable = row['issmVariableName']

            ## Check for ISMIP6 specific requirements
            if issm_group == 'ISMIP6':

                # Try to get variable
                ismip_variable = row['outputVariableName']
                variable = analysis.ismip.get_ismip_variable(md, ismip_variable)

                # If ISMIP specific requirements were not met, continue
                if variable is None:
                    continue
                else:
                    print(f"Computing ISMIP6 Variable: \033[1m{ismip_variable}\033[0m")

            ## Otherwise, try to get the variable directly from the model
            else:
                ## Check that issm_group exists in the model. If not, continue
                if not hasattr(md, issm_group):
                    print(f"The following group is missing and will be skipped: \033[1m{issm_group}\033[0m")
                    continue

                ## Extract the issm_group
                group = getattr(md, issm_group)

                ## Check that issm_subgroup exists. If not, continue
                if pd.isnull(issm_subgroup):

                    ## If no subgroup is defined, it's not a nested result. Use the parent group
                    sub_group = group
                else:
                    if not hasattr(group, issm_subgroup):
                        print(f"\033[1m{issm_group}.{issm_subgroup}\033[0m is missing and will be skipped.")
                        continue

                    ## Extract the issm_subgroup
                    sub_group = getattr(group, issm_subgroup)

                ## Check that the variable exists
                if not hasattr(sub_group, issm_variable):
                    print(f"\033[1m{issm_variable}\033[0m is missing in \033[1m{issm_group}.{issm_subgroup}\033[0m and will be skipped. ")
                    continue

                ## Extract the variable
                variable = getattr(sub_group, issm_variable)

                ## If the variable is empty, skip it and print a warning
                if np.isnan(variable).all() or variable.shape[0] == 0:
                    if pd.isna(issm_subgroup):
                        print(f"\033[1m{issm_variable}\033[0m is empty in \033[1m{issm_group}\033[0m and will be skipped.")
                        continue
                    else:
                        print(f"\033[1m{issm_variable}\033[0m is empty in \033[1m{issm_group}.{issm_subgroup}\033[0m and will be skipped.")
                        continue   

                ## Check if unit conversion is required
                if pd.isnull(row['issmVariableUnit']) and pd.isnull(row['outputVariableUnit']):
                    pass
                elif row['issmVariableUnit'] == row['outputVariableUnit']:
                    pass
                else:
                    variable = tools.general.convert_units(row['issmVariableUnit'], row['outputVariableUnit'], variable)


            ## ------------------------------------------------
            ## At this point, the variable exists and it should be added to the NetCDF file
            variable = np.asarray(variable)

            ## 3D models: reduce mesh fields to the 2D mesh (static or one row per time step)
            if is3d:
                variable = _field_to_2d(md, variable, row.get('issmLayer'))

            is_transient_field = model_time is not None and variable.ndim == 2 and variable.shape[0] == len(model_time)
            is_timeseries = (model_time is not None and variable.ndim == 1 and len(variable) == len(model_time)
                             and len(variable) not in mesh_sizes)

            ## Aggregate in time (on the mesh, before gridding)
            if time_bins is not None and (is_transient_field or is_timeseries):
                variable = _aggregate_in_time(variable, model_time, time_bins, _variable_type(row), getattr(getattr(md, 'timestepping', None), 'start_time', None))

            ## Gridding method: force nearest-neighbour interpolation for mask/levelset variables
            if issm_variable in nn_interp_list:
                variable_method, method_note = 'nearest', ' using NN interpolation'
            else:
                variable_method, method_note = method, ''

            ## CASE 1 - Transient 2D field
            if is_transient_field:
                print(f"Gridding: \033[1m{issm_variable}\033[0m{method_note}")
                variable_grid = model.mesh.grid_model_field(md_grid, variable, grid_x, grid_y, method = variable_method, domain_mask = domain_mask)
                ## Create variable in nc_file with t/y/x dimensions
                nc_var = nc_file.createVariable(row['outputVariableName'], 'f4', ('time', 'grid_y', 'grid_x'), fill_value = fill_value)
                nc_var[:] = variable_grid
                nc_var.long_name = row['outputVariableLongName']
                nc_var.units = row['outputVariableUnit']

            ## CASE 2 - Static 2D field (defined on vertices OR elements)
            elif variable.ndim == 1 and len(variable) in mesh_sizes:
                print(f"Gridding: \033[1m{issm_variable}\033[0m{method_note}")
                variable_grid = model.mesh.grid_model_field(md_grid, variable, grid_x, grid_y, method = variable_method, domain_mask = domain_mask)
                ## Create variable in nc_file with y/x dimensions
                nc_var = nc_file.createVariable(row['outputVariableName'], 'f4', ('grid_y', 'grid_x'), fill_value = fill_value)
                nc_var[:] = variable_grid
                nc_var.long_name = row['outputVariableLongName']
                nc_var.units = row['outputVariableUnit']

            ## CASE 3 - Timeseries
            # NOTE: time is not defined if it's not requested or doesn't exist in the model
            elif is_timeseries:
                if not issm_group == 'ISMIP6':
                    print(f"Found: \033[1m{issm_variable}\033[0m")
                ## Create variable in nc_file with t dimensions
                nc_var = nc_file.createVariable(row['outputVariableName'], 'f4', ('time'), fill_value=fill_value)
                nc_var[:] = variable
                nc_var.long_name = row['outputVariableLongName']
                nc_var.units = row['outputVariableUnit']

        nc_file.close()
        return

    ## If there is any error, remove the out_file and raise the error
    except Exception as e:
        if os.path.exists(out_file):
            os.remove(out_file)
        print(f"export_grided_model: Export failed -- {e}\n\033[91mModel not written to file.\033[0m")
        raise

def issm_scp_out(host,
                 path,
                 login,
                 port,
                 packages):
    """
    Copy files to a remote host using SCP or create symbolic links for local transfers.
    This function transfers files either by creating symbolic links (for local transfers 
    where host matches hostname) or by using the SCP protocol for remote transfers. 
    For remote transfers, it attempts standard SCP first and falls back to legacy SSH 
    options if the initial attempt fails.

    Parameters
    ----------
    host : str
        Target hostname or IP address for file transfer.
    path : str
        Destination directory path on the target host.
    login : str
        Username for authentication on the remote host.
    port : int or None
        SSH port number for connection. If None, uses default port 22.
    packages : list of str
        List of file/package names to transfer from current working directory.

    Raises
    ------
    Exception
        If SCP transfer fails after attempting both standard and legacy options.

    Warnings
    --------
    UserWarning
        When a package file does not exist and will be skipped during local transfer.

    Notes
    -----
    For local transfers (same hostname), the function:
    - Creates symbolic links in the destination path
    - Removes existing files with same names before linking
    - Skips non-existent packages with warnings
    For remote transfers, the function:
    - Attempts standard SCP first
    - Falls back to SCP with legacy SSH options (-OT) if standard fails
    - Supports custom port specification with -P flag
    Examples
    --------
    >>> # Local transfer
    >>> issm_scp_out('localhost', '/tmp/dest', 'user', None, ['file1.txt', 'file2.dat'])
    >>> # Remote transfer with custom port
    >>> issm_scp_out('remote.server.com', '/home/user/data', 'username', 2222, ['data.bin'])
    """
    
    # Get hostname
    hostname = tools.config.get_hostname()

    # If host and hostname are the same, do a simple copy
    if host.lower() == hostname.lower():
        for package in packages:
            
            ## Check package exists
            if os.path.exists(package):

                ### Get current working directory
                pwd = os.getcwd()
                
                ### Change the current working directory to the target path
                os.chdir(path)
                try:
                    ### Remove any existing file with the same name in the target directory
                    os.remove(package)
                except OSError:
                    ### Ignore errors if the file doesn't exist or can't be removed
                    pass
                ### Create a symbolic link from the package in the original directory to the target path
                subprocess.call('ln -s %s %s' % (os.path.join(pwd, package), path), shell=True)
                ### Change back to the original working directory
                os.chdir(pwd)

            else:
                ## If the package does not exist, print a warning
                warnings.warn(f'pyissm.model.io.issm_scp_out: {package} does not exist and will be skipped')

    # If this is not a local machine, use scp to transfer the files
    else:
        ## Get current working directory and build full paths to package files
        pwd = os.getcwd()
        file_list = [os.path.join(pwd, x) for x in packages]
        file_list_str = ' '.join([str(x) for x in file_list])
        
        ## Handle scp with custom port
        if port:
            ## First attempt: try scp with custom port
            subproc_cmd = 'scp -P {} {} {}@{}:{}'.format(port, file_list_str, login, host, path)
            subproc = subprocess.Popen(subproc_cmd, shell = True, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
            outs, errs = subproc.communicate()
            
            ## If first attempt failed, try with legacy SSH options
            if errs != '':
                subproc_cmd = 'scp -OT -P {} {} {}@{}:{}'.format(port, file_list_str, login, host, path)
                subproc = subprocess.Popen(subproc_cmd, shell = True, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
                outs, errs = subproc.communicate()
        else:
            ## Handle scp with default port (22)
            ## First attempt: try standard scp
            subproc_cmd = 'scp {} {}@{}:{}'.format(file_list_str, login, host, path)
            subproc = subprocess.Popen(subproc_cmd, shell = True, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
            outs, errs = subproc.communicate()
            
            ## If first attempt failed, try with legacy SSH options
            if errs != '':
                subproc_cmd = 'scp -OT {} {}@{}:{}'.format(file_list_str, login, host, path)
                subproc = subprocess.Popen(subproc_cmd, shell = True, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
                outs, errs = subproc.communicate()
            
        ## Check scp worked
        if errs != '':
            raise Exception(f'pyissm.model.io.issm_scp_out: scp failed with the following error: {errs}')

def issm_ssh(host,
             login,
             port,
             command):

    """
    Execute a command on a remote host via SSH or locally if on the same machine.
    
    This function determines whether to run a command locally or remotely based on
    hostname comparison. For remote execution, it uses platform-specific SSH clients:
    plink.exe on Windows and standard ssh on Mac/Linux. Includes a workaround for
    macOS file descriptor blocking issues.
    
    Parameters
    ----------
    host : str
        The hostname or IP address of the target machine.
    login : str
        The username for SSH authentication.
    port : int or None
        The SSH port number. If None, uses default SSH port (22).
    command : str
        The command to execute on the target machine.
    
    Notes
    -----
    - On Windows, requires plink.exe in the ISSM external packages directory
    - Prompts for username and password interactively on Windows
    - On macOS, applies file descriptor flags to prevent "Resource temporarily 
      unavailable" errors
    - Uses shell=True for subprocess calls, which may have security implications
    """
        
    # Get hostname
    hostname = tools.config.get_hostname()

    # If host and hostname are the same, just run the command
    if host.lower() == hostname.lower():
        subprocess.call(command, shell = True)
    
    # If this is not a local machine, use ssh to run the command
    else:
        ## Windows requires plink.exe for ssh
        if tools.config.is_pc():
            issm_dir = tools.config.get_issm_dir()

            username = eval(input('Enter your username: '))
            key = eval(input('Enter your key: '))

            subprocess.call('%s/externalpackages/ssh/plink.exe-ssh -l "%s" -pw "%s" %s "%s"' % (issm_dir, username, key, host, command), shell = True)
        ## Mac/Linux use standard ssh
        else:
            if port:
                subprocess.call('ssh -l %s -p %d localhost "%s"' % (login, port, command), shell=True)
            else:
                subprocess.call('ssh -l {} {} "{}"'.format(login, host, command), shell=True)

    # "IOError: [Errno 35] Resource temporarily unavailable"
    # on the Mac when trying to display md after the solution.
    # (from http://code.google.com/p/robotframework/issues/detail?id=995)
    if sys.platform == 'darwin':
        import fcntl

        fd = sys.stdin.fileno()
        flags = fcntl.fcntl(fd, fcntl.F_GETFL)
        fcntl.fcntl(fd, fcntl.F_SETFL, flags & ~os.O_NONBLOCK)

        fd = sys.stdout.fileno()
        flags = fcntl.fcntl(fd, fcntl.F_GETFL)
        fcntl.fcntl(fd, fcntl.F_SETFL, flags & ~os.O_NONBLOCK)

def issm_scp_in(host,
                login,
                port,
                path,
                packages):
    """
    Transfer files from a remote host to the current working directory using SCP or local copy.

    This function transfers specified packages (files) from a remote path to the current
    working directory. If the host is the same as the local hostname, it performs a local
    copy operation. Otherwise, it uses SCP (Secure Copy Protocol) to transfer files from
    the remote host.
    
    Parameters
    ----------
    host : str
        The hostname or IP address of the remote host.
    login : str
        The username for authentication on the remote host.
    port : int or None
        The SSH port number for the remote connection. If None, uses default port 22.
    path : str
        The remote directory path where the packages are located.
    packages : list of str
        List of filenames to transfer from the remote host.
    
    Raises
    ------
    Exception
        If the SCP command fails with an error.
    OSError
        If a package does not exist after the transfer operation.
    
    Warnings
    --------
    UserWarning
        If a package does not exist on the local host during local copy operation.
    
    Notes
    -----
    The function first attempts standard SCP commands. If those fail, it retries with
    legacy SSH options (-OT flags) to handle compatibility issues with different SSH
    configurations.
    For local transfers (when host matches local hostname), the function uses shutil.copy
    and ignores any OSError exceptions that may occur during the copy operation.
    """
      
    # Get hostname
    hostname = tools.config.get_hostname()

    # If host and hostname are the same, do a simple copy
    if host.lower() == hostname.lower():
        
        for package in packages:

            ## Check package exists
            if os.path.exists(os.path.join(path, package)):

                ### Get current working directory
                pwd = os.getcwd()
                
                try:
                    shutil.copy(os.path.join(path, package), pwd)
                except OSError:
                    # Ignore errors
                    pass

            else:
                ## If the package does not exist, print a warning
                warnings.warn(f'pyissm.model.io.issm_scp_in: {package} does not exist and will be skipped')

    # If this is not a local machine, use scp to transfer the files
    else:

        ## Get current working directory
        pwd = os.getcwd()
        
        ## Transfer files individually to handle missing errlog files gracefully
        for package in packages:
            ## Build remote file path with proper host prefix
            remote_file = f'{login}@{host}:{os.path.join(path, package)}'
            
            ## Handle scp with custom port
            if port:
                ## First attempt: try scp with custom port
                subproc_cmd = 'scp -P {} {} {}'.format(port, remote_file, pwd)
                subproc = subprocess.Popen(subproc_cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
                outs, errs = subproc.communicate()
                
                ## If first attempt failed, try with legacy SSH options
                if errs != '':
                    subproc_cmd = 'scp -OT -P {} {} {}'.format(port, remote_file, pwd)
                    subproc = subprocess.Popen(subproc_cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
                    outs, errs = subproc.communicate()
            else:
                ## Handle scp with default port (22)
                ## First attempt: try standard scp
                subproc_cmd = 'scp {} {}'.format(remote_file, pwd)
                subproc = subprocess.Popen(subproc_cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
                outs, errs = subproc.communicate()
                
                ## If first attempt failed, try with legacy SSH options
                if errs != '':
                    subproc_cmd = 'scp -OT {} {}'.format(remote_file, pwd)
                    subproc = subprocess.Popen(subproc_cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
                    outs, errs = subproc.communicate()
            
            ## Check if transfer succeeded
            if errs != '':
                ## Check if this is an errlog file - these are optional
                if package.endswith('.errlog'):
                    warnings.warn(f'pyissm.model.io.issm_scp_in: {package} was not transferred (likely no errors occurred)')
                else:
                    raise Exception(f'pyissm.model.io.issm_scp_in: scp failed for {package} with error: {errs}')
            
            ## Verify file was transferred (only for successful transfers)
            if errs == '' and not os.path.exists(os.path.join('.', package)):
                if package.endswith('.errlog'):
                    warnings.warn(f'pyissm.model.io.issm_scp_in: {package} was not transferred (likely no errors occurred)')
                else:
                    raise OSError(f'pyissm.model.io.issm_scp_in: {package} does not exist after transfer')
"""
Network Initialization Module

This module contains functions for loading, validating, and configuring
pore network models for RFB electrode simulations.

Functions:
    - load_networks: Load cathodic and anodic network from file
    - validate_network_health: Check for isolated and disconnected pores
    - compute_network_dimensions: Calculate electrode dimensions
    - assign_network_boundaries: Assign boundary pore labels
    - position_networks: Position networks for simulation
    - compute_network_areas: Calculate cross-sectional and surface areas
"""

import openpnm as op
import numpy as np
import Custom_functions_km as cf


def load_networks(file_name):
    """
    Load cathodic and anodic networks from a .pnm file.
    
    Both networks are loaded as separate projects for independent manipulation.
    
    Parameters:
    -----------
    file_name : str
        Path to the .pnm network file
        
    Returns:
    --------
    tuple
        (net_c, net_a) - Cathodic and anodic network objects
    """
    project_cat = op.Workspace().load_project(filename=file_name)
    net_c = project_cat.network   
    
    project_ano = op.Workspace().load_project(filename=file_name)
    net_a = project_ano.network
    
    return net_c, net_a


def validate_network_health(net_c, net_a):
    """
    Check network health and validate face labels.
    
    Performs health checks to identify isolated or disconnected pores,
    and validates that face labels from the SNOW algorithm are correct.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    """
    health_c = op.utils.check_network_health(network=net_c)
    print("The health of the cathodic and anodic electrodes are as",
          "follows (note that they are the same mirrored network):\n")
    print(health_c)
    
    # Update face labels defined in the SNOW algorithm
    cf.validate_face_labels(net_c)
    cf.validate_face_labels(net_a)


def compute_network_dimensions(net_c, net_a, param):
    """
    Compute electrode dimensions from network coordinates.
    
    Calculates length, height, and width of both electrodes based on
    the maximum extent of pore coordinates in each dimension.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    param : dict
        Parameter dictionary containing dimension indices
        
    Returns:
    --------
    dict
        Dictionary containing all dimension values:
        - L_c, L_a: Length [m]
        - H_c, H_a: Height [m]
        - H_c_min, H_a_min: Minimum height offset [m]
        - W_c, W_a: Width [m]
    """
    H_dim = param['height_dimension']
    L_dim = param['length_dimension']
    W_dim = param['width_dimension']
    
    dimensions = {
        'L_c': np.amax(net_c['pore.coords'][net_c.pores(), L_dim]),
        'H_c': np.amax(net_c['pore.coords'][net_c.pores(), H_dim]),
        'H_c_min': np.amin(net_c['pore.coords'][net_c.pores(), H_dim]),
        'W_c': np.amax(net_c['pore.coords'][net_c.pores(), W_dim]),
        'L_a': np.amax(net_a['pore.coords'][net_a.pores(), L_dim]),
        'H_a': np.amax(net_a['pore.coords'][net_a.pores(), H_dim]),
        'H_a_min': np.amin(net_a['pore.coords'][net_a.pores(), H_dim]),
        'W_a': np.amax(net_a['pore.coords'][net_a.pores(), W_dim])
    }
    
    return dimensions


def assign_network_boundaries(net_c, net_a, Flow_field, param, dimensions):
    """
    Assign boundary pore labels based on flow field type.
    
    Labels pores as 'membrane', 'current_collector', 'flow_inlet', or
    'flow_outlet' depending on the flow field configuration.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    param : dict
        Parameter dictionary containing dimension indices
    dimensions : dict
        Dictionary containing network dimensions
    """
    W_dim = param['width_dimension']
    L_dim = param['length_dimension']
    H_dim = param['height_dimension']
    
    if Flow_field == 0:  # Flow-Through Flow Field (FTFF)
        cf.assign_boundary_pores(net_c, W_dim, L_dim)
        cf.assign_boundary_pores(net_a, W_dim, L_dim)
    elif Flow_field == 1:  # Interdigitated Flow Field (IDFF)
        cf.assign_boundary_pores_IDFF(net_c, W_dim, L_dim, H_dim, 
                                       dimensions['H_c'], dimensions['H_c_min'], 0)
        cf.assign_boundary_pores_IDFF(net_a, W_dim, L_dim, H_dim, 
                                       dimensions['H_a'], dimensions['H_a_min'], 0)


def position_networks(net_a, net_c, param, dimensions, Flow_field):
    """
    Position networks spatially for simulation setup.
    
    Positions anode on the left, cathode on the right, with a fictitious
    membrane in between. Also inverts the anodic network to align membrane
    pores between electrodes.
    
    Parameters:
    -----------
    net_a : openpnm.Network
        Anodic network
    net_c : openpnm.Network
        Cathodic network (not modified)
    param : dict
        Parameter dictionary containing dimension indices
    dimensions : dict
        Dictionary containing network dimensions
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    """
    W_dim = param['width_dimension']
    L_dim = param['length_dimension']
    
    # Position anode to the left of cathode
    net_a['pore.coords'] -= [dimensions['W_a'] * 1.5, 0, 0]
    
    # Invert anodic network in width dimension to align membrane pores
    inversion_factor = net_a['pore.coords'][:, W_dim] - min(net_a['pore.coords'][:, W_dim])
    net_a['pore.coords'][:, W_dim] = max(net_a['pore.coords'][:, W_dim]) - inversion_factor
    
    # Reverse boundary labels for FTFF after inversion
    if Flow_field == 0:
        pores_left = net_a['pore.right']
        pores_right = net_a['pore.left']
        net_a['pore.right'] = pores_right
        net_a['pore.left'] = pores_left


def compute_network_areas(net_c, net_a, dimensions, Flow_field):
    """
    Compute cross-sectional and surface areas.
    
    Calculates:
    - External electrode area for current density calculations
    - Inlet areas for flow rate boundary conditions
    - Membrane area for resistance calculations
    - Internal (electrochemically active) surface areas
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    dimensions : dict
        Dictionary containing network dimensions
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
        
    Returns:
    --------
    dict
        Dictionary containing all area values and pore radii:
        - A_ext_c, A_ext_a: External electrode area [m²]
        - A_in_c, A_in_a: Inlet area [m²]
        - mem_area: Membrane area [m²]
        - Ai_c, Ai_a: Internal surface area arrays [m²]
        - rp_c, rp_a: Pore radii arrays [m]
    """
    # External electrode areas
    A_ext_c = dimensions['L_c'] * dimensions['H_c']
    A_ext_a = dimensions['L_a'] * dimensions['H_a']
    mem_area = A_ext_c
    
    # Inlet areas based on flow field type
    if Flow_field == 0:  # FTFF
        A_in_c = dimensions['W_c'] * dimensions['H_c']
        A_in_a = dimensions['W_a'] * dimensions['H_a']
    elif Flow_field == 1:  # IDFF
        A_in_c = dimensions['W_c'] * dimensions['L_c']
        A_in_a = dimensions['W_a'] * dimensions['L_a']
    
    # Electrochemically active surface areas
    Ai_c = net_c['pore.surface_area']
    Ai_a = net_a['pore.surface_area']
    
    # Pore radii
    rp_c = net_c['pore.diameter'] / 2
    rp_a = net_a['pore.diameter'] / 2
    
    return {
        'A_ext_c': A_ext_c,
        'A_ext_a': A_ext_a,
        'A_in_c': A_in_c,
        'A_in_a': A_in_a,
        'mem_area': mem_area,
        'Ai_c': Ai_c,
        'Ai_a': Ai_a,
        'rp_c': rp_c,
        'rp_a': rp_a
    }


def initialize_networks(file_name, param, Flow_field):
    """
    Complete network initialization workflow.
    
    This is a convenience function that calls all initialization steps
    in the correct order.
    
    Parameters:
    -----------
    file_name : str
        Path to the .pnm network file
    param : dict
        Parameter dictionary
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
        
    Returns:
    --------
    tuple
        (net_c, net_a, dimensions, areas) containing:
        - net_c: Cathodic network
        - net_a: Anodic network
        - dimensions: Dictionary of electrode dimensions
        - areas: Dictionary of cross-sectional and surface areas
    """
    # Clear workspace
    op.Workspace().clear()
    
    # Load networks
    net_c, net_a = load_networks(file_name)
    
    # Validate network health
    validate_network_health(net_c, net_a)
    
    # Compute dimensions
    dimensions = compute_network_dimensions(net_c, net_a, param)
    
    # Assign boundary labels
    assign_network_boundaries(net_c, net_a, Flow_field, param, dimensions)
    
    # Position networks
    position_networks(net_a, net_c, param, dimensions, Flow_field)
    
    # Compute areas
    areas = compute_network_areas(net_c, net_a, dimensions, Flow_field)
    
    return net_c, net_a, dimensions, areas

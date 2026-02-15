"""
Algorithm Setup Module

This module contains functions for setting up mass and charge transport algorithms,
including advection-diffusion and ohmic conduction.

Functions:
    - create_advection_diffusion_algorithms: Create AD algorithm objects
    - create_ohmic_conduction_algorithms: Create OC algorithm objects
    - setup_advection_diffusion_source_terms: Configure Butler-Volmer reaction terms
    - setup_ohmic_conduction_source_terms: Configure current source terms
    - setup_transport_algorithms: Complete algorithm initialization workflow
"""

import openpnm as op
import numpy as np


def create_advection_diffusion_algorithms(net_c, net_a, catholyte, anolyte, Flow_field, number_of_networks):
    """
    Create advection-diffusion algorithm objects.
    
    Creates separate algorithms for odd and even networks to handle
    flow reversal in series network configurations.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    catholyte : openpnm.Phase
        Catholyte phase
    anolyte : openpnm.Phase
        Anolyte phase
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    number_of_networks : int
        Number of networks in series
        
    Returns:
    --------
    dict
        Dictionary containing AD algorithm objects
    """
    ad_dict = {}
    
    if Flow_field == 0:  # FTFF - always needs both odd and even
        ad_dict['ad_c_odd'] = op.algorithms.AdvectionDiffusion(network=net_c, phase=catholyte)
        ad_dict['ad_c_even'] = op.algorithms.AdvectionDiffusion(network=net_c, phase=catholyte)
        ad_dict['ad_a_odd'] = op.algorithms.AdvectionDiffusion(network=net_a, phase=anolyte)
        ad_dict['ad_a_even'] = op.algorithms.AdvectionDiffusion(network=net_a, phase=anolyte)
        
        # Set outflow boundary conditions
        ad_dict['ad_c_odd'].set_outflow_BC(pores=net_c.pores('flow_outlet'))
        ad_dict['ad_c_even'].set_outflow_BC(pores=net_c.pores('flow_inlet'))
        ad_dict['ad_a_odd'].set_outflow_BC(pores=net_a.pores('flow_outlet'))
        ad_dict['ad_a_even'].set_outflow_BC(pores=net_a.pores('flow_inlet'))
        
    elif Flow_field == 1:  # IDFF
        ad_dict['ad_c_odd'] = op.algorithms.AdvectionDiffusion(network=net_c, phase=catholyte)
        ad_dict['ad_a_odd'] = op.algorithms.AdvectionDiffusion(network=net_a, phase=anolyte)
        
        # Set outflow boundary conditions
        ad_dict['ad_c_odd'].set_outflow_BC(pores=net_c.pores('flow_outlet'))
        ad_dict['ad_a_odd'].set_outflow_BC(pores=net_a.pores('flow_outlet'))
        
        # Create even algorithms only if needed (avoid NaNs in output)
        if number_of_networks > 1:
            ad_dict['ad_c_even'] = op.algorithms.AdvectionDiffusion(network=net_c, phase=catholyte)
            ad_dict['ad_a_even'] = op.algorithms.AdvectionDiffusion(network=net_a, phase=anolyte)
            ad_dict['ad_c_even'].set_outflow_BC(pores=net_c.pores('flow_outlet'))
            ad_dict['ad_a_even'].set_outflow_BC(pores=net_a.pores('flow_outlet'))
    
    return ad_dict


def create_ohmic_conduction_algorithms(net_c, net_a, catholyte, anolyte):
    """
    Create ohmic conduction algorithm objects.
    
    Creates algorithms for solving the electrical potential field in
    the liquid electrolyte.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    catholyte : openpnm.Phase
        Catholyte phase
    anolyte : openpnm.Phase
        Anolyte phase
        
    Returns:
    --------
    dict
        Dictionary containing OC algorithm objects
    """
    oc_c = op.algorithms.OhmicConduction(network=net_c, phase=catholyte)
    oc_a = op.algorithms.OhmicConduction(network=net_a, phase=anolyte)
    
    return {'oc_c': oc_c, 'oc_a': oc_a}


def setup_advection_diffusion_source_terms(ad_dict, net_c, net_a, anolyte, catholyte, Flow_field, number_of_networks):
    """
    Configure Butler-Volmer reaction terms for advection-diffusion.
    
    Sets up linear source terms for the Butler-Volmer equation:
    r = A1 * X + A2, where X is the concentration.
    
    Parameters:
    -----------
    ad_dict : dict
        Dictionary of AD algorithm objects
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    anolyte : openpnm.Phase
        Anolyte phase
    catholyte : openpnm.Phase
        Catholyte phase
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    number_of_networks : int
        Number of networks in series
    """
    # Define linear source term model
    source_term = op.models.physics.source_terms.linear
    
    # Initialize A2 coefficient (intercept) to zero
    anolyte['pore.rxn_A2'] = 0.0
    catholyte['pore.rxn_A2'] = 0.0
    
    # Add Butler-Volmer models to phases
    anolyte.add_model(
        propname='pore.butler_volmer',
        model=source_term,
        A1='pore.rxn_A1',
        A2='pore.rxn_A2',
        X='pore.concentration',
        regen_mode='deferred'
    )
    
    catholyte.add_model(
        propname='pore.butler_volmer',
        model=source_term,
        A1='pore.rxn_A1',
        A2='pore.rxn_A2',
        X='pore.concentration',
        regen_mode='deferred'
    )
    
    # Set source terms for algorithms
    if Flow_field == 0:  # FTFF
        ad_dict['ad_c_odd'].set_source(propname='pore.butler_volmer', pores=net_c.pores('internal'))
        ad_dict['ad_c_even'].set_source(propname='pore.butler_volmer', pores=net_c.pores('internal'))
        ad_dict['ad_a_odd'].set_source(propname='pore.butler_volmer', pores=net_a.pores('internal'))
        ad_dict['ad_a_even'].set_source(propname='pore.butler_volmer', pores=net_a.pores('internal'))
        
    elif Flow_field == 1:  # IDFF
        ad_dict['ad_c_odd'].set_source(propname='pore.butler_volmer', pores=net_c.pores('internal'))
        ad_dict['ad_a_odd'].set_source(propname='pore.butler_volmer', pores=net_a.pores('internal'))
        
        if number_of_networks > 1:
            ad_dict['ad_c_even'].set_source(propname='pore.butler_volmer', pores=net_c.pores('internal'))
            ad_dict['ad_a_even'].set_source(propname='pore.butler_volmer', pores=net_a.pores('internal'))


def setup_ohmic_conduction_source_terms(oc_dict, net_c, net_a, anolyte, catholyte):
    """
    Configure current source terms for ohmic conduction.
    
    Sets up linearized Butler-Volmer equation for the potential field:
    S = A1 * V + A2, where V is the voltage.
    
    Parameters:
    -----------
    oc_dict : dict
        Dictionary of OC algorithm objects
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    anolyte : openpnm.Phase
        Anolyte phase
    catholyte : openpnm.Phase
        Catholyte phase
    """
    # Define linear source term model
    source_term = op.models.physics.source_terms.linear
    
    # Add linearized BV models for potential
    anolyte.add_model(
        propname='pore.proton_anolyte',
        model=source_term,
        A1='pore.current_anolyte_A1',
        A2='pore.current_anolyte_A2',
        X='pore.voltage',
        regen_mode='deferred'
    )
    
    catholyte.add_model(
        propname='pore.proton_catholyte',
        model=source_term,
        A1='pore.current_catholyte_A1',
        A2='pore.current_catholyte_A2',
        X='pore.voltage',
        regen_mode='deferred'
    )
    
    # Set source terms for algorithms
    oc_dict['oc_c'].set_source(propname='pore.proton_catholyte', pores=net_c.pores('internal'))
    oc_dict['oc_a'].set_source(propname='pore.proton_anolyte', pores=net_a.pores('internal'))


def initialize_concentration_arrays(net_c, net_a, number_of_networks, param):
    """
    Initialize concentration and overpotential arrays.
    
    Creates arrays to store initial guesses and inlet concentrations
    for all networks in the series configuration.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    number_of_networks : int
        Number of networks in series
    param : dict
        Parameter dictionary containing inlet concentrations
        
    Returns:
    --------
    dict
        Dictionary containing initialization arrays
    """
    # Initial overpotentials (all zeros)
    eta0_a = np.zeros((net_a.Np, number_of_networks))
    eta0_c = np.zeros((net_c.Np, number_of_networks))
    
    # Initial concentrations (all at inlet values)
    conc_in_a0 = param['conc_in_a']
    conc_in_c0 = param['conc_in_c']
    conc0_a = np.ones((net_a.Np, number_of_networks)) * conc_in_a0
    conc0_c = np.ones((net_c.Np, number_of_networks)) * conc_in_c0
    
    return {
        'eta0_a': eta0_a,
        'eta0_c': eta0_c,
        'conc0_a': conc0_a,
        'conc0_c': conc0_c,
        'conc_in_a0': conc_in_a0,
        'conc_in_c0': conc_in_c0
    }


def initialize_inlet_concentration_arrays(net_c, net_a, number_of_networks, Flow_field, init_data):
    """
    Initialize inlet concentration boundary condition arrays.
    
    Creates arrays to store inlet concentrations for odd and even networks,
    which are updated as networks are solved in series.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    number_of_networks : int
        Number of networks in series
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    init_data : dict
        Dictionary containing initial concentration data
        
    Returns:
    --------
    dict
        Dictionary containing inlet concentration arrays
    """
    if Flow_field == 0:  # FTFF
        conc0_in_a_odd = np.zeros((len(net_a.pores('flow_inlet')), number_of_networks))
        conc0_in_c_odd = np.zeros((len(net_c.pores('flow_inlet')), number_of_networks))
        conc0_in_a_even = np.zeros((len(net_a.pores('flow_outlet')), number_of_networks))
        conc0_in_c_even = np.zeros((len(net_c.pores('flow_outlet')), number_of_networks))
    elif Flow_field == 1:  # IDFF
        conc0_in_a_odd = np.zeros((len(net_a.pores('flow_inlet')), number_of_networks))
        conc0_in_c_odd = np.zeros((len(net_c.pores('flow_inlet')), number_of_networks))
        conc0_in_a_even = np.zeros((len(net_a.pores('flow_inlet')), number_of_networks))
        conc0_in_c_even = np.zeros((len(net_c.pores('flow_inlet')), number_of_networks))
    
    # Set inlet concentration for first network
    conc0_in_a_odd[:, 0] = init_data['conc_in_a0']
    conc0_in_c_odd[:, 0] = init_data['conc_in_c0']
    
    return {
        'conc0_in_a_odd': conc0_in_a_odd,
        'conc0_in_c_odd': conc0_in_c_odd,
        'conc0_in_a_even': conc0_in_a_even,
        'conc0_in_c_even': conc0_in_c_even
    }


def setup_transport_algorithms(net_c, net_a, catholyte, anolyte, Flow_field, param):
    """
    Complete transport algorithm setup workflow.
    
    Creates and configures all mass and charge transport algorithms,
    including advection-diffusion and ohmic conduction.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    catholyte : openpnm.Phase
        Catholyte phase
    anolyte : openpnm.Phase
        Anolyte phase
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    param : dict
        Parameter dictionary
        
    Returns:
    --------
    dict
        Dictionary containing:
        - ad_dict: Advection-diffusion algorithms
        - oc_dict: Ohmic conduction algorithms
        - init_data: Initialization arrays
        - inlet_data: Inlet concentration arrays
        - number_of_networks: Number of networks in series
    """
    # Determine number of networks in series
    if Flow_field == 0:  # FTFF
        dimensions = {
            'L_c': np.amax(net_c['pore.coords'][net_c.pores(), param['length_dimension']])
        }
        number_of_networks = int(np.ceil(param['total_electrode_length'] / dimensions['L_c']))
    elif Flow_field == 1:  # IDFF
        number_of_networks = 1
    
    # Create algorithms
    ad_dict = create_advection_diffusion_algorithms(net_c, net_a, catholyte, anolyte, 
                                                      Flow_field, number_of_networks)
    oc_dict = create_ohmic_conduction_algorithms(net_c, net_a, catholyte, anolyte)
    
    # Setup source terms
    setup_advection_diffusion_source_terms(ad_dict, net_c, net_a, anolyte, catholyte, 
                                            Flow_field, number_of_networks)
    setup_ohmic_conduction_source_terms(oc_dict, net_c, net_a, anolyte, catholyte)
    
    # Initialize arrays
    init_data = initialize_concentration_arrays(net_c, net_a, number_of_networks, param)
    inlet_data = initialize_inlet_concentration_arrays(net_c, net_a, number_of_networks, 
                                                        Flow_field, init_data)
    
    return {
        'ad_dict': ad_dict,
        'oc_dict': oc_dict,
        'init_data': init_data,
        'inlet_data': inlet_data,
        'number_of_networks': number_of_networks
    }

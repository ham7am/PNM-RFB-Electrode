"""
Stokes Flow Solver Module

This module contains functions for setting up and solving Stokes flow algorithms
for fluid transport in porous electrodes.

Functions:
    - create_stokes_flow_algorithms: Create StokesFlow algorithm objects
    - set_boundary_conditions_FTFF: Set BCs for Flow-Through Flow Field
    - set_boundary_conditions_IDFF: Set BCs for Interdigitated Flow Field
    - solve_stokes_flow: Run Stokes flow algorithms
    - optimize_inlet_pressure: Iteratively solve for correct inlet pressure
    - setup_and_solve_stokes_flow: Complete Stokes flow workflow
"""

import openpnm as op
import numpy as np
import scipy.optimize as optimize
import Custom_functions_km as cf
import Custom_functions_pressure_fitting as cf_pres_fit


def create_stokes_flow_algorithms(net_c, net_a, catholyte, anolyte):
    """
    Create Stokes flow algorithm objects for odd and even networks.
    
    Odd networks: normal flow direction (inlet to outlet)
    Even networks: reversed flow direction (outlet to inlet)
    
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
        Dictionary containing algorithm objects:
        'sf_c_odd', 'sf_c_even', 'sf_a_odd', 'sf_a_even'
    """
    sf_c_odd = op.algorithms.StokesFlow(network=net_c, phase=catholyte)
    sf_c_even = op.algorithms.StokesFlow(network=net_c, phase=catholyte)
    sf_a_odd = op.algorithms.StokesFlow(network=net_a, phase=anolyte)
    sf_a_even = op.algorithms.StokesFlow(network=net_a, phase=anolyte)
    
    return {
        'sf_c_odd': sf_c_odd,
        'sf_c_even': sf_c_even,
        'sf_a_odd': sf_a_odd,
        'sf_a_even': sf_a_even
    }


def set_boundary_conditions_FTFF(sf_dict, net_c, net_a, Q_in_c, Q_in_a):
    """
    Set boundary conditions for Flow-Through Flow Field (FTFF).
    
    Applies Neumann (flow rate) boundary conditions at inlets and
    Dirichlet (pressure) boundary conditions at outlets.
    
    Parameters:
    -----------
    sf_dict : dict
        Dictionary of StokesFlow algorithm objects
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    Q_in_c : float
        Cathode inlet flow rate [m³/s]
    Q_in_a : float
        Anode inlet flow rate [m³/s]
    """
    # Calculate pore cross-sectional areas for flow distribution
    cross_area_c = np.pi / 4 * net_c['pore.diameter'] ** 2
    cross_area_a = np.pi / 4 * net_a['pore.diameter'] ** 2
    
    total_area_inlet_c = np.sum(cross_area_c[net_c.pores('flow_inlet')])
    total_area_outlet_c = np.sum(cross_area_c[net_c.pores('flow_outlet')])
    total_area_inlet_a = np.sum(cross_area_a[net_a.pores('flow_inlet')])
    total_area_outlet_a = np.sum(cross_area_a[net_a.pores('flow_outlet')])
    
    # Neumann inlet boundary conditions (flow rate)
    # Distribute flow proportionally based on pore cross-sectional area
    for pore in net_c.pores('flow_inlet'):
        sf_dict['sf_c_odd'].set_rate_BC(
            rates=Q_in_c * cross_area_c[pore] / total_area_inlet_c, pores=pore
        )
    
    for pore in net_c.pores('flow_outlet'):
        sf_dict['sf_c_even'].set_rate_BC(
            rates=Q_in_c * cross_area_c[pore] / total_area_outlet_c, pores=pore
        )
    
    for pore in net_a.pores('flow_inlet'):
        sf_dict['sf_a_odd'].set_rate_BC(
            rates=Q_in_a * cross_area_a[pore] / total_area_inlet_a, pores=pore
        )
    
    for pore in net_a.pores('flow_outlet'):
        sf_dict['sf_a_even'].set_rate_BC(
            rates=Q_in_a * cross_area_a[pore] / total_area_outlet_a, pores=pore
        )
    
    # Dirichlet outlet boundary conditions (pressure = 0 Pa)
    Pout = 0
    sf_dict['sf_c_odd'].set_value_BC(values=Pout, pores=net_c.pores('flow_outlet'))
    sf_dict['sf_c_even'].set_value_BC(values=Pout, pores=net_c.pores('flow_inlet'))
    sf_dict['sf_a_odd'].set_value_BC(values=Pout, pores=net_a.pores('flow_outlet'))
    sf_dict['sf_a_even'].set_value_BC(values=Pout, pores=net_a.pores('flow_inlet'))


def set_boundary_conditions_IDFF(sf_dict, net_c, net_a, Q_in_c, Q_in_a):
    """
    Set boundary conditions for Interdigitated Flow Field (IDFF).
    
    Applies Neumann (flow rate) boundary conditions at inlets and
    Dirichlet (pressure) boundary conditions at outlets.
    
    Parameters:
    -----------
    sf_dict : dict
        Dictionary of StokesFlow algorithm objects
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    Q_in_c : float
        Cathode inlet flow rate [m³/s]
    Q_in_a : float
        Anode inlet flow rate [m³/s]
    """
    # Calculate pore cross-sectional areas for flow distribution
    cross_area_c = np.pi / 4 * net_c['pore.diameter'] ** 2
    cross_area_a = np.pi / 4 * net_a['pore.diameter'] ** 2
    
    total_area_inlet_c = np.sum(cross_area_c[net_c.pores('flow_inlet')])
    total_area_inlet_a = np.sum(cross_area_a[net_a.pores('flow_inlet')])
    
    # Neumann inlet boundary conditions (flow rate)
    # For IDFF, both odd and even networks use the same inlet
    for pore in net_c.pores('flow_inlet'):
        sf_dict['sf_c_odd'].set_rate_BC(
            rates=Q_in_c * cross_area_c[pore] / total_area_inlet_c, pores=pore
        )
        sf_dict['sf_c_even'].set_rate_BC(
            rates=Q_in_c * cross_area_c[pore] / total_area_inlet_c, pores=pore
        )
    
    for pore in net_a.pores('flow_inlet'):
        sf_dict['sf_a_odd'].set_rate_BC(
            rates=Q_in_a * cross_area_a[pore] / total_area_inlet_a, pores=pore
        )
        sf_dict['sf_a_even'].set_rate_BC(
            rates=Q_in_a * cross_area_a[pore] / total_area_inlet_a, pores=pore
        )
    
    # Dirichlet outlet boundary conditions (pressure = 0 Pa)
    Pout = 0
    sf_dict['sf_c_odd'].set_value_BC(values=Pout, pores=net_c.pores('flow_outlet'))
    sf_dict['sf_c_even'].set_value_BC(values=Pout, pores=net_c.pores('flow_outlet'))
    sf_dict['sf_a_odd'].set_value_BC(values=Pout, pores=net_a.pores('flow_outlet'))
    sf_dict['sf_a_even'].set_value_BC(values=Pout, pores=net_a.pores('flow_outlet'))


def solve_stokes_flow(sf_dict):
    """
    Run all Stokes flow algorithms.
    
    Parameters:
    -----------
    sf_dict : dict
        Dictionary of StokesFlow algorithm objects
    """
    sf_dict['sf_c_odd'].run()
    sf_dict['sf_c_even'].run()
    sf_dict['sf_a_odd'].run()
    sf_dict['sf_a_even'].run()


def optimize_inlet_pressure(sf_dict, net_c, net_a, catholyte, anolyte, 
                            Q_in_c, Q_in_a, Flow_field, param, Velocity_dependent_km):
    """
    Iteratively solve for inlet pressure to match desired flow rate.
    
    Uses fsolve to find the inlet pressure that produces the target
    flow rate, then extracts velocity fields and mass transfer coefficients.
    
    Parameters:
    -----------
    sf_dict : dict
        Dictionary of StokesFlow algorithm objects
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    catholyte : openpnm.Phase
        Catholyte phase
    anolyte : openpnm.Phase
        Anolyte phase
    Q_in_c : float
        Target cathode inlet flow rate [m³/s]
    Q_in_a : float
        Target anode inlet flow rate [m³/s]
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    param : dict
        Parameter dictionary
    Velocity_dependent_km : int
        Flag for velocity-dependent mass transfer (0 or 1)
    """
    # Find inlet throats
    if Flow_field == 0:  # FTFF
        inlet_throats_c_odd = net_c.find_neighbor_throats(pores=net_c.pores('flow_inlet'))
        inlet_throats_a_odd = net_a.find_neighbor_throats(pores=net_a.pores('flow_inlet'))
        inlet_throats_c_even = net_c.find_neighbor_throats(pores=net_c.pores('flow_outlet'))
        inlet_throats_a_even = net_a.find_neighbor_throats(pores=net_a.pores('flow_outlet'))
    elif Flow_field == 1:  # IDFF
        inlet_throats_c_odd = net_c.find_neighbor_throats(pores=net_c.pores('flow_inlet'))
        inlet_throats_a_odd = net_a.find_neighbor_throats(pores=net_a.pores('flow_inlet'))
        inlet_throats_c_even = net_c.find_neighbor_throats(pores=net_c.pores('flow_inlet'))
        inlet_throats_a_even = net_a.find_neighbor_throats(pores=net_a.pores('flow_inlet'))
    
    # Get initial pressure guesses from initial Stokes flow solutions
    catholyte.update(sf_dict['sf_c_odd'].soln)
    anolyte.update(sf_dict['sf_a_odd'].soln)
    x0_c_odd = catholyte['pore.pressure'][net_c.pores('flow_inlet')].mean()
    x0_a_odd = anolyte['pore.pressure'][net_a.pores('flow_inlet')].mean()
    
    catholyte.update(sf_dict['sf_c_even'].soln)
    anolyte.update(sf_dict['sf_a_even'].soln)
    
    if Flow_field == 0:  # FTFF
        x0_c_even = catholyte['pore.pressure'][net_c.pores('flow_outlet')].mean()
        x0_a_even = anolyte['pore.pressure'][net_a.pores('flow_outlet')].mean()
    elif Flow_field == 1:  # IDFF
        x0_c_even = catholyte['pore.pressure'][net_c.pores('flow_inlet')].mean()
        x0_a_even = anolyte['pore.pressure'][net_a.pores('flow_inlet')].mean()
    
    # Clear initial Neumann BCs (will replace with Dirichlet pressure BCs)
    sf_dict['sf_c_odd'].clear_rate_BCs()
    sf_dict['sf_c_even'].clear_rate_BCs()
    sf_dict['sf_a_odd'].clear_rate_BCs()
    sf_dict['sf_a_even'].clear_rate_BCs()
    
    # Optimize inlet pressure for each algorithm
    if Flow_field == 0:  # FTFF
        # Odd networks
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_c_odd,
            args=(sf_dict['sf_c_odd'], Q_in_c, inlet_throats_c_odd, 
                  net_c.pores('flow_inlet'), net_c, catholyte, net_c.pores('flow_outlet'))
        )
        catholyte.update(sf_dict['sf_c_odd'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_c, 1, sf_dict['sf_c_odd'])
        
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_a_odd,
            args=(sf_dict['sf_a_odd'], Q_in_a, inlet_throats_a_odd, 
                  net_a.pores('flow_inlet'), net_a, anolyte, net_a.pores('flow_outlet'))
        )
        anolyte.update(sf_dict['sf_a_odd'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_a, 1, sf_dict['sf_a_odd'])
        
        # Even networks
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_c_even,
            args=(sf_dict['sf_c_even'], Q_in_c, inlet_throats_c_even, 
                  net_c.pores('flow_outlet'), net_c, catholyte, net_c.pores('flow_inlet'))
        )
        catholyte.update(sf_dict['sf_c_even'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_c, 0, sf_dict['sf_c_even'])
        
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_a_even,
            args=(sf_dict['sf_a_even'], Q_in_a, inlet_throats_a_even, 
                  net_a.pores('flow_outlet'), net_a, anolyte, net_a.pores('flow_inlet'))
        )
        anolyte.update(sf_dict['sf_a_even'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_a, 0, sf_dict['sf_a_even'])
        
    elif Flow_field == 1:  # IDFF
        # Even networks first for IDFF
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_c_even,
            args=(sf_dict['sf_c_even'], Q_in_c, inlet_throats_c_even, 
                  net_c.pores('flow_inlet'), net_c, catholyte, net_c.pores('flow_outlet'))
        )
        catholyte.update(sf_dict['sf_c_even'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_c, 0, sf_dict['sf_c_even'])
        
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_a_even,
            args=(sf_dict['sf_a_even'], Q_in_a, inlet_throats_a_even, 
                  net_a.pores('flow_inlet'), net_a, anolyte, net_a.pores('flow_outlet'))
        )
        anolyte.update(sf_dict['sf_a_even'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_a, 0, sf_dict['sf_a_even'])
        
        # Odd networks
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_c_odd,
            args=(sf_dict['sf_c_odd'], Q_in_c, inlet_throats_c_odd, 
                  net_c.pores('flow_inlet'), net_c, catholyte, net_c.pores('flow_outlet'))
        )
        catholyte.update(sf_dict['sf_c_odd'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_c, 1, sf_dict['sf_c_odd'])
        
        optimize.fsolve(
            func=cf.inlet_pressure_V3, x0=x0_a_odd,
            args=(sf_dict['sf_a_odd'], Q_in_a, inlet_throats_a_odd, 
                  net_a.pores('flow_inlet'), net_a, anolyte, net_a.pores('flow_outlet'))
        )
        anolyte.update(sf_dict['sf_a_odd'].soln)
        cf_pres_fit.Throat_pore_velocity_extraction_OpenPNM(net_a, 1, sf_dict['sf_a_odd'])
    
    # Initialize with odd network fluid field
    cf_pres_fit.Update_phase_with_SF_OpenPNM(sf_dict['sf_c_odd'], catholyte, 1)
    cf_pres_fit.Update_phase_with_SF_OpenPNM(sf_dict['sf_a_odd'], anolyte, 1)
    
    # Compute and update mass transfer coefficients
    cf_pres_fit.Mass_transfer_coefficient_OpenPNM(net_c, catholyte, 1, Velocity_dependent_km, param)
    cf_pres_fit.Mass_transfer_coefficient_OpenPNM(net_a, anolyte, 1, Velocity_dependent_km, param)


def setup_and_solve_stokes_flow(net_c, net_a, catholyte, anolyte, v_in, 
                                  areas, Flow_field, param, Velocity_dependent_km):
    """
    Complete Stokes flow setup and solution workflow.
    
    Creates algorithms, sets boundary conditions, runs initial solutions,
    and optimizes inlet pressure to match target flow rate.
    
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
    v_in : float
        Target inlet velocity [m/s]
    areas : dict
        Dictionary of areas (A_in_c, A_in_a)
    Flow_field : int
        Flow field type (0=FTFF, 1=IDFF)
    param : dict
        Parameter dictionary
    Velocity_dependent_km : int
        Flag for velocity-dependent mass transfer
        
    Returns:
    --------
    dict
        Dictionary of StokesFlow algorithm objects
    """
    # Calculate target flow rates
    Q_in_c = v_in * areas['A_in_c']
    Q_in_a = v_in * areas['A_in_a']
    
    # Create Stokes flow algorithms
    sf_dict = create_stokes_flow_algorithms(net_c, net_a, catholyte, anolyte)
    
    # Set boundary conditions based on flow field type
    if Flow_field == 0:
        set_boundary_conditions_FTFF(sf_dict, net_c, net_a, Q_in_c, Q_in_a)
    elif Flow_field == 1:
        set_boundary_conditions_IDFF(sf_dict, net_c, net_a, Q_in_c, Q_in_a)
    
    # Run initial Stokes flow solutions
    solve_stokes_flow(sf_dict)
    
    # Optimize inlet pressure to match target flow rate
    optimize_inlet_pressure(sf_dict, net_c, net_a, catholyte, anolyte, 
                            Q_in_c, Q_in_a, Flow_field, param, Velocity_dependent_km)
    
    return sf_dict

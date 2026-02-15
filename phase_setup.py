"""
Phase Setup Module

This module contains functions for creating and configuring phase objects
(anolyte and catholyte) with their associated physical properties and transport models.

Functions:
    - create_anolyte_phase: Create anolyte phase with properties
    - create_catholyte_phase: Create catholyte phase with properties
    - add_transport_models: Add transport physics models to phases
    - initialize_phases: Complete phase initialization workflow
"""

import openpnm as op
import Custom_functions_phase as cf_phase
import Custom_functions_transport as cf_trans


def create_anolyte_phase(net_a, param, Conductivity_factor):
    """
    Create anolyte phase with physical property models.
    
    Assigns electrical conductivity, viscosity, density, and diffusivity
    models to the anolyte phase using custom functions.
    
    Parameters:
    -----------
    net_a : openpnm.Network
        Anodic network
    param : dict
        Parameter dictionary containing anolyte properties
    Conductivity_factor : float
        Fitting factor for electrical conductivity
        
    Returns:
    --------
    openpnm.Phase
        Configured anolyte phase object
    """
    anolyte = op.phase.Water(network=net_a, name='anolyte')
    
    # Electrical conductivity [S/m]
    Conductivity_value = param['anolyte_conductivity'] * Conductivity_factor
    anolyte.add_model(
        propname='pore.electrical_conductivity',
        model=cf_phase.custom_electrical_conductivity_fit,
        conductivity_fitted=Conductivity_value
    )
    
    # Viscosity [Pa·s]
    anolyte.add_model(
        propname='pore.viscosity',
        model=cf_phase.custom_viscosity,
        parameter_script=param,
        prop='anolyte_viscosity'
    )
    
    # Density [kg/m³]
    anolyte.add_model(
        propname='pore.density',
        model=cf_phase.custom_density,
        parameter_script=param,
        prop='anolyte_density'
    )
    
    # Diffusivity [m²/s]
    anolyte.add_model(
        propname='pore.diffusivity',
        model=cf_phase.custom_diffusivity,
        parameter_script=param,
        prop='D_a'
    )
    
    # Molecular weight [kg/mol]
    anolyte['pore.molecular_weight'] = 0.01802
    
    return anolyte


def create_catholyte_phase(net_c, param, Conductivity_factor):
    """
    Create catholyte phase with physical property models.
    
    Assigns electrical conductivity, viscosity, density, and diffusivity
    models to the catholyte phase using custom functions.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    param : dict
        Parameter dictionary containing catholyte properties
    Conductivity_factor : float
        Fitting factor for electrical conductivity
        
    Returns:
    --------
    openpnm.Phase
        Configured catholyte phase object
    """
    catholyte = op.phase.Water(network=net_c, name='catholyte')
    
    # Electrical conductivity [S/m]
    Conductivity_value = param['anolyte_conductivity'] * Conductivity_factor
    catholyte.add_model(
        propname='pore.electrical_conductivity',
        model=cf_phase.custom_electrical_conductivity_fit,
        conductivity_fitted=Conductivity_value
    )
    
    # Diffusivity [m²/s]
    catholyte.add_model(
        propname='pore.diffusivity',
        model=cf_phase.custom_diffusivity,
        parameter_script=param,
        prop='D_c'
    )
    
    # Viscosity [Pa·s]
    catholyte.add_model(
        propname='pore.viscosity',
        model=cf_phase.custom_viscosity,
        parameter_script=param,
        prop='catholyte_viscosity'
    )
    
    # Density [kg/m³]
    catholyte.add_model(
        propname='pore.density',
        model=cf_phase.custom_density,
        parameter_script=param,
        prop='catholyte_density'
    )
    
    # Molecular weight [kg/mol]
    catholyte['pore.molecular_weight'] = 0.01802
    
    return catholyte


def add_transport_models(anolyte, catholyte):
    """
    Add transport physics models to both phases.
    
    Adds models for:
    - Flow shape factors (ball and stick geometry)
    - Hydraulic conductance (Hagen-Poiseuille)
    - Poisson shape factors
    - Diffusive conductance (mixed diffusion)
    - Advection-diffusion conductance
    - Electrical conductance (series resistors)
    
    Uses custom functions to handle network extraction discrepancies
    where throat diameters may exceed pore diameters.
    
    Parameters:
    -----------
    anolyte : openpnm.Phase
        Anolyte phase object
    catholyte : openpnm.Phase
        Catholyte phase object
    """
    # Flow shape factors
    f_hyd = cf_trans.Flow_shape_factors_ball_and_stick
    anolyte.add_model(propname='throat.flow_shape_factors', model=f_hyd)
    catholyte.add_model(propname='throat.flow_shape_factors', model=f_hyd)
    
    # Hydraulic conductance
    f_Hyd_cond = cf_trans.Hydraulic_conductance_Hagen_Poiseuille
    anolyte.add_model(propname='throat.hydraulic_conductance', model=f_Hyd_cond)
    catholyte.add_model(propname='throat.hydraulic_conductance', model=f_Hyd_cond)
    
    # Poisson shape factors
    f_poisson = cf_trans.Poisson_shape_factors_ball_and_stick
    anolyte.add_model(propname='throat.poisson_shape_factors', model=f_poisson)
    catholyte.add_model(propname='throat.poisson_shape_factors', model=f_poisson)
    
    # Diffusive conductance
    f_diff_cond = cf_trans.Diffusive_conductance_mixed_diffusion
    anolyte.add_model(propname='throat.diffusive_conductance', model=f_diff_cond)
    catholyte.add_model(propname='throat.diffusive_conductance', model=f_diff_cond)
    
    # Advection-diffusion conductance
    f_ad_dif = cf_trans.Advection_diffusion
    anolyte.add_model(propname='throat.ad_dif_conductance', model=f_ad_dif)
    catholyte.add_model(propname='throat.ad_dif_conductance', model=f_ad_dif)
    
    # Electrical conductance
    f_elec_con = cf_trans.Electrical_conductance_series_resistors
    anolyte.add_model(propname='throat.electrical_conductance', model=f_elec_con)
    catholyte.add_model(propname='throat.electrical_conductance', model=f_elec_con)
    
    # Regenerate all models
    anolyte.regenerate_models()
    catholyte.regenerate_models()


def initialize_phases(net_c, net_a, param, Conductivity_factor):
    """
    Complete phase initialization workflow.
    
    Creates both anolyte and catholyte phases with all property models
    and transport physics models.
    
    Parameters:
    -----------
    net_c : openpnm.Network
        Cathodic network
    net_a : openpnm.Network
        Anodic network
    param : dict
        Parameter dictionary
    Conductivity_factor : float
        Fitting factor for electrical conductivity
        
    Returns:
    --------
    tuple
        (anolyte, catholyte) - Fully configured phase objects
    """
    # Create phases with property models
    anolyte = create_anolyte_phase(net_a, param, Conductivity_factor)
    catholyte = create_catholyte_phase(net_c, param, Conductivity_factor)
    
    # Add transport models
    add_transport_models(anolyte, catholyte)
    
    return anolyte, catholyte

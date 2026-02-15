"""
Main Simulation Script - RFB Electrode Model (OpenPNM V3.0)

This script simulates a mirrored cathode and anode electrode for a redox flow battery (RFB)
using an extracted pore network running isothermally at steady state.

The dilute solution assumption is made, whereby fluid transport is assumed independent
of mass transport. Mass and charge transport are coupled via the Butler-Volmer equation
and solved sequentially in an iterative manner until current convergence is achieved.

Flow Field Types:
    1. Flow-Through Flow Field (FTFF): Modeled using boundary conditions with a 
       networks-in-series approach to capture depletion along the electrode length.
    2. Interdigitated Flow Field (IDFF): Modeled with a single network representing
       half an inlet channel, a full rib, and half an outlet channel.

Implementation Structure:
    1. Configuration and parameter setup
    2. Network loading and initialization  
    3. Phase creation and property assignment
    4. Stokes flow solution for fluid transport
    5. Mass and charge transport algorithm setup
    6. Iterative solver loop (Butler-Volmer with mass transfer)
    7. Results export (VTK/CSV files and Excel workbook)

Input Requirements:
    - .pnm network file (extracted electrode structure)
    - Input dictionary with species properties, operating conditions, and convergence criteria
    - Inlet velocity and exchange current density

Options:
    - Velocity_dependent_km: Toggle velocity-dependent mass transfer correlation
        0: Velocity-independent (km ∝ 1/R_pore)
        1: Velocity-dependent (km = C1 * v^C2)
    - Flow_field: Select flow field configuration
        0: Flow-Through Flow Field (FTFF)
        1: Interdigitated Flow Field (IDFF)

Fitting Parameters (set to 1.0 if not used):
    - km_factor: Mass transfer coefficient fitting factor
    - Rm_factor: Membrane resistance fitting factor
    - Conductivity_factor: Electrolyte conductivity fitting factor
"""

# ================================ CONFIGURATION ================================

# Simulation options
Velocity_dependent_km = 1       # Velocity-dependent mass transfer correlation flag
Min_it_mass_charge = 20         # Minimum iterations before convergence check
Flow_field = 0                  # Flow field type (0=FTFF, 1=IDFF)

# Fitting parameters (set to unity if not used)
km_factor = 1.0                 # Mass transfer coefficient fitting factor
Rm_factor = 1.0                 # Membrane resistance fitting factor
Conductivity_factor = 1.0       # Conductivity fitting factor

# ================================ IMPORTS ======================================

import openpnm as op
import numpy as np
import time
import scipy.optimize as optimize
import openpyxl
import os
import sys

# Custom modules
import inputDictTEMPO as inputDict
import Custom_functions_km as cf
import Custom_network as cn
import Custom_functions_transport as cf_trans
import Custom_functions_phase as cf_phase
import Custom_functions_pressure_fitting as cf_pres_fit

# Refactored modules
import network_initialization as net_init
import phase_setup as phase_init
import stokes_flow_solver as sf_solver
import algorithm_setup as alg_setup

# ============================= DIRECTORY SETUP =================================

# Current working directory and network path
cwd = os.getcwd()
network_path = '\\input\\'
network_name = 'Freudenberg_check_CSV'

# File paths
path_net = cwd + network_path + network_name
file_vec = [path_net]

# Output configuration
Output_folder = 'Output_name'     # Output folder name
name0_vec = ['_']               # Simulation name prefix

# ============================= SIMULATION PARAMETERS ===========================

# Operating conditions
v_in_vec = [1.5e-2]             # Inlet velocities [m/s]
j0_vec = [310]                  # Exchange current densities [A/m²]
vel_ind = 0                     # Velocity index for j0 association

# ============================== MAIN SIMULATION LOOP ===========================

for NrNetwork, file in enumerate(file_vec):
    for v_in in v_in_vec:
        # Get corresponding exchange current density
        j0 = j0_vec[vel_ind]
        
        # Create simulation name
        name = name0_vec[NrNetwork] + '_' + str(v_in*100) + '_cm_s-1' + '_j0_' + str(j0)
        
        # Create output directory for VTK files
        os.mkdir('.\\output\\' + Output_folder + '\\' + name)
        starting_time = time.time()
        
        # Load input parameters
        param = inputDict.input_dict
        
        print(f"\n{'='*70}")
        print(f"Starting simulation: {name}")
        print(f"{'='*70}\n")
        
        # =================== NETWORK INITIALIZATION ===================
        print("Step 1/5: Loading and initializing networks...")
        
        file_name = file + '.pnm'
        net_c, net_a, dimensions, areas = net_init.initialize_networks(
            file_name, param, Flow_field
        )
        
        print(f"  ✓ Networks loaded and positioned")
        print(f"  ✓ Electrode dimensions: L={dimensions['L_c']:.4f}m, "
              f"H={dimensions['H_c']:.4f}m, W={dimensions['W_c']:.4f}m")
        
        # =================== PHASE INITIALIZATION =====================
        print("\nStep 2/5: Creating phase objects and assigning properties...")
        
        anolyte, catholyte = phase_init.initialize_phases(
            net_c, net_a, param, Conductivity_factor
        )
        
        print(f"  ✓ Anolyte and catholyte phases created")
        print(f"  ✓ Transport models assigned")
        
        # =================== STOKES FLOW SOLUTION =====================
        print("\nStep 3/5: Solving Stokes flow for fluid transport...")
        
        sf_dict = sf_solver.setup_and_solve_stokes_flow(
            net_c, net_a, catholyte, anolyte, v_in, areas, 
            Flow_field, param, Velocity_dependent_km
        )
        
        print(f"  ✓ Pressure and velocity fields computed")
        print(f"  ✓ Mass transfer coefficients calculated")
        
        # ============= MASS AND CHARGE TRANSPORT SETUP ================
        print("\nStep 4/5: Setting up mass and charge transport algorithms...")
        
        transport_setup = alg_setup.setup_transport_algorithms(
            net_c, net_a, catholyte, anolyte, Flow_field, param
        )
        
        # Unpack transport setup
        ad_dict = transport_setup['ad_dict']
        oc_dict = transport_setup['oc_dict']
        init_data = transport_setup['init_data']
        inlet_data = transport_setup['inlet_data']
        number_of_networks = transport_setup['number_of_networks']
        
        print(f"  ✓ Advection-diffusion algorithms created")
        print(f"  ✓ Ohmic conduction algorithms created")
        print(f"  ✓ Number of networks in series: {number_of_networks}")
        
        # =================== SIMULATION PARAMETERS ====================
        
        # Active species inlet concentrations
        conc_in_a0 = init_data['conc_in_a0']
        conc_in_c0 = init_data['conc_in_c0']
        
        # Electrochemical parameters
        E_red_a = param['E_red_a']              # Anodic reduction potential [V]
        E_red_c = param['E_red_c']              # Cathodic reduction potential [V]
        E_0 = E_red_c - E_red_a                 # Open circuit voltage [V]
        
        # Cell voltage range
        V_step = param['V_step']
        E_cell_final = param['E_cell_final']
        E_cell_vec = np.arange(E_0 + V_step, E_cell_final + V_step, V_step)
        
        # Membrane resistance
        Conductivity_value = catholyte['pore.electrical_conductivity'][0]
        R_mem = cf.Membrane_conductivity(Conductivity_value, param)
        res_mem = R_mem / areas['mem_area']     # Membrane resistance [Ω]
        
        # Convergence criteria
        rel_tol = param['rel_tol']
        abs_tol = param['abs_tol']
        max_iter = param['max_iter']
        omega = param['omega']                  # Damping factor
        
        # Initialize Excel workbook for polarization curve data
        wb = openpyxl.Workbook()
        ws = wb.active
        polarizationCurveData = {}
        
        print(f"\nStep 5/5: Running iterative solver...")
        print(f"  Cell voltage range: {E_cell_vec[0]:.3f} to {E_cell_vec[-1]:.3f} V")
        print(f"  Number of voltage steps: {len(E_cell_vec)}\n")
        
        # ================= ITERATIVE SOLVER LOOP ===================
        
        for E_cell_idx, E_cell in enumerate(E_cell_vec):
            for network in range(number_of_networks):
                
                # -------- Initialize iteration variables --------
                
                # Load previous results as initial guesses
                eta_c = init_data['eta0_c'][:, network]
                eta_a = init_data['eta0_a'][:, network]
                conc_c = init_data['conc0_c'][:, network]
                conc_a = init_data['conc0_a'][:, network]
                
                # Set inlet concentrations based on network parity
                if (network + 1) % 2 == 0:  # Even network
                    conc_in_a = inlet_data['conc0_in_a_even'][:, network]
                    conc_in_c = inlet_data['conc0_in_c_even'][:, network]
                else:  # Odd network
                    conc_in_a = inlet_data['conc0_in_a_odd'][:, network]
                    conc_in_c = inlet_data['conc0_in_c_odd'][:, network]
                
                # Reset current estimates for convergence tracking
                current_ad_a = 0.0
                current_oc_a = 0.0
                current_ad_c = 0.0
                current_oc_c = 0.0
                
                # Initialize potentials
                V_c = E_cell - E_0 - eta_c
                catholyte['pore.voltage'] = V_c
                V_a = 0 - eta_a
                anolyte['pore.voltage'] = V_a
                
                # Flip network coordinates for ParaView visualization
                L_dim = param['length_dimension']
                inversion_factor = net_a['pore.coords'][:, L_dim] - min(net_a['pore.coords'][:, L_dim])
                new_position = max(net_a['pore.coords'][:, L_dim]) - inversion_factor
                net_a['pore.coords'][:, L_dim] = new_position
                net_c['pore.coords'][:, L_dim] = new_position
                
                # -------- Begin iterative loop --------
                
                for itr in range(max_iter):
                    
                    # ============ CATHODIC HALF-CELL ============
                    
                    # Determine network parity and load appropriate flow field
                    if (network + 1) % 2 == 0:  # Even network
                        catholyte.update(sf_dict['sf_c_even'].soln)
                        cf_pres_fit.Update_phase_with_SF_OpenPNM(sf_dict['sf_c_even'], catholyte, 0)
                        cf_pres_fit.Mass_transfer_coefficient_OpenPNM(net_c, catholyte, 0, 
                                                                       Velocity_dependent_km, param)
                        catholyte.regenerate_models('throat.ad_dif_conductance')
                        
                        # Set boundary conditions for even network
                        if Flow_field == 0:
                            ad_dict['ad_c_even'].set_value_BC(pores=net_c.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_c_even'].set_value_BC(values=conc_in_c, pores=net_c.pores('flow_outlet'), mode='overwrite')
                            ad_dict['ad_c_even'].set_outflow_BC(pores=net_c.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_c_even'].set_outflow_BC(pores=net_c.pores('flow_inlet'), mode='overwrite')
                        elif Flow_field == 1:
                            ad_dict['ad_c_even'].set_value_BC(pores=net_c.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_c_even'].set_value_BC(values=conc_in_c, pores=net_c.pores('flow_inlet'), mode='overwrite')
                            ad_dict['ad_c_even'].set_outflow_BC(pores=net_c.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_c_even'].set_outflow_BC(pores=net_c.pores('flow_outlet'), mode='overwrite')
                        
                        # Update reaction term with current overpotential
                        catholyte['pore.rxn_A1'] = cf.bv_rate_constant_ad_c(
                            eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                            catholyte['pore.km_exp'], param
                        )
                        
                        # Solve advection-diffusion equation
                        if itr > 0:
                            conc_guess = ad_dict['ad_c_even']['pore.concentration']
                            ad_dict['ad_c_even'].run(x0=conc_guess)
                        else:
                            ad_dict['ad_c_even'].run()
                        
                        conc_new_c = ad_dict['ad_c_even']['pore.concentration']
                        
                    else:  # Odd network
                        catholyte.update(sf_dict['sf_c_odd'].soln)
                        cf_pres_fit.Update_phase_with_SF_OpenPNM(sf_dict['sf_c_odd'], catholyte, 1)
                        cf_pres_fit.Mass_transfer_coefficient_OpenPNM(net_c, catholyte, 1, 
                                                                       Velocity_dependent_km, param)
                        catholyte.regenerate_models('throat.ad_dif_conductance')
                        
                        # Set boundary conditions for odd network
                        ad_dict['ad_c_odd'].set_value_BC(pores=net_c.pores('internal', mode='nor'), mode='remove')
                        ad_dict['ad_c_odd'].set_value_BC(values=conc_in_c, pores=net_c.pores('flow_inlet'), mode='overwrite')
                        ad_dict['ad_c_odd'].set_outflow_BC(pores=net_c.pores('internal', mode='nor'), mode='remove')
                        ad_dict['ad_c_odd'].set_outflow_BC(pores=net_c.pores('flow_outlet'), mode='overwrite')
                        
                        # Update reaction term
                        catholyte['pore.rxn_A1'] = cf.bv_rate_constant_ad_c(
                            eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                            catholyte['pore.km_exp'], param
                        )
                        
                        # Solve advection-diffusion equation
                        if itr > 0:
                            conc_guess = ad_dict['ad_c_odd']['pore.concentration']
                            ad_dict['ad_c_odd'].run(x0=conc_guess)
                        else:
                            ad_dict['ad_c_odd'].run()
                        
                        conc_new_c = ad_dict['ad_c_odd']['pore.concentration']
                    
                    # Update concentration with damping
                    conc_c = conc_new_c * omega + conc_c * (1 - omega)
                    catholyte['pore.concentration'] = conc_c
                    
                    # Compute total current from mass balance
                    current_estimation_ad_c = cf.bv_rate_constant_oc_c(
                        conc_c, eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                        catholyte['pore.km_exp'], param
                    )[net_c.pores('internal')].sum()
                    
                    # Compute linearized Butler-Volmer coefficients for charge balance
                    drdv = cf.bv_rate_derivative_oc_c(
                        conc_c, eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                        catholyte['pore.km_exp'], param
                    )
                    r = cf.bv_rate_constant_oc_c(
                        conc_c, eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                        catholyte['pore.km_exp'], param
                    )
                    
                    catholyte['pore.current_catholyte_A1'] = drdv
                    catholyte['pore.current_catholyte_A2'] = r - drdv * V_c
                    
                    # Couple half-cells via membrane boundary condition
                    V_membrane_pores_a = anolyte['pore.voltage'][net_a.pores('membrane')]
                    V_membrane_pores_c = V_membrane_pores_a + res_mem * Rm_factor * current_estimation_ad_c
                    
                    # Update membrane BC and solve ohmic conduction
                    oc_dict['oc_c'].set_value_BC(values=V_membrane_pores_c, pores=net_c.pores('membrane'), mode='overwrite')
                    oc_dict['oc_c'].run()
                    
                    # Update potential with damping
                    V_new_c = oc_dict['oc_c']['pore.voltage']
                    V_c = V_new_c * omega + V_c * (1 - omega)
                    catholyte['pore.voltage'] = V_c
                    
                    # Compute current from charge balance
                    current_estimation_oc_c = cf.bv_rate_constant_oc_c(
                        conc_c, eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                        catholyte['pore.km_exp'], param
                    )[net_c.pores('internal')].sum()
                    
                    # Update overpotential
                    eta_c = E_cell - V_c - E_0
                    
                    # ============ ANODIC HALF-CELL ============
                    
                    # Determine network parity and load appropriate flow field
                    if (network + 1) % 2 == 0:  # Even network
                        anolyte.update(sf_dict['sf_a_even'].soln)
                        cf_pres_fit.Update_phase_with_SF_OpenPNM(sf_dict['sf_a_even'], anolyte, 0)
                        cf_pres_fit.Mass_transfer_coefficient_OpenPNM(net_a, anolyte, 0, 
                                                                       Velocity_dependent_km, param)
                        anolyte.regenerate_models('throat.ad_dif_conductance')
                        
                        # Set boundary conditions for even network
                        if Flow_field == 0:
                            ad_dict['ad_a_even'].set_value_BC(pores=net_a.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_a_even'].set_value_BC(values=conc_in_a, pores=net_a.pores('flow_outlet'), mode='overwrite')
                            ad_dict['ad_a_even'].set_outflow_BC(pores=net_a.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_a_even'].set_outflow_BC(pores=net_a.pores('flow_inlet'), mode='overwrite')
                        elif Flow_field == 1:
                            ad_dict['ad_a_even'].set_value_BC(pores=net_a.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_a_even'].set_value_BC(values=conc_in_a, pores=net_a.pores('flow_inlet'), mode='overwrite')
                            ad_dict['ad_a_even'].set_outflow_BC(pores=net_a.pores('internal', mode='nor'), mode='remove')
                            ad_dict['ad_a_even'].set_outflow_BC(pores=net_a.pores('flow_outlet'), mode='overwrite')
                        
                        # Update reaction term
                        anolyte['pore.rxn_A1'] = cf.bv_rate_constant_ad_a(
                            eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                            anolyte['pore.km_exp'], param
                        )
                        
                        # Solve advection-diffusion equation
                        if itr > 0:
                            conc_guess = ad_dict['ad_a_even']['pore.concentration']
                            ad_dict['ad_a_even'].run(x0=conc_guess)
                        else:
                            ad_dict['ad_a_even'].run()
                        
                        conc_new_a = ad_dict['ad_a_even']['pore.concentration']
                        
                    else:  # Odd network
                        anolyte.update(sf_dict['sf_a_odd'].soln)
                        cf_pres_fit.Update_phase_with_SF_OpenPNM(sf_dict['sf_a_odd'], anolyte, 1)
                        cf_pres_fit.Mass_transfer_coefficient_OpenPNM(net_a, anolyte, 1, 
                                                                       Velocity_dependent_km, param)
                        anolyte.regenerate_models('throat.ad_dif_conductance')
                        
                        # Set boundary conditions for odd network
                        ad_dict['ad_a_odd'].set_value_BC(pores=net_a.pores('internal', mode='nor'), mode='remove')
                        ad_dict['ad_a_odd'].set_value_BC(values=conc_in_a, pores=net_a.pores('flow_inlet'), mode='overwrite')
                        ad_dict['ad_a_odd'].set_outflow_BC(pores=net_a.pores('internal', mode='nor'), mode='remove')
                        ad_dict['ad_a_odd'].set_outflow_BC(pores=net_a.pores('flow_outlet'), mode='overwrite')
                        
                        # Update reaction term
                        anolyte['pore.rxn_A1'] = cf.bv_rate_constant_ad_a(
                            eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                            anolyte['pore.km_exp'], param
                        )
                        
                        # Solve advection-diffusion equation
                        if itr > 0:
                            conc_guess = ad_dict['ad_a_odd']['pore.concentration']
                            ad_dict['ad_a_odd'].run(x0=conc_guess)
                        else:
                            ad_dict['ad_a_odd'].run()
                        
                        conc_new_a = ad_dict['ad_a_odd']['pore.concentration']
                    
                    # Update concentration with damping
                    conc_a = conc_new_a * omega + conc_a * (1 - omega)
                    anolyte['pore.concentration'] = conc_a
                    
                    # Compute total current from mass balance
                    current_estimation_ad_a = cf.bv_rate_constant_oc_a(
                        conc_a, eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                        anolyte['pore.km_exp'], param
                    )[net_a.pores('internal')].sum()
                    
                    # Compute linearized Butler-Volmer coefficients for charge balance
                    drdv = cf.bv_rate_derivative_oc_a(
                        conc_a, eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                        anolyte['pore.km_exp'], param
                    )
                    r = -cf.bv_rate_constant_oc_a(
                        conc_a, eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                        anolyte['pore.km_exp'], param
                    )
                    
                    anolyte['pore.current_anolyte_A1'] = drdv
                    anolyte['pore.current_anolyte_A2'] = r - drdv * V_a
                    
                    # Couple half-cells via membrane boundary condition
                    V_membrane_pores_c = catholyte['pore.voltage'][net_c.pores('membrane')]
                    V_membrane_pores_a = V_membrane_pores_c - res_mem * Rm_factor * current_estimation_ad_a
                    
                    # Update membrane BC and solve ohmic conduction
                    oc_dict['oc_a'].set_value_BC(values=V_membrane_pores_a, pores=net_a.pores('membrane'), mode='overwrite')
                    oc_dict['oc_a'].run()
                    
                    # Update potential with damping
                    V_new_a = oc_dict['oc_a']['pore.voltage']
                    V_a = V_new_a * omega + V_a * (1 - omega)
                    anolyte['pore.voltage'] = V_a
                    
                    # Compute current from charge balance
                    current_estimation_oc_a = cf.bv_rate_constant_oc_a(
                        conc_a, eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                        anolyte['pore.km_exp'], param
                    )[net_a.pores('internal')].sum()
                    
                    # Update overpotential
                    eta_a = 0 - V_a
                    
                    # ========== CONVERGENCE CHECK ==========
                    
                    # Calculate relative errors
                    rel_err_current_ad_a = cf.rel_error(current_estimation_ad_a, current_ad_a)
                    rel_err_current_oc_a = cf.rel_error(current_estimation_oc_a, current_oc_a)
                    rel_err_current_ad_c = cf.rel_error(current_estimation_ad_c, current_ad_c)
                    rel_err_current_oc_c = cf.rel_error(current_estimation_oc_c, current_oc_c)
                    
                    # Store current estimates for next iteration
                    current_ad_a = current_estimation_ad_a
                    current_oc_a = current_estimation_oc_a
                    current_ad_c = current_estimation_ad_c
                    current_oc_c = current_estimation_oc_c
                    
                    # Calculate absolute error between anodic and cathodic current densities
                    abs_err_current_cat_an = abs(
                        (current_oc_a / areas['A_ext_a'] / 1e4 - current_oc_c / areas['A_ext_c'] / 1e4)
                    )
                    
                    # Check convergence criteria
                    convergence_ad_a = rel_err_current_ad_a < rel_tol
                    convergence_oc_a = rel_err_current_oc_a < rel_tol
                    convergence_ad_c = rel_err_current_ad_c < rel_tol
                    convergence_oc_c = rel_err_current_oc_c < rel_tol
                    convergence_a_c = abs_err_current_cat_an < abs_tol
                    
                    # Check for pores exceeding inlet concentration
                    No_pores_cat_exceeding = len(np.where(catholyte['pore.concentration'] > param['conc_in_c'])[0])
                    No_pores_ano_exceeding = len(np.where(anolyte['pore.concentration'] > param['conc_in_a'])[0])
                    max_dev = 2.5e-2
                    
                    if No_pores_cat_exceeding != 0:
                        max_conc_cat = catholyte['pore.concentration'][
                            np.where(catholyte['pore.concentration'] > param['conc_in_c'])
                        ].max()
                        Concentration_convergence_cat = (max_conc_cat - max_dev) < param['conc_in_c']
                    else:
                        Concentration_convergence_cat = True
                    
                    if No_pores_ano_exceeding != 0:
                        max_conc_ano = anolyte['pore.concentration'][
                            np.where(anolyte['pore.concentration'] > param['conc_in_a'])
                        ].max()
                        Concentration_convergence_ano = (max_conc_ano - max_dev) < param['conc_in_a']
                    else:
                        Concentration_convergence_ano = True
                    
                    # Check all convergence criteria
                    all_converged = (
                        Concentration_convergence_ano and Concentration_convergence_cat and
                        convergence_ad_a and convergence_oc_a and convergence_ad_c and 
                        convergence_oc_c and convergence_a_c and itr > Min_it_mass_charge
                    )
                    
                    alt_converged = (
                        abs((abs(current_estimation_ad_c) - abs(current_estimation_ad_a))) / 1e4 / areas['A_ext_c'] < 1e-5 and
                        itr > Min_it_mass_charge and Concentration_convergence_ano and Concentration_convergence_cat
                    )
                    
                    if all_converged or alt_converged:
                        print(f"CONVERGED network {network+1} at {E_cell} [V] with "
                              f"{current_estimation_ad_c/areas['A_ext_c']/1e4:.5f} [A/cm²] and {itr} iterations")
                        
                        # ========== POST-PROCESSING ==========
                        
                        # Calculate activation overpotential
                        eta_act_c = np.zeros(net_c.Np)
                        eta_act_a = np.zeros(net_a.Np)
                        
                        anolyte['pore.current'] = cf.bv_rate_constant_oc_a(
                            conc_a, eta_a, areas['Ai_a'], areas['rp_a'], j0, km_factor, 
                            anolyte['pore.km_exp'], param
                        )
                        catholyte['pore.current'] = cf.bv_rate_constant_oc_c(
                            conc_c, eta_c, areas['Ai_c'], areas['rp_c'], j0, km_factor, 
                            catholyte['pore.km_exp'], param
                        )
                        
                        for pore in range(net_c.Np):
                            eta_act_c[pore] = optimize.fsolve(
                                func=cf.find_eta_act, x0=eta_c[pore],
                                args=('cathode', catholyte['pore.current'][pore], areas['Ai_c'][pore], j0, param)
                            )
                        
                        for pore in range(net_a.Np):
                            eta_act_a[pore] = optimize.fsolve(
                                func=cf.find_eta_act, x0=eta_a[pore],
                                args=('anode', anolyte['pore.current'][pore], areas['Ai_a'][pore], j0, param)
                            )
                        
                        catholyte['pore.activation_overpotential'] = eta_act_c
                        anolyte['pore.activation_overpotential'] = eta_act_a
                        
                        # Calculate ohmic overpotential
                        catholyte['pore.ohmic_overpotential'] = V_c - V_membrane_pores_c.mean()
                        anolyte['pore.ohmic_overpotential'] = V_a - V_membrane_pores_a.mean()
                        eta_ohm_mem = V_membrane_pores_c.mean() - V_membrane_pores_a.mean()
                        
                        # Calculate concentration overpotential
                        catholyte['pore.concentration_overpotential'] = eta_c - catholyte['pore.activation_overpotential']
                        anolyte['pore.concentration_overpotential'] = eta_a - anolyte['pore.activation_overpotential']
                        
                        # Compute total current
                        current_sum_a = anolyte['pore.current'][net_a.pores('internal')].sum()
                        current_sum_c = catholyte['pore.current'][net_c.pores('internal')].sum()
                        current_sum = (abs(current_sum_a) + abs(current_sum_c)) / 2
                        
                        # Store data in Excel workbook
                        polarizationCurveData['current density'] = current_sum / areas['A_ext_a'] / 1e4
                        polarizationCurveData['cell voltage'] = abs(E_cell)
                        polarizationCurveData['anodic activation overpotential'] = anolyte['pore.activation_overpotential'][net_a.pores('internal')].mean()
                        polarizationCurveData['cathodic activation overpotential'] = catholyte['pore.activation_overpotential'][net_c.pores('internal')].mean()
                        polarizationCurveData['anodic concentration overpotential'] = anolyte['pore.concentration_overpotential'][net_a.pores('internal')].mean()
                        polarizationCurveData['cathodic concentration overpotential'] = catholyte['pore.concentration_overpotential'][net_c.pores('internal')].mean()
                        polarizationCurveData['anodic ohmic overpotential'] = anolyte['pore.ohmic_overpotential'][net_a.pores('internal')].mean()
                        polarizationCurveData['cathodic ohmic overpotential'] = catholyte['pore.ohmic_overpotential'][net_c.pores('internal')].mean()
                        polarizationCurveData['membrane ohmic overpotential'] = abs(eta_ohm_mem)
                        
                        for idx, key in enumerate(polarizationCurveData):
                            ws.cell(row=1, column=idx+1).value = key
                            ws.cell(row=4 + network + number_of_networks*E_cell_idx, column=idx+1).value = polarizationCurveData[key]
                        
                        # Update initial guesses for next voltage
                        init_data['eta0_a'][:, network] = eta_a
                        init_data['eta0_c'][:, network] = eta_c
                        init_data['conc0_a'][:, network] = conc_a
                        init_data['conc0_c'][:, network] = conc_c
                        
                        # Update inlet concentrations for next network
                        if network is not number_of_networks - 1:
                            if Flow_field == 0:
                                if (network + 1) % 2 == 0:
                                    inlet_data['conc0_in_a_odd'][:, network+1] = conc_a[net_a.pores('flow_inlet')]
                                    inlet_data['conc0_in_c_odd'][:, network+1] = conc_c[net_c.pores('flow_inlet')]
                                else:
                                    inlet_data['conc0_in_a_even'][:, network+1] = conc_a[net_a.pores('flow_outlet')]
                                    inlet_data['conc0_in_c_even'][:, network+1] = conc_c[net_c.pores('flow_outlet')]
                            elif Flow_field == 1:
                                if (network + 1) % 2 == 0:
                                    inlet_data['conc0_in_a_odd'][:, network+1] = conc_in_a0
                                    inlet_data['conc0_in_c_odd'][:, network+1] = conc_in_c0
                                else:
                                    inlet_data['conc0_in_a_even'][:, network+1] = conc_in_a0
                                    inlet_data['conc0_in_c_even'][:, network+1] = conc_in_c0
                        
                        # Export VTK files every 10th voltage step
                        if (E_cell_idx + 1) % 10 == 0:
                            # Create output networks
                            pn_cat_vtk = op.network.Network()
                            pn_cat_vtk.update(net_c)
                            catholyte_vtk = op.phase.Phase(network=pn_cat_vtk, name='catholyte_vtk')
                            catholyte_vtk.update(catholyte)
                            
                            pn_ano_vtk = op.network.Network()
                            pn_ano_vtk.update(net_a)
                            anolyte_vtk = op.phase.Phase(network=pn_ano_vtk, name='anolyte_vtk')
                            anolyte_vtk.update(anolyte)
                            
                            # Export to VTK and CSV
                            op.io.project_to_vtk(
                                project=pn_cat_vtk.project,
                                filename='.\\output\\' + Output_folder + '\\' + name + '\\cathode_' + 
                                        str(E_cell)[0:2] + '_' + str(E_cell)[3:] + 'V_network' + str(network)
                            )
                            op.io.project_to_vtk(
                                project=pn_ano_vtk.project,
                                filename='.\\output\\' + Output_folder + '\\' + name + '\\anode_' + 
                                        str(E_cell)[0:2] + '_' + str(E_cell)[3:] + 'V_network' + str(network)
                            )
                            op.io.project_to_csv(
                                project=pn_cat_vtk.project,
                                filename='.\\output\\' + Output_folder + '\\' + name + '\\cathode_' + 
                                        str(E_cell)[0:2] + '_' + str(E_cell)[3:] + 'V_network' + str(network)
                            )
                            op.io.project_to_csv(
                                project=pn_ano_vtk.project,
                                filename='.\\output\\' + Output_folder + '\\' + name + '\\anode_' + 
                                        str(E_cell)[0:2] + '_' + str(E_cell)[3:] + 'V_network' + str(network)
                            )
                        
                        break  # Exit iteration loop

        # Save Excel workbook with polarization curve data
        wb.save(filename='.\\output\\' + Output_folder + '\\' + name + 'polarizationCurveData.xlsx')
        
        vel_ind = vel_ind + 1
        final_time = time.time()
        elapsed_minutes = np.floor((final_time - starting_time) / 60)
        elapsed_seconds = (final_time - starting_time) % 60
        
        print(f"\n{'='*70}")
        print(f"Simulation completed in {elapsed_minutes:.0f} minutes and {elapsed_seconds:.1f} seconds")
        print(f"{'='*70}\n")

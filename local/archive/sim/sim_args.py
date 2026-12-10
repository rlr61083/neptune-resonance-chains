##### Code
import numpy as np
from enum import Enum
import os
import resource as resource
import faulthandler

##### Rebound
import rebound
import reboundx

##### Mathematics
import math as m
import time as time

##### Astro
import astropy as ap
import astropy.constants as apc
import astropy.units as apu

import local.archive.plot.plot as alplot
import local.archive.sim.constants as alc
import local.archive.sim.stagefunctions as alsf
import local.archive.sim.util as alutil
import local.archive.sim.readparams as alrp

import local.archive.stats.stats as alstats

import local.archive.sim.collisionfunctions as alcf

## Functions: 
##### Compute orbital_periods, semimajor_axi, eccentricities, inclinations, masses [set_initial_parameters fn?]

## Setup functions
def initial_period_ratios(ratios):
    """
    Accepts ratios, array of length 1 less than number of planets.
    """
    orbital_period_ratios = np.zeros(len(ratios)+1)
    orbital_period_ratios[0] = 1
    for i,ratio in enumerate(ratios):
        orbital_period_ratios[i+1] = orbital_period_ratios[i]*ratio
    return orbital_period_ratios

## Setup initial semimajor axi and orbital periods
def initial_aP(a_default,orbital_period_ratios):
    """
    Accepts interior planet a, orbital period ratios
    """
    ## Then we remark a prop. to P to the two-thirds power
    semimajor_axi = np.power(orbital_period_ratios,2/3)*a_default
    orbital_periods = np.power(semimajor_axi,3/2)

    return semimajor_axi,orbital_periods

def generate_static_args_from_params(parameters,filename_mod='',seed_mod2=0,verbose=True):
    ## Required Parameters
    num_planets    = int(parameters["num_planets"])
    a_default      = float(parameters["a_default"])
    ratio_array    = np.fromstring(parameters["initial_period_ratios"].strip('[]'),dtype=float,sep=' ')
    eccentricities = np.fromstring(parameters["eccentricities"].strip('[]'),dtype=float,sep=' ')
    inclinations   = np.zeros(num_planets)
    pomega         = np.zeros(num_planets)
    Omega          = np.zeros(num_planets)
    inclination_usage = isBool(parameters["inclination_usage"]) ## bool(String) returns True, irrespective of string; v. annoying
    mass_ratios    = np.fromstring(parameters["mass_ratios"].strip('[]'),dtype=float,sep=' ') ## IN NEPTUNE MASSES
    stellar_mass   = float(parameters["stellar_mass"])
    stage_times    = np.fromstring(parameters["stage_times"].strip('[]'),dtype=float,sep=' ') ## Used to set scaling for changes in semimajor axis
    
        ## Now we adopt characteristic timescales
        ## https://github.com/dtamayo/reboundx/blob/main/ipython_examples/Migration.ipynb
        ## abs tau_e should be << abs tau_a for stability
        ## RMK: parameter file is *inverse* tau (1/tau); so 0 -> infinity here -> no migration in a or e.
    tau_a_fracs = 1/np.fromstring(parameters["tau_a_inv"].strip('[]'),dtype=float,sep=' ') ## SHOULD BE order of -1s
    tau_e_fracs = 1/np.fromstring(parameters["tau_e_inv"].strip('[]'),dtype=float,sep=' ') ## SHOULD BE order of -100s 

    tau_factor     = float(parameters["tau_factor"])
    tau_exp_cutoff_timescale = float(parameters["tau_exp_cutoff_timescale"]) ## Relative to length of stage_two
    num_asteroids  = int(parameters["num_asteroids"])

    ## Not used at present?
    integrator     = parameters["integrator"]
    eps_rel        = float(parameters["eps_rel"])
    eps_abs        = float(parameters["eps_abs"])
    box_size       = float(parameters['box_size'])

    modf           = isBool(parameters["modf"])
    gr             = isBool(parameters["gr"])
    tcl            = isBool(parameters["tcl"])

    ## Resonance Orders
    desired_resonance_int = 1
    desired_resonance_order = 1
    try:
        desired_resonance_int = int(parameters["desired_resonance_int"])
        desired_resonance_order = int(parameters["desired_resonance_order"])
    except:
        try:
            desired_resonance_int = np.fromstring(parameters["desired_resonance_int"].strip('[]'),dtype=int,sep=' ')
            desired_resonance_order = np.fromstring(parameters["desired_resonance_order"].strip('[]'),dtype=int,sep=' ')
        except:
            if(verbose): print("Could not read resonance orders")

    ## Planetesimals
    f_planetesimal_mass = float(parameters["f_planetesimal_mass"])
    edge_scale     = float(parameters["edge_scale"])
    max_e_planetesimal = float(parameters["max_e_planetesimal"])
    max_i_planetesimal = float(parameters["max_i_planetesimal"])
    max_timestep   = float(parameters["max_timestep"])

    edge_adjust_factor = 1
    try:
        edge_adjust_factor = float(parameters["edge_adjust_factor"])
    except:
        if(verbose): print("Edge Adjust Factor defaulted to 1 (centered on planets)")

    gamma = -2
    try:
        gamma = float(parameters["gamma"])
        if(verbose): print("gamma = "+str(gamma))
    except:
        if(verbose): print("Defaulted to gamma = -2 (uniform in log r)")

    ## Staging
    num_stages     = int(parameters["num_stages"])
    N_stages       = np.fromstring(parameters["N_stages"].strip('[]'),dtype=int,sep=' ')
    N_read         = np.fromstring(parameters["N_read"].strip('[]'),dtype=int,sep=' ')
    sf_initial     = np.fromstring(parameters["staging_functions_initial"].strip('[]'),dtype=int,sep=' ')
    sf_bysteps     = np.fromstring(parameters["staging_functions_bysteps"].strip('[]'),dtype=int,sep=' ')

    perc_print     = isBool(parameters["percentage_print"])
    outputoutput   = isBool(parameters['outputoutput'])
    printfile      = isBool(parameters["printfile"])
    debug          = isBool(parameters["debug"])
    filename       = filename_mod+parameters["filename"]
    filepath       = parameters["filepath"]
    locstring      = parameters["locstring"]+filename_mod

    walltime       = float(parameters["walltime"])

    to_load        = isBool(parameters["load_sim"])

    collision_type = "line"
    try:
        collision_type = parameters["collision_type"]
    except:
        if(verbose): print("Invalid collision type.")

    debug_print_mass = 0
    try:
        debug_print_mass = float(parameters['debug_print_mass'])
        if(verbose): print("Will only print particles of mass > "+str(debug_print_mass)+" solar masses!!!")
    except:
        if(verbose): print("Invalid debug mass")

    ## Extra outputs to be appended to fixed size arrays
    N_output_extra = 0
    try:
        N_output_extra     = int(parameters["N_output_extra"])
    except:
        N_output_extra = 0
    fine_timestep_control = 1
    try:
        fine_timestep_control = int(parameters["fine_timestep_control"])
    except:
        fine_timestep_control = 1        

    ## When output, these indicate default_rng
    random_generator = np.random.default_rng()
    seed = random_generator.integers(0,2147483647)+seed_mod2
    seed_mod = random_generator.integers(0,2147483647)
    ## Fix random numbers
    try:
        seed           = int(parameters["seed"])+seed_mod2
        seed_mod       = int(parameters["seed_mod"]) ## SEED MOD SHOULD BE LARGE/RANDOM, to avoid similarity in random generators
        random_generator = np.random.default_rng(seed=seed)
    except:
        if(verbose): print("Invalid random seed or seed modifier applied. Random seeds generated.")

    ## Inclination (requires one of inclinations or inclination_max_degrees)
    if(inclination_usage):    
        try:
            inclinations = np.fromstring(parameters["inclinations"].strip('[]'),dtype=float,sep=' ')
        except:
            if(verbose): print("No provided inclinations, randomly generating inclinations")
            max_i = int(parameters["inclination_max_degrees"])
            min_i = -1*max_i
            max_i = 1*max_i
            for i in range(len(inclinations)):
                inclinations[i]=min_i+random_generator.random()*(max_i-min_i)
            inclinations = inclinations*np.pi/180.0 ## Convert to radians

    ## pOmega
    try:
        pomega = np.fromstring(parameters["pomegas"].strip('[]'),dtype=float,sep=' ')
    except:
        if(verbose): print("No provided pomega, randomly generating pomega")
        for i in range(len(pomega)):
            pomega[i]=random_generator.random()*360.0
        pomega = pomega*np.pi/180.0 ## Convert to radians  

    ## Omega
    try:
        Omega = np.fromstring(parameters["Omegas"].strip('[]'),dtype=float,sep=' ')
    except:
        if(verbose): print("No provided Omega, randomly generating Omega")
        for i in range(len(Omega)):
            Omega[i]=random_generator.random()*360.0
        Omega = Omega*np.pi/180.0 ## Convert to radians  

    stellar_radius = 1
    try:
        stellar_radius   = float(parameters["stellar_radius"])
    except:
        if(verbose): print("Stellar Radius = 1 Solar Radius by default")

    asteroid_entry_index = 1
    asteroid_outer_index = num_planets
    try:
        asteroid_entry_index = int(parameters["asteroid_inner_index"])
    except:
        if(verbose): print("Defaulting to asteroid start index 1")
    try:
        asteroid_entry_index = int(parameters["asteroid_outer_index"])
    except:
        if(verbose): print("Defaulting to asteroid end index equal to number of planets")

    sim_folder=""
    sim_number=""
    sim_number_string = ""
    ## SaveFile
    if(to_load):
        try:
            sim_folder           = parameters["sim_folder"]
            sim_number           = int(parameters["sim_number"])
            #print(sim_folder+str(sim_number))

            if(sim_number >= 0):
                sim_number_string = "{:04d}".format(sim_number)
            if(verbose): print(sim_folder+"/"+sim_number_string,flush=True)
        except:
            if(verbose): print("Could not load file. Simulation will start from provided initialization parameters")
            to_load = False

    faulthandler.enable()

    ## Compute orbital period ratios, semimajor axi
    orbital_period_ratios = initial_period_ratios(ratio_array)
    semimajor_axi, orbital_periods = initial_aP(a_default,orbital_period_ratios)
    planet_masses = mass_ratios*alc.neptune_mass

    if(stage_times[0] == 0):
        if(verbose): print("Stage 1 Time == 0, taus scaled according to Stage 2")
        if(stage_times[1] == 0):
            if(verbose): print("Stage 2 Time == 0, taus scaled to infty.")
            tau_as = tau_a_fracs*np.inf
            tau_es = tau_e_fracs*np.inf
        else:
            ## *Actual* factors tau_a, tau_e, etc.
            tau_as = tau_a_fracs*stage_times[1]/tau_factor
            tau_es = tau_e_fracs*stage_times[1]/tau_factor    
    else:
        ## *Actual* factors tau_a, tau_e, etc.
        tau_as = tau_a_fracs*stage_times[0]/tau_factor
        tau_es = tau_e_fracs*stage_times[0]/tau_factor

    def genfromrange(parameter,parameter_array,isRange,isArray=True,isUniform=False,isLog=False):
        if(isArray):
            if(isRange):
                value_range = np.fromstring(parameters[parameter].strip('[]'),dtype=float,sep=' ')
                min_value = value_range[0]
                max_value = value_range[1]
                if(isUniform):
                    if(isLog):
                        temp_value = np.exp(random_generator.random()*(np.log(max_value)-np.log(min_value))+np.log(min_value))
                    else:
                        temp_value = min_value+random_generator.random()*(max_value-min_value) 
                    for i in range(len(parameter_array)):
                        parameter_array[i] = temp_value            
                else:
                    for i in range(len(parameter_array)):
                        if(isLog):
                            temp_value = np.exp(random_generator.random()*(np.log(max_value)-np.log(min_value))+np.log(min_value))
                        else:
                            temp_value = min_value+random_generator.random()*(max_value-min_value) 
                        parameter_array[i] = temp_value
            else:
                parameter_array = np.fromstring(parameters[parameter].strip('[]'),dtype=float,sep=' ')
        else:
            if(isRange):
                value_range = np.fromstring(parameters[parameter].strip('[]'),dtype=float,sep=' ')
                min_value = value_range[0]
                max_value = value_range[1]
                if(isLog):
                    temp_value = np.exp(random_generator.random()*(np.log(max_value)-np.log(min_value))+np.log(min_value))
                else:
                    temp_value = min_value+random_generator.random()*(max_value-min_value) 
                parameter_array = temp_value
            else:
                parameter_array = float(parameters[parameter])
        return parameter_array

    k2_star = 0
    k2_planets = np.zeros(num_planets)
    tau_star = 0
    tau_planets = np.zeros(num_planets)
    spin_period_star = 0
    spin_period_planets = np.zeros(num_planets)
    random_star_k2 = False
    random_star_tau = False
    random_star_spins = False
    random_planet_k2 = False
    random_planet_tau = False
    random_planet_spins = False
    tcl_ode = False
    if(tcl):
        try:
            random_star_k2 = isBool(parameters["random_star_k2"])
            random_star_tau = isBool(parameters["random_star_tau"])
            random_star_spins = isBool(parameters["random_star_spins"])
            random_planet_k2 = isBool(parameters["random_planet_k2"])
            random_planet_tau = isBool(parameters["random_planet_tau"])
            random_planet_spins = isBool(parameters["random_planet_spins"])
            tcl_ode = isBool(parameters["tcl_ode"])
        except:
            if(verbose): print("No booleans given; reading static tidal parameters")

        try:
            k2_star = genfromrange("k2_star",k2_star,random_star_k2,isArray=False)
            tau_star = genfromrange("tau_star",tau_star,random_star_tau,isArray=False,isLog=True)
            spin_period_star = genfromrange("spin_period_star",spin_period_star,random_star_spins,isArray=False)
        except:
            if(verbose): print("Could not read basic stellar tidal parameters (k2, tau, spin period)")

        try:
            k2_planets = genfromrange("k2_planets",k2_planets,random_planet_k2,isUniform=True)
            tau_planets = genfromrange("tau_planets",tau_planets,random_planet_tau,isUniform=True,isLog=True)
            spin_period_planets = genfromrange("spin_period_planets",spin_period_planets,random_planet_spins,isUniform=True)
        except:
            if(verbose): print("Could not read basic planet tidal parameters (k2, tau, spin period)")

    ### Add random optionality here
    obliquity_star = 0
    obliquity_planets = []
    phase_star = 0
    phase_planets = []
    c_star = 0
    c_planets = []
    if(tcl):
        try:
            obliquity_star = float(parameters["obliquity_star"])
            phase_star = float(parameters["phase_star"])
            c_star = float(parameters["c_star"])
            obliquity_planets = np.fromstring(parameters["obliquity_planets"].strip('[]'),dtype=float,sep=' ')
            phase_planets = np.fromstring(parameters["phase_planets"].strip('[]'),dtype=float,sep=' ')
            c_planets = np.fromstring(parameters["c_planets"].strip('[]'),dtype=float,sep=' ')
        except:
            if(verbose): print("Could not read phase and obliquity tidal parameters")

    ## To be passed to stage_sim
    static_args = {}
    static_args['planet_masses'] = planet_masses
    static_args['orbital_periods'] = orbital_periods
    static_args['semimajor_axi'] = semimajor_axi
    static_args['eccentricities'] = eccentricities
    static_args['inclinations'] = inclinations
    static_args['pomega'] = pomega
    static_args['Omega'] = Omega
    static_args['tau_as'] = tau_as
    static_args['tau_es'] = tau_es
    static_args['tau_factor'] = tau_factor
    static_args['tau_exp_cutoff_timescale'] = tau_exp_cutoff_timescale
    static_args['stage_times'] = stage_times
    static_args['stellar_mass'] = stellar_mass
    static_args['stellar_radius'] = stellar_radius
    static_args['num_asteroids'] = num_asteroids
    static_args['num_planets'] = num_planets
    static_args['f_planetesimal_mass'] = f_planetesimal_mass
    static_args['edge_scale'] = edge_scale
    static_args['edge_adjust_factor'] = edge_adjust_factor
    static_args['max_e_planetesimal'] = max_e_planetesimal
    static_args['max_i_planetesimal'] = max_i_planetesimal
    static_args['seed'] = seed
    static_args['seed_mod'] = seed_mod
    static_args['resonant_int'] = desired_resonance_int
    static_args['resonant_order'] = desired_resonance_order
    static_args['max_timestep'] = max_timestep
    static_args['gr'] = gr
    static_args['tcl'] = tcl
    static_args['box_size'] = box_size
    static_args['eps_abs'] = eps_abs
    static_args['eps_rel'] = eps_rel
    static_args['asteroid_index'] = asteroid_entry_index
    static_args['asteroid_out_index'] = asteroid_outer_index
    static_args['locstring'] = locstring
    static_args['filepath'] = filepath
    static_args['filename'] = filename
    static_args['k2_star'] = k2_star
    static_args['k2_planets'] = k2_planets
    static_args['tau_star'] = tau_star
    static_args['tau_planets'] = tau_planets
    static_args['spin_period_star'] = spin_period_star
    static_args['spin_period_planets'] = spin_period_planets
    static_args['obliquity_star'] = obliquity_star
    static_args['obliquity_planets'] = obliquity_planets
    static_args['phase_star'] = phase_star
    static_args['phase_planets'] = phase_planets
    static_args['c_star'] = c_star
    static_args['c_planets'] = c_planets
    static_args['tcl_ode'] = tcl_ode
    static_args['gamma'] = gamma
    static_args['debug_print_mass'] = debug_print_mass

    control = {}
    control['seed'] = seed
    control['seed_mod'] = seed_mod
    control['integrator'] = integrator
    control['eps_abs'] = eps_abs
    control['eps_rel'] = eps_rel
    control['box_size'] = box_size
    control['gr'] = gr
    control['tcl'] = tcl
    control['modf'] = modf
    control['num_stages'] = num_stages
    control['N_stages'] = N_stages
    control['N_read'] = N_read
    control['N_output_extra'] = N_output_extra
    control['fine_timestep_control'] = fine_timestep_control
    control['sf_initial'] = sf_initial
    control['sf_bysteps'] = sf_bysteps
    control['percentage_print'] = perc_print
    control['outputoutput'] = outputoutput
    control['printfile'] = printfile
    control['debug'] = debug
    control['locstring'] = locstring
    control['filepath'] = filepath
    control['filename'] = filename
    control['to_load'] = to_load
    control['collision_type'] = collision_type
    control['sim_folder'] = sim_folder
    control['sim_number'] = sim_number
    control['sim_number_string'] = sim_number_string
    control['walltime'] = walltime
    control['tcl_ode'] = tcl_ode

    return static_args, control

def isBool(string_input):
    if (string_input == "True"): return True
    else: return False

# Test Cases
if(__name__ == "__main__"):
    parameters = alrp.read_params('default.param')
    args,control = generate_static_args_from_params(parameters)
    print(args,control)
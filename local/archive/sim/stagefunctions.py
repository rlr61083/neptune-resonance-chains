##### Code
from enum import Enum

##### Mathematics
import numpy as np
import math as m
import time as time

##### Astro
import astropy as ap
import astropy.constants as apc
import astropy.units as apu

import local.archive.plot.plot as lplot
import local.archive.sim.constants as lc
import local.archive.sim.util as lutil

import local.archive.sim.collisionfunctions as alcf

def artificial_instability(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    for j in range(num_planets):
        ps[j+1].params["tau_a"] = -np.inf
        ps[j+1].params["tau_e"] = -np.inf
        ps[j+1].hash = j+1
        ps[j+1].e = 0.1

def generate_planetesimals_tp(sim, extras, ps, t_initial, static_args):
    generate_planetesimals(sim, extras, ps, t_initial, static_args)

    num_planets = static_args['num_planets']
    sim.N_active = num_planets+1
    sim.testparticle_type = 1
    if(ps[-1].m == 0): sim.testparticle_type = 0
    print(ps[-1].m,flush=True)
    print("Generated Test Particles")
    #sim.collision = 'direct'           ## activate if neccessary

def instantiate_collisions_tp(sim, extras, ps, t_initial, static_args):
    instantiate_collisions(sim, extras, ps, t_initial, static_args)

    num_planets = static_args['num_planets']
    sim.N_active = num_planets+1
    sim.testparticle_type = 1
    print("Instantiate Collisions with Test Particles")
    #sim.collision = 'direct'           ## activate if neccessary

### COLLISIONS THREE
## Stage 3: eccentricity damping -> 0
def instantiate_collisions(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    
    ## Ensure this isn't messing things up for tidal sims (right now, it will!)
    for j in range(num_planets):
        ps[j+1].params["tau_a"] = -np.inf
        ps[j+1].params["tau_e"] = -np.inf
        ps[j+1].hash = j+1
        #print(ps[j+1].pomega)
        #print(ps[j+1].Omega)
    #ps[0].r = lc.sun_radius*static_args['stellar_radius']*lc.roche_limit_constant_density

    #sim.ri_ias15.epsilon=0            ## OR REPLACE WITH DIFFERENT INTEGRATOR
    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))

    #sim.integrator = "BS"
    #sim.ri_bs.eps_rel = 1e-8
    #sim.ri_bs.eps_abs = 1e-8
    sim.ri_bs.max_dt = static_args['max_timestep']
    #sim.ri_bs.min_dt = 1e-5
    #sim.ri_bs.max_dt = 1e-1

    sim.configure_box(static_args['box_size'])             
    sim.boundary = "open"
    sim.collision = "line"        ## octree: line. May want to be direct first.
    sim.collision_resolve = alcf.merge_mass   ## merges particles

    generate_planetesimals(sim,extras,ps,t_initial,static_args)

def generate_planetesimals(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    planet_masses = static_args['planet_masses']
    num_asteroids = static_args['num_asteroids']
    f_planetesimal_mass = static_args['f_planetesimal_mass']
    edge_scale = static_args['edge_scale']
    edge_adjust_factor = static_args['edge_adjust_factor']
    max_e_planetesimal = static_args['max_e_planetesimal']
    max_i_planetesimal = static_args['max_i_planetesimal']
    seed = static_args['seed']
    seed_mod = static_args['seed_mod']
    asteroid_index = static_args['asteroid_index']
    asteroid_out_index = static_args['asteroid_out_index']
    gamma = static_args['gamma']

    ## Compute mass of each planetesimal
    # f_planetesimal_mass = 0.02
    total_planetestimal_mass = sum(planet_masses)*f_planetesimal_mass
    planetesimal_mass = total_planetestimal_mass/num_asteroids

    #print(seed+seed_mod)
    random_generator = np.random.default_rng(seed=seed+seed_mod)

    ## Uniform distributions here
    min_au = ps[asteroid_index].a/edge_scale*edge_adjust_factor
    max_au = ps[asteroid_out_index].a*edge_scale*edge_adjust_factor
    
    log_min_au = np.log(min_au)
    log_max_au = np.log(max_au)
    try:
        if(gamma != -2):
            log_min_au = 1/(2+gamma)*np.power(min_au,2+gamma)
            log_max_au = 1/(2+gamma)*np.power(max_au,2+gamma)
    except:
        print("This simulation predates gamma parameters")

    min_e = 0.00
    max_e = max_e_planetesimal

    inclination_usage = True
    if(inclination_usage):
        min_i = -1*max_i_planetesimal
        max_i =  1*max_i_planetesimal

    for i in range(num_asteroids):
        a_random = np.exp(log_min_au+random_generator.random()*(log_max_au-log_min_au))
        try:
            if(gamma != -2):
                a_random = (2+gamma)*(log_min_au+random_generator.random()*(log_max_au-log_min_au))
                a_random = np.power(a_random,1/(2+gamma))
        except:
            print("This simulation predates gamma parameters")
        sim.add(m=planetesimal_mass, #/1 /8 /64
                a=a_random,
                e=min_e+random_generator.random()*(max_e-min_e),
                inc=min_i+random_generator.random()*(max_i-min_i)*np.pi/180, ## Convert to radians
                pomega=2*np.pi*random_generator.random(),
                Omega=2*np.pi*random_generator.random(),
                r=np.power(planetesimal_mass/lc.mars_mass,1/3)*lc.mars_radius, #/1 /2 /4
                hash=i+1+num_planets)
        ps[i+1+num_planets].params["tau_a"] = -np.inf
        ps[i+1+num_planets].params["tau_e"] = -np.inf
        ps[i+1+num_planets].params["min_distance"] = ps[i+1+num_planets].a

    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))
    lutil.debug_particles(ps,"Output Particle Types",static_args)
    print("Frac. Mars Mass: "+str(planetesimal_mass/lc.mars_mass))

def blank_function(sim, extras, ps, t_initial, static_args):
    None

## Each function is run N times (after each 'portion' of integration for a given stage of the N)
## Stage 1: Planets as initialized
def stage_one_function(sim, extras, ps, t_initial, static_args):
    None

## Stage 2: Slowly remove semimajor axis damping
def stage_two_function(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    planet_masses = static_args['planet_masses']
    tau_as = static_args['tau_as']
    tau_es = static_args['tau_es']
    tau_factor = static_args['tau_factor']
    tau_exp_cutoff_timescale = static_args['tau_exp_cutoff_timescale']
    stage_times = static_args['stage_times']

    num_planets = len(planet_masses)

    tau_timescale = tau_exp_cutoff_timescale*stage_times[1]/tau_factor
    delta_t = sim.t - t_initial
    tau_change = delta_t/tau_timescale
    #print(tau_change)
    if(tau_change > 100):
        tau_change = np.inf
    factor = np.exp(tau_change)

    # print(tau_as[-1]*factor)

    for j in range(min(len(ps)-1,num_planets)):
        ps[j+1].params["tau_a"] = tau_as[j]*factor
        ps[j+1].params["tau_e"] = tau_es[j]*factor
        #print(ps[j+1].a,ps[j+1].params["tau_a"])

## Stage 3: Only the second planet should migrate, eccentricity damping -> 0
def stage_three_function(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    planet_masses = static_args['planet_masses']
    tau_factor = static_args['tau_factor']
    stage_times = static_args['stage_times']

    (stage_one_time,
    stage_two_time,
    stage_three_time,
    stage_four_time) = stage_times

    dVV = 0.1

    ## Remove migration entirely
    for j in range(num_planets):
        ps[j+1].params["tau_a"] = -np.inf
        ps[j+1].params["tau_e"] = -np.inf

    ## Set one planet's migration
        ps[2].params["tau_a"] = -1*dVV*stage_three_time/tau_factor  ## Leading coefficient is by default -1.

## Stage 4: On the order of 10^7 - 10^8 orbits
def stage_four_function(sim, extras, ps, t_initial, static_args):
    sim.move_to_com()
    #if(static_args['tcl']):
    #    extras.initialize_spin_ode(extras.get_force("tides_spin"))
    num_planets = static_args['num_planets']
    for j in range(min(num_planets,len(ps)-1)):
        ps[j+1].params["tau_a"] = -np.inf
        ps[j+1].params["tau_e"] = -np.inf

    #sim.ri_bs.max_dt = 1e-1
    sim.ri_bs.max_dt = static_args['max_timestep']
    #sim.dt = 1e-2

    sim.boundary = "open"
    sim.collision = "line"        ## octree: line. May want to be direct first.
    #sim.collision_resolve = alcf.merge_mass  ## merges particles
    sim.configure_box(static_args['box_size']) 

    ## 10/9 vs. 8/8
    sim.ri_bs.eps_rel = static_args['eps_rel']
    sim.ri_bs.eps_abs = static_args['eps_abs']

def keep_com(sim, extras, ps, t_initial, static_args):
    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))
    sim.configure_box(static_args['box_size']) 

def keep_com_warn(sim, extras, ps, t_initial, static_args):
    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))
    sim.configure_box(static_args['box_size']) 

    num_planets = static_args['num_planets']
    for j in range(min(num_planets,len(ps)-1)):
        if(ps[j+1].e < 1): 
            if(ps[j+1].a > 10000):
                print("Warning: at t="+str(sim.t)+", planet "+str(j+1)+"was above 10000 AU w/ e<1",flush=True)

def keep_com_remove_e1(sim, extras, ps, t_initial, static_args): ## BOX SHOULD BE LARGER THAN 1e6 IF THIS IS IN USE!!
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    for j in range(min(num_planets+num_asteroids,len(ps)-1)):
        if(ps[j+1].e > 1): 
            if(ps[j+1].a > 10000):
                sim.remove(j+1)
                break
    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))
    sim.configure_box(static_args['box_size']) 

def keep_com_tides(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    for j in range(min(num_planets,len(ps)-1)):
        if(0 < ps[j+1].a < 0.09): ## remove at P ~ 10 d
            if(ps[j+1].e < 0.05):  ## remove when circularized
                sim.remove(j+1)
                break
    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))
    sim.configure_box(static_args['box_size']) 

def safety_check(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    for j in range(num_planets):
        if(ps[j+1].a < 0):
            sim.remove(j+1)

def add_near_polar_neptune(sim, extras, ps, t_initial, static_args):
    num_planets = static_args['num_planets']
    planet_masses = static_args['planet_masses']
    num_asteroids = static_args['num_asteroids']
    f_planetesimal_mass = static_args['f_planetesimal_mass']
    edge_scale = static_args['edge_scale']
    max_e_planetesimal = static_args['max_e_planetesimal']
    max_i_planetesimal = static_args['max_i_planetesimal']
    seed = static_args['seed']
    seed_mod = static_args['seed_mod']
    asteroid_index = static_args['asteroid_index']
    asteroid_out_index = static_args['asteroid_out_index']

    ## Compute mass of each planetesimal
    # f_planetesimal_mass = 0.02
    planetesimal_mass = lc.neptune_mass
    #print(planetesimal_mass/lc.mars_mass)
    
    for j in range(num_planets):
        ps[j+1].params["tau_a"] = -np.inf
        ps[j+1].params["tau_e"] = -np.inf
        ps[j+1].hash = j+1
        print(ps[j+1].pomega)
        print(ps[j+1].Omega)
    ps[0].r = lc.sun_radius*static_args['stellar_radius']*lc.roche_limit_constant_density

    #sim.ri_ias15.epsilon=0            ## OR REPLACE WITH DIFFERENT INTEGRATOR
    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))

    #sim.integrator = "BS"
    #sim.ri_bs.eps_rel = 1e-8
    #sim.ri_bs.eps_abs = 1e-8
    sim.ri_bs.max_dt = static_args['max_timestep']
    #sim.ri_bs.min_dt = 1e-5
    #sim.ri_bs.max_dt = 1e-1

    sim.configure_box(static_args['box_size'])             
    sim.boundary = "open"
    sim.collision = "line"        ## octree: line. May want to be direct first.
    sim.collision_resolve = alcf.merge_mass   ## merges particles

    print(seed+seed_mod)
    random_generator = np.random.default_rng(seed=seed+seed_mod)

    ## Uniform distributions here
    min_au = ps[asteroid_index].a/edge_scale
    max_au = ps[asteroid_out_index].a*edge_scale
    
    log_min_au = np.log(min_au)
    log_max_au = np.log(max_au)

    min_e = 0.8
    max_e = 0.95

    inclination_usage = True
    if(inclination_usage):
        min_i = 40
        max_i = 80

    for i in range(1):
        sim.add(m=planetesimal_mass, #/1 /8 /64
                a=np.exp(log_min_au+random_generator.random()*(log_max_au-log_min_au)),
                e=min_e+random_generator.random()*(max_e-min_e),
                inc=min_i+random_generator.random()*(max_i-min_i)*np.pi/180, ## Convert to radians
                pomega=2*np.pi*random_generator.random(),
                Omega=2*np.pi*random_generator.random(),
                r=np.power(planetesimal_mass/lc.mars_mass,1/3)*lc.mars_radius, #/1 /2 /4
                hash=i+1+num_planets)
        ps[i+1+num_planets].params["tau_a"] = -np.inf
        ps[i+1+num_planets].params["tau_e"] = -np.inf

    sim.move_to_com()
    if(static_args['tcl'] and static_args['tcl_ode']):
        extras.initialize_spin_ode(extras.get_force("tides_spin"))

    lutil.debug_particles(ps,"Output Particle Types",static_args)
    print("Frac. Mars Mass: "+str(planetesimal_mass/lc.mars_mass))

## Class to easily convert integers to staging functions
class staging_functions(Enum):
    BLANK = 0
    S1 = 1
    S2 = 2
    S3 = 3
    S4 = 4
    INSTCOL = 5
    SAFETY = 6
    KEEPCOM = 7
    ADDNEAR = 8
    INSTCOLTP = 9
    KEEPCOMTIDES = 10
    KEEPCOMWARN = 11
    KEEPCOM_ECC = 12
    INSTCOL_EUG = 13
    INSTCOL_EUGTP = 14

    @classmethod
    def return_function(cls,value):
        if(value == 0):
            return blank_function
        if(value == 1):
            return stage_one_function
        if(value == 2):
            return stage_two_function
        if(value == 3):
            return stage_three_function
        if(value == 4):
            return stage_four_function
        if(value == 5):
            return instantiate_collisions
        if(value == 6):
            return safety_check
        if(value == 7):
            return keep_com
        if(value == 8):
            return add_near_polar_neptune
        if(value == 9):
            return instantiate_collisions_tp
        if(value == 10):
            return keep_com_tides
        if(value == 11):
            return keep_com_warn
        if(value == 12):
            return keep_com_remove_e1
        if(value == 13):
            return generate_planetesimals
        if(value == 14):
            return generate_planetesimals_tp
        if(value == 15):
            return artificial_instability
          
    def return_selffunction(self):
        return staging_functions.return_function(self.value)

    ## Use Example:
    #print(staging_functions(0).return_selffunction())
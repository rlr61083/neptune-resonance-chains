##### Code
from enum import Enum
import os

##### Rebound
import rebound
import reboundx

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
import local.archive.sim.stagefunctions as lsf
import local.archive.sim.util as lutil
import local.archive.sim.readparams as lrp

##### Sim constants
## We now define the parameters for the Neptune-sized
## planets we wish to have migrate in a resonant chain.
## Since we wish for them to migrate convergently, we
## want to consider equal timescales.

neptune_mass = lc.neptune_mass
mars_mass = lc.mars_mass

AU = lc.AU

neptune_radius = lc.neptune_radius
mars_radius = lc.mars_radius
sun_radius = lc.sun_radius
roche_limit_constant = lc.roche_limit_constant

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

## Sets up outputs
## THE NUM_BODIES sent to outputs should be the number of bodies that ought be tracked (i.e., num_planets (+num_asteroids, optionally)))
def setup_outputs(sim,ps,extras,N,num_bodies,nones=False,gr=False):
    output_ti = []
    output_as = []
    output_es = []
    output_is = []
    output_ps = []
    output_ls = []
    output_ws = []
    output_ms = [] ## MASS
    output_Os = []
    output_Es = []
    if(nones):
        output_ti = np.full([N+1,num_bodies],np.nan)
        output_as = np.full([N+1,num_bodies],np.nan)
        output_es = np.full([N+1,num_bodies],np.nan)
        output_is = np.full([N+1,num_bodies],np.nan)
        output_ps = np.full([N+1,num_bodies],np.nan)
        output_ws = np.full([N+1,num_bodies],np.nan)
        output_ls = np.full([N+1,num_bodies],np.nan)
        output_ms = np.full([N+1,num_bodies],np.nan)
        output_Os = np.full([N+1,num_bodies],np.nan)
        output_Es = np.full([N+1,num_bodies],np.nan)
    else:
        output_ti = np.zeros([N+1,num_bodies])
        output_as = np.zeros([N+1,num_bodies])
        output_es = np.zeros([N+1,num_bodies])
        output_is = np.zeros([N+1,num_bodies])
        output_ps = np.zeros([N+1,num_bodies])
        output_ws = np.zeros([N+1,num_bodies])
        output_ls = np.zeros([N+1,num_bodies])
        output_ms = np.zeros([N+1,num_bodies])
        output_Os = np.zeros([N+1,num_bodies])
        output_Es = np.zeros([N+1,num_bodies])

    for j in range(min(num_bodies,len(ps)-1)):
        k = int(ps[j+1].hash.value)
        output_as[0][k-1] = ps[j+1].a
        output_es[0][k-1] = ps[j+1].e
        output_is[0][k-1] = ps[j+1].inc
        output_ti[0][k-1] = sim.t
        output_ps[0][k-1] = ps[j+1].P
        output_ws[0][k-1] = ps[j+1].pomega
        output_ls[0][k-1] = ps[j+1].l
        output_ms[0][k-1] = ps[j+1].m
        output_Os[0][k-1] = ps[j+1].Omega
        if(gr):
            gr_force = extras.get_force('gr')
            output_Es[0][k-1] = extras.gr_hamiltonian(gr_force)
        else:
            output_Es[0][k-1] = sim.energy()

#        output_as[0][j] = ps[j+1].a
#        output_es[0][j] = ps[j+1].e
#        output_is[0][j] = ps[j+1].inc
#        output_ti[0][j] = sim.t
#        output_ps[0][j] = ps[j+1].P
#        output_ws[0][j] = ps[j+1].pomega
#        output_ls[0][j] = ps[j+1].l
#        output_ms[0][j] = ps[j+1].m
#        output_Os[0][j] = ps[j+1].Omega
#        if(gr):
#            gr_force = extras.get_force('gr')
#            output_Es[0][j] = extras.gr_hamiltonian(gr_force)
#        else:
#            output_Es[0][j] = sim.energy()

    outputs={}
    outputs['ti'] = output_ti
    outputs['as'] = output_as
    outputs['es'] = output_es
    outputs['is'] = output_is
    outputs['ps'] = output_ps
    outputs['ws'] = output_ws
    outputs['ls'] = output_ls
    outputs['ms'] = output_ms
    outputs['Os'] = output_Os
    outputs['Es'] = output_Es

    return outputs

## Sets up simulation file; by default saves to /saves folder.
def setup_sim(planet_masses,
              semimajor_axi,
              eccentricities,
              inclinations,
              pomega,
              Omega,
              tau_as,
              tau_es,
              stellar_mass = 1.0,
              stellar_radius = 1.0,
              printfile=False,
              modf=True,
              tcl=False,
              gr=False,
              filename="",
              filepath="./saves/"):
    ## Adapted from the code available at https://github.com/dtamayo/reboundx/blob/main/ipython_examples/Migration.ipynb
    ## and https://github.com/dtamayo/reboundx/blob/main/ipython_examples/EccAndIncDamping.ipynb
    sim = rebound.Simulation()
    sim.integrator = "ias15"
    sim.units = ('yr', 'AU', 'Msun')

    extras = reboundx.Extras(sim)

    if(modf):
        mod = extras.load_operator("modify_orbits_direct")
        mod.params["p"] = 1

        extras.add_operator(mod)
    else:
        mof = extras.load_force("modify_orbits_forces")

        extras.add_force(mof)

    if(tcl):
        tcl_force = extras.load_force("tides_constant_time_lag")
        extras.add_force(tcl_force)
    if(gr):
        gr_force = extras.load_force("gr")
        gr_force.params["c"] = lc.c_AUyr
        extras.add_force(gr_force)

    s_radius = sun_radius*stellar_radius
    if(not tcl):
        s_radius = s_radius*lc.roche_limit_constant_density

    sim.add(m=stellar_mass,r=s_radius,hash=0)
    for i in range(len(planet_masses)):
        sim.add(m=planet_masses[i],
                a=semimajor_axi[i],
                e=eccentricities[i],
                inc=inclinations[i],
                r=neptune_radius,
                pomega=pomega[i],
                Omega=Omega[i],
                hash=i+1)
        
    sim.move_to_com()
    ps = sim.particles
    if(gr):
        ps[0].params["gr_source"] = 1
    if(tcl):
        ps[0].params['tctl_k2'] = 0.03  ## See also tremaine Dyn of Pl Sys; default solar parameter
        ps[0].params['tctl_tau'] = 0.04 #lc.timescale_tau

    #ps[0].params["primary"] = 1 (Does this flag matter?)

    for i in range(len(planet_masses)):
        ps[i+1].params["tau_a"] = tau_as[i]
        ps[i+1].params["tau_e"] = tau_es[i]

        if(tcl): 
            ps[i+1].params['tctl_k2'] = 0.13 ## See also Tremaine Dyn of Pl Sys.
            ps[i+1].params['tctl_tau'] = 0.0004

    if(printfile):
        ## Make sure path tractable
        try:
            os.makedirs(filepath)
        except:
            print("WARNING: Directory already exists. Files will be overwritten")
            pass

        sim.save_to_file(filepath+"sim"+filename+".bin")
        extras.save(filepath+"ext"+filename+".bin")

    return sim, extras, ps

## REMARK: here filepath must *include* stage directory, whereas saving does not.
def load_sim_old(filename,filepath,numberstring="",verbose=True):
    if(verbose):
        print("Path: "+filepath+"/sim"+filename+numberstring)
    sim = rebound.Simulation(filepath+"/sim"+filename+numberstring+".bin")
    extras = reboundx.Extras(sim, filepath+"/ext"+filename+numberstring+".bin")
    ps = sim.particles

    # Adapted from documentation for np.load
    outputs = []
    try:
        with np.load(filepath+"/out"+filename+numberstring+".npz") as output_zfile:
            out_z = output_zfile['arr_0']

        outputs = {}
        outputs['ti'] = out_z[0]
        outputs['as'] = out_z[1]
        outputs['es'] = out_z[2]
        outputs['is'] = out_z[3]
        outputs['ps'] = out_z[4]
        outputs['ws'] = out_z[5]
        outputs['ls'] = out_z[6]
        outputs['ms'] = out_z[7]
        if(len(out_z) >= 10):
            outputs['Os'] = out_z[8]
            outputs['Es'] = out_z[9]

        #print("Outputs:" + str(outputs))
    except:
        print("Missing output file, output array generated from current position using N=1000 for all particles")
        outputs = setup_outputs(sim,ps,extras,1000,len(ps),nones=True)

    return sim, extras, ps, outputs

def load_sim(filename,filepath,numberstring="",verbose=True):
    if(verbose):
        print("Path: "+filepath+"/sim"+filename+numberstring)
    sim = rebound.Simulation(filepath+"/sim"+filename+numberstring+".bin")
    extras = reboundx.Extras(sim, filepath+"/ext"+filename+numberstring+".bin")
    ps = sim.particles

    # Adapted from documentation for np.load
    outputs = []
    static_args = {}
    if(os.path.exists(filepath+"/out"+filename+numberstring+".npz")):
        with np.load(filepath+"/out"+filename+numberstring+".npz",allow_pickle=True) as output_zfile:
            outputs = output_zfile['arr_0'].item()
            try:
                static_args = output_zfile['arr_1'].item()
            except:
                print("static_args not passed; output empty dictionary")
    else:
        print("Output file/path does not exist, output array generated from current position using N=1000 for all particles")
        outputs = setup_outputs(sim,ps,extras,1000,len(ps),nones=True)

    return sim, extras, ps, outputs, static_args

#### Generic Staging Function
def stage_sim(sim,
                extras,
                ps,
                integration_time,
                N,
                num_planets,
                resonant_int,
                resonant_order,
                static_args,
                initial_function,
                staging_function,
                N_read=20,
                outputs=None,
                start_index=0,
                gr=False,
                percentage_print=True,
                debug=False,
                printfile=False,
                outputoutput=False,
                folder_string = "",
                filename="",
                filepath="./saves/",
                locstring=""):

    t_initial = sim.t
    if(start_index == 0):
        initial_function(sim, extras, ps, t_initial, static_args)

    tau_factor = static_args['tau_factor']
    tau_exp_cutoff_timescale = static_args['tau_exp_cutoff_timescale']
    stage_times = static_args['stage_times']
    num_asteroids = static_args['num_asteroids']
    
    if(outputs == None or start_index == 0):    
        outputs = setup_outputs(sim,ps,extras,N,num_planets+num_asteroids,nones=True)
    else:
        t_initial = np.nanmean(outputs['ti'][0])
        print("Current Time:  "+str(sim.t))
        print("Original Time: "+str(t_initial))
        print("N, # outputs:  "+str((int(N),int(N_read))))

    print(t_initial,sim.t)
    times = np.linspace(t_initial,t_initial+integration_time,N+start_index+1)
    print("Stepsize: "+str(times[1]-times[0]),flush=True)

    if(printfile):
        ## Make sure path tractable
        try:
            os.makedirs(filepath+folder_string)
        except:
            print("WARNING: Directory already exists.")
            pass

    ## Run simulation
    ## REMARK: modifying each step, for functions not added in rebound (specifically, stage 2 is the only one this matters for)
    filespacing = int(N/N_read)
    #filespacing = 1
    filecount = int(start_index/filespacing)+1
    for i,timei in enumerate(times):
        if(i <= start_index):
            continue

        #print(str(sim.t)+"/"+str(timei))
        starttime = time.time()

        sim.integrate(timei)

        endtime = time.time()

        ## Save values for storage
        for j in range(min(num_planets+num_asteroids,len(ps)-1)):
            k = int(ps[j+1].hash.value)
            outputs['as'][i][k-1] = ps[j+1].a
            outputs['es'][i][k-1] = ps[j+1].e
            outputs['is'][i][k-1] = ps[j+1].inc
            outputs['ti'][i][k-1] = sim.t
            outputs['ps'][i][k-1] = ps[j+1].P
            outputs['ws'][i][k-1] = ps[j+1].pomega
            outputs['ls'][i][k-1] = ps[j+1].l
            outputs['ms'][i][k-1] = ps[j+1].m
            outputs['Os'][i][k-1] = ps[j+1].Omega
            if(gr):
                gr_force = extras.get_force('gr')
                outputs['Es'][i][k-1] = extras.gr_hamiltonian(gr_force)
            else:
                outputs['Es'][i][k-1] = sim.energy()

        ## Debug
        if(percentage_print == True):
            print('{:5s}'.format(str(len(ps)-1))+str(100*i/(N+start_index))+"% : "+str(endtime-starttime)+" s since last tick",flush=True)
        if((i%filespacing == 0)):
            if(debug):
                if(printfile):                    
                    sim.save_to_file(filepath+folder_string+"sim"+filename+"{:04d}".format(filecount)+".bin")
                    extras.save(filepath+folder_string+"ext"+filename+"{:04d}".format(filecount)+".bin")
                    if(outputoutput):
                        np.savez(filepath+folder_string+"out"+filename+"{:04d}".format(filecount)+".npz",outputs,static_args)
                    filecount += 1
            
                lplot.reboundx_resonance_plot(## Output Parameters
                        ps,
                        num_planets,
                        outputs,
                        stage_times,
                        tau_factor,
                        tau_exp_cutoff_timescale,

                        ## Input Parameters
                        static_args,
                        resonant_int,
                        resonant_order,
                        
                        ## Cosmetic Parameters
                        "Debug :: "+folder_string,
                        locstring=locstring)

                print(" ---- " + str(100*i/(N+start_index))+"%" +" ---- ")

        staging_function(sim, extras, ps, t_initial, static_args)

    lplot.reboundx_resonance_plot(## Output Parameters
                            ps,
                            num_planets,
                            outputs,
                            stage_times,
                            tau_factor,
                            tau_exp_cutoff_timescale,

                            ## Input Parameters
                            static_args,
                            resonant_int,
                            resonant_order,
                            
                            ## Cosmetic Parameters
                            "Debug :: "+folder_string,
                            locstring=locstring)
    if(printfile):
        sim.save_to_file(filepath+folder_string+"sim"+filename+".bin")
        extras.save(filepath+folder_string+"ext"+filename+".bin")
        np.savez(filepath+folder_string+"out"+filename+".npz",outputs,static_args)
    return sim, extras, ps, outputs

def total_sim(a_default,
              ratio_array,
              eccentricities,
              inclinations,
              pomega,
              Omega,
              mass_ratios,
              stellar_mass,
              stage_times,
              tau_a_fracs,
              tau_e_fracs,
              tau_factor,
              tau_exp_cutoff_timescale,
              num_asteroids,
              seed=1417,
              seed_mod=105768591,
              integrator = "BS", 
              eps_rel = 1e-8,
              eps_abs = 1e-8,
              collision_type = 'line',
              modf=True,
              gr=False,
              tcl=False,
              max_timestep = 1e-1,
              stellar_radius = 1,
              asteroid_entry_index = 0,
              asteroid_outer_index = -1,
              desired_resonance_int = 2,
              desired_resonance_order = 1,
              num_stages=4,
              N_stages=[1000,1000,1000,1000],
              N_read=[20,20,20,20],
              staging_functions_initial = [1,0,5,4],
              staging_functions_bysteps = [0,2,0,7],
              f_planetesimal_mass = 0.02,
              edge_scale = 1.2,
              max_e_planetesimal = 0.05,
              max_i_planetesimal = 0.01,
              perc_print=True,
              printfile=False,
              debug=True,
              outputoutput=False,
              to_load=False,
              sim_folder="",
              sim_number_string="",
              filename="",
              filepath="./saves/",
              locstring=""):
    
    orbital_period_ratios = initial_period_ratios(ratio_array)
    semimajor_axi, orbital_periods = initial_aP(a_default,orbital_period_ratios)
    planet_masses = mass_ratios*neptune_mass

    if(stage_times[0] == 0):
        print("Stage 1 Time == 0, taus scaled according to Stage 2")
        if(stage_times[1] == 0):
            print("Stage 2 Time == 0, taus scaled to infty.")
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
    
    outputs = None
    if(to_load):
        sim, extras, ps, outputs, _ = load_sim(filename,filepath+sim_folder,numberstring=sim_number_string)
        #print("Current Time:  "+str(sim.t))
        #print("Original Time: "+str(outputs['ti'][0][0]))
    #    if(gr):
    #        gr_force = extras.load_force("gr")
    #        gr_force.params["c"] = lc.c_AUyr
    #        extras.add_force(gr_force)
    #        ps[0].params["gr_source"] = 1
    else:
        ## Setup simulation    
        sim, extras, ps = setup_sim(planet_masses,
                            semimajor_axi,
                            eccentricities,
                            inclinations,
                            pomega,
                            Omega,
                            tau_as,
                            tau_es,
                            modf=modf,
                            gr=gr,
                            tcl=tcl,
                            stellar_mass=stellar_mass,
                            stellar_radius=stellar_radius,
                            printfile=printfile,
                            filename=filename,
                            filepath=filepath)
    lutil.debug_particles(ps,"DEBUG")

    sim.integrator = integrator
    sim.ri_bs.eps_rel = eps_rel
    sim.ri_bs.eps_abs = eps_abs

    ## May need to be changed later
    sim.configure_box(lc.AU_bounding)             
    sim.boundary = "open"
    sim.collision = collision_type        ## octree: line. May want to be direct first.
    sim.collision_resolve = "merge"

    num_planets=len(planet_masses)

    ## To be passed to stage_sim
    static_args = {}
    static_args['planet_masses'] = planet_masses
    static_args['orbital_periods'] = orbital_periods
    static_args['semimajor_axi'] = semimajor_axi
    static_args['eccentricities'] = eccentricities
    static_args['inclinations'] = inclinations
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
    static_args['max_e_planetesimal'] = max_e_planetesimal
    static_args['max_i_planetesimal'] = max_i_planetesimal
    static_args['seed'] = seed
    static_args['seed_mod'] = seed_mod
    static_args['resonant_int'] = desired_resonance_int
    static_args['resonant_order'] = desired_resonance_order
    static_args['max_timestep'] = max_timestep
    static_args['gr'] = gr
    static_args['tcl'] = tcl
    static_args['asteroid_index'] = asteroid_entry_index
    static_args['asteroid_out_index'] = asteroid_outer_index

    ## See python documentation https://docs.python.org/3/tutorial/inputoutput.html#reading-and-writing-files
    ## for usage of f.write()
    with open(filepath+"seedfile"+filename+".txt",'w') as f:
        f.write("Seed (Planetary): "+str(seed)+'\n')
        f.write("Seed (Asteroids): "+str(seed+seed_mod))
        print("File Printed")

    folder_strings = []

    ## Staging
    has_loaded = False
    
    staging_functions = []
    outputs_overall = []
    folder_strings = []
    
    for i in range(num_stages):
        staging_functions.append([lsf.blank_function,   lsf.blank_function])
        folder_strings.append("s"+"{:01d}".format(i+1)+"/")
        staging_functions[i][0] = lsf.staging_functions.return_function(staging_functions_initial[i])
        staging_functions[i][1] = lsf.staging_functions.return_function(staging_functions_bysteps[i])

        resonant_int = desired_resonance_int
        resonant_order = desired_resonance_order

        start_index = 0

        if((to_load and folder_strings[i][:-1] != sim_folder) and has_loaded == False):
            print("Stage "+str(i+1)+" passed; stage does not match loaded stage")
            continue
        elif(has_loaded == False and to_load):
            has_loaded = True
            n_stage_less = N_stages[i]
            n_read_less  = N_read[i]
            if(sim_number_string == ""):
                print("Stage "+str(i+1)+" loaded; continuing",flush=True)
                continue
            n_index = int(sim_number_string)

            print("Beginning from read "+str(n_index)+" of "+str(N_read[i])+" for stage "+str(i+1))

            filespacing = int(n_stage_less/n_read_less)
            N_read[i] = n_read_less - n_index
            N_stages[i] = n_stage_less - filespacing*n_index
            print("   Reads Left:   "+str(N_read[i]))
            print("   Outputs Left: "+str(N_stages[i]))
            
            start_index = filespacing*n_index

        if(stage_times[i] > 0):
            print("Stage "+str(i+1)+" begun",flush=True)
            sim, extras, ps, outputs_indiv = stage_sim(sim,extras,ps,stage_times[i],N_stages[i],num_planets,resonant_int,resonant_order,
                                                static_args,staging_functions[i][0],staging_functions[i][1],gr=gr,
                                                N_read=N_read[i],percentage_print=perc_print,outputoutput=outputoutput,
                                                printfile=printfile,filename=filename,filepath=filepath,
                                                folder_string=folder_strings[i],debug=debug,locstring=locstring,outputs=outputs,start_index=start_index)
            outputs_overall.append(outputs_indiv)
        else:
            print("Stage "+str(i+1)+" passed; stage_time=0")
            continue

def generate_sim_from_params(parameters,filename_mod='',seed_mod2=0):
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
    tau_a_fractions = 1/np.fromstring(parameters["tau_a_inv"].strip('[]'),dtype=float,sep=' ') ## SHOULD BE order of -1s
    tau_e_fractions = 1/np.fromstring(parameters["tau_e_inv"].strip('[]'),dtype=float,sep=' ') ## SHOULD BE order of -100s 

    tau_factor     = float(parameters["tau_factor"])
    tau_exp_cutoff_timescale = float(parameters["tau_exp_cutoff_timescale"]) ## Relative to length of stage_two
    num_asteroids  = int(parameters["num_asteroids"])

    ## Not used at present?
    integrator     = parameters["integrator"]
    eps_rel        = float(parameters["eps_rel"])
    eps_abs        = float(parameters["eps_abs"])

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
            print("Could not read resonance orders")

    ## Staging
    num_stages     = int(parameters["num_stages"])
    N_stages       = np.fromstring(parameters["N_stages"].strip('[]'),dtype=int,sep=' ')
    N_read         = np.fromstring(parameters["N_read"].strip('[]'),dtype=int,sep=' ')
    sf_initial     = np.fromstring(parameters["staging_functions_initial"].strip('[]'),dtype=int,sep=' ')
    sf_bysteps     = np.fromstring(parameters["staging_functions_bysteps"].strip('[]'),dtype=int,sep=' ')
    f_planetesimal_mass = float(parameters["f_planetesimal_mass"])
    edge_scale     = float(parameters["edge_scale"])
    max_e_planetesimal = float(parameters["max_e_planetesimal"])
    max_i_planetesimal = float(parameters["max_i_planetesimal"])
    max_timestep   = float(parameters["max_timestep"])
    perc_print     = isBool(parameters["percentage_print"])
    outputoutput   = isBool(parameters['outputoutput'])
    printfile      = isBool(parameters["printfile"])
    debug          = isBool(parameters["debug"])
    filename       = filename_mod+parameters["filename"]
    filepath       = parameters["filepath"]
    locstring      = parameters["locstring"]+filename_mod

    to_load        = isBool(parameters["load_sim"])

    collision_type = "line"
    try:
        collision_type = parameters["collision_type"]
    except:
        print("Invalid collision type.")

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
        print("Invalid random seed or seed modifier applied. Random seeds generated.")

    ## Inclination (requires one of inclinations or inclination_max_degrees)
    if(inclination_usage):    
        try:
            inclinations = np.fromstring(parameters["inclinations"].strip('[]'),dtype=float,sep=' ')
        except:
            print("No provided inclinations, randomly generating inclinations")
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
        print("No provided pomega, randomly generating pomega")
        for i in range(len(pomega)):
            pomega[i]=random_generator.random()*360.0
        pomega = pomega*np.pi/180.0 ## Convert to radians  

    ## Omega
    try:
        Omega = np.fromstring(parameters["Omegas"].strip('[]'),dtype=float,sep=' ')
    except:
        print("No provided Omega, randomly generating Omega")
        for i in range(len(Omega)):
            Omega[i]=random_generator.random()*360.0
        Omega = Omega*np.pi/180.0 ## Convert to radians  

    stellar_radius = 1
    try:
        stellar_radius   = float(parameters["stellar_radius"])
    except:
        print("Stellar Radius = 1 Solar Radius by default")

    asteroid_entry_index = 1
    asteroid_outer_index = num_planets
    try:
        asteroid_entry_index = int(parameters["asteroid_inner_index"])
    except:
        print("Defaulting to asteroid start index 1")
    try:
        asteroid_entry_index = int(parameters["asteroid_outer_index"])
    except:
        print("Defaulting to asteroid end index equal to number of planets")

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
            print(sim_folder+"/"+sim_number_string,flush=True)
        except:
            print("Could not load file. Simulation will start from provided initialization parameters")
            to_load = False

    ## Run Simulation
    total_sim(a_default,
              ratio_array,
              eccentricities,
              inclinations,
              pomega,
              Omega,
              mass_ratios,
              stellar_mass,
              stage_times,
              tau_a_fractions,
              tau_e_fractions,
              tau_factor,
              tau_exp_cutoff_timescale,
              num_asteroids,
              seed=seed,
              seed_mod=seed_mod,
              integrator=integrator, 
              eps_rel=eps_rel,
              eps_abs=eps_abs,
              collision_type=collision_type,
              modf=modf,
              gr=gr,
              tcl=tcl,
              stellar_radius=stellar_radius,
              asteroid_entry_index=asteroid_entry_index,
              asteroid_outer_index=asteroid_outer_index,
              desired_resonance_int=desired_resonance_int,
              desired_resonance_order=desired_resonance_order,
              num_stages=num_stages,
              N_stages=N_stages,
              N_read=N_read,
              staging_functions_initial=sf_initial,
              staging_functions_bysteps=sf_bysteps,
              f_planetesimal_mass=f_planetesimal_mass,
              edge_scale=edge_scale,
              max_timestep=max_timestep,
              max_e_planetesimal=max_e_planetesimal,
              max_i_planetesimal=max_i_planetesimal,
              perc_print=perc_print,
              printfile=printfile,
              outputoutput=outputoutput,
              debug=debug,
              to_load=to_load,
              sim_folder=sim_folder,
              sim_number_string=sim_number_string,
              filename=filename,
              filepath=filepath,
              locstring=locstring)

def isBool(string_input):
    if (string_input == "True"): return True
    else: return False

# Test Cases
#if(__name__ == "__main__"):
#    parameters = lrp.read_params('default.param')
#    generate_sim_from_params(parameters)
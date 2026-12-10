##### Code
import os
import sys
import resource as resource
import argparse ## See https://docs.python.org/3/library/argparse.html; https://docs.python.org/3/howto/argparse.html#the-basics

##### Rebound
import rebound
import reboundx

##### Mathematics
import math as m
import numpy as np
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
import local.archive.sim.sim_args as alsimt

import local.archive.stats.stats as alstats

import local.archive.sim.collisionfunctions as alcf

## Generates output arrays; particles are indexed as in rebound
# num_bodies argument should be used to indicated total number of particles, including stellar particle
def initialize_outputs(N,num_bodies=1,nones=False,gr=False,tcl=False):
    output_ti = []
    output_as = []
    output_es = []
    output_is = []
    output_ps = []
    output_ls = []
    output_ws = []
    output_ms = []
    output_rs = []
    output_Os = []
    output_Es = []

    output_mindist = []

    if(tcl):
        output_spinps = []
        output_polars = []
        output_phases = []
        
        output_sOblqs = [] ## computed according to figure of albrecht, dawson, winn 2022; see also https://github.com/dtamayo/reboundx/blob/main/ipython_examples/SpinsIntro.ipynb
        output_pOblqs = []

        output_hvecs  = []
        output_rotaxi = []

    if(nones):
        ## Simulation variables
        output_ti = np.full([N],np.nan)
        output_Es = np.full([N],np.nan)

        ## Particle variables
        output_as = np.full([N,num_bodies],np.nan)
        output_es = np.full([N,num_bodies],np.nan)
        output_is = np.full([N,num_bodies],np.nan)
        output_ps = np.full([N,num_bodies],np.nan)
        output_ws = np.full([N,num_bodies],np.nan)
        output_ls = np.full([N,num_bodies],np.nan)
        output_ms = np.full([N,num_bodies],np.nan)
        output_rs = np.full([N,num_bodies],np.nan)
        output_Os = np.full([N,num_bodies],np.nan)

        output_mindist = np.full([N,num_bodies],np.nan)

        if(tcl):
            output_spinps = np.full([N,num_bodies],np.nan)
            output_polars = np.full([N,num_bodies],np.nan)
            output_phases = np.full([N,num_bodies],np.nan)

            output_sOblqs = np.full([N,num_bodies],np.nan)
            output_pOblqs = np.full([N,num_bodies],np.nan)

            output_hvecs  = np.full([N,num_bodies,3],rebound.vectors.Vec3d(0.0,0.0,0.0),dtype=rebound.vectors.Vec3d)
            output_rotaxi = np.full([N,num_bodies,3],rebound.vectors.Vec3d(0.0,0.0,0.0),dtype=rebound.vectors.Vec3d)
    else:
        ## Simulation variables
        output_ti = np.zeros([N])
        output_Es = np.zeros([N])

        ## Particle variables
        output_as = np.zeros([N,num_bodies])
        output_es = np.zeros([N,num_bodies])
        output_is = np.zeros([N,num_bodies])
        output_ps = np.zeros([N,num_bodies])
        output_ws = np.zeros([N,num_bodies])
        output_ls = np.zeros([N,num_bodies])
        output_ms = np.zeros([N,num_bodies])
        output_rs = np.zeros([N,num_bodies])
        output_Os = np.zeros([N,num_bodies])

        output_mindist = np.zeros([N,num_bodies])

        if(tcl):
            output_spinps = np.zeros([N,num_bodies])
            output_polars = np.zeros([N,num_bodies])
            output_phases = np.zeros([N,num_bodies])

            output_sOblqs = np.zeros([N,num_bodies])
            output_pOblqs = np.zeros([N,num_bodies])

            output_hvecs  = np.full([N,num_bodies,3],rebound.vectors.Vec3d(0.0,0.0,0.0),dtype=rebound.vectors.Vec3d)
            output_rotaxi = np.full([N,num_bodies,3],rebound.vectors.Vec3d(0.0,0.0,0.0),dtype=rebound.vectors.Vec3d)
        
    outputs={}
    outputs['index'] = 0
    outputs['as'] = output_as
    outputs['es'] = output_es
    outputs['is'] = output_is
    outputs['ps'] = output_ps
    outputs['ws'] = output_ws
    outputs['ls'] = output_ls
    outputs['ms'] = output_ms
    outputs['rs'] = output_rs
    outputs['Os'] = output_Os

    outputs['mindist'] = output_mindist

    outputs['ti'] = output_ti
    outputs['Es'] = output_Es

    if(tcl):
        outputs['spinps'] = output_spinps
        outputs['polars'] = output_polars
        outputs['phases'] = output_phases

        outputs['sOblqs'] = output_sOblqs
        outputs['pOblqs'] = output_pOblqs

        outputs['hvecs'] = output_hvecs
        outputs['rotaxi'] = output_rotaxi

#   print(outputs['ti'],outputs['as'])
    return outputs

def update_outputs(outputs,index,sim,extras,static_args,num_bodies=1,gr=False,tcl=False):
    if(index == -1):
        index = outputs['index']
    outputs['index'] = index+1

    ps = sim.particles
    for j in range(min(num_bodies,len(ps))):
        ## Particle variables
        k = int(ps[j].hash.value)
        
        #if(k >= num_bodies): ## Skip bodies with hashes larger than or equal to num_bodies (hashes should run 0 to num_bodies)
        #    continue
        if(k != 0):
            outputs['as'][index][k-1] = ps[j].a
            outputs['es'][index][k-1] = ps[j].e
            outputs['is'][index][k-1] = ps[j].inc
            outputs['ps'][index][k-1] = ps[j].P
            outputs['ws'][index][k-1] = ps[j].pomega
            outputs['ls'][index][k-1] = ps[j].l
            outputs['Os'][index][k-1] = ps[j].Omega
            outputs['mindist'][index][k-1] = ps[j].params['min_distance']
        outputs['ms'][index][k-1] = ps[j].m  ## THIS IMPLIES SOLAR PARTICLE IS LAST PARTICLE, BY THE WAY
        outputs['rs'][index][k-1] = ps[j].r

        if(tcl):
            if(k <= static_args['num_planets']):
                rot_axis = ps[j].params["Omega"]

                outputs['rotaxi'][index][k-1] = rot_axis

                spin_period = 2*np.pi*365.25/rebound.xyz_to_spherical(rot_axis)[0]
                polar_angle = rebound.xyz_to_spherical(rot_axis)[1]
                phase_angle = rebound.xyz_to_spherical(rot_axis)[2]

                outputs['spinps'][index][k-1] = spin_period
                outputs['polars'][index][k-1] = polar_angle
                outputs['phases'][index][k-1] = phase_angle

            if(k != 0):
                hvec = ps[j].hvec
                outputs['hvecs'][index][k-1] = hvec

                rot_to_plane_of_planet_orbit = rebound.Rotation.to_new_axes(newz=hvec)
                rot_to_plane_of_star_equator = rebound.Rotation.to_new_axes(newz=ps[0].params["Omega"])

                Omega_planet_orbit = rot_to_plane_of_planet_orbit * rot_axis
                _, planetary_obliquity, _ = rebound.xyz_to_spherical(Omega_planet_orbit)
                hvecs_star_equator = rot_to_plane_of_star_equator * hvec
                _, stellar_obliquity, _ = rebound.xyz_to_spherical(hvecs_star_equator)

                outputs['pOblqs'][index][k-1] = np.degrees(planetary_obliquity)
                outputs['sOblqs'][index][k-1] = np.degrees(stellar_obliquity)

    ## Simulation variables
    outputs['ti'][index] = sim.t
    if(gr):
        gr_force = extras.get_force("gr")
        sim.particles[0].params["gr_source"] = 1
        outputs['Es'][index] = extras.gr_hamiltonian(gr_force)
    else:
        outputs['Es'][index] = sim.energy()
    if(tcl):
        outputs['Es'][index] += extras.tides_spin_energy()

def setup_sim(static_args,control):
    ## Adapted from the code available at https://github.com/dtamayo/reboundx/blob/main/ipython_examples/Migration.ipynb
    ## and https://github.com/dtamayo/reboundx/blob/main/ipython_examples/EccAndIncDamping.ipynb
    sim = rebound.Simulation()
    ## sim.integrator = "ias15"
    sim.units = ('yr', 'AU', 'Msun')
    sim.collision_resolve_keep_sorted = False

    extras = reboundx.Extras(sim)

    if(control['modf']):
        mod = extras.load_operator("modify_orbits_direct")
        mod.params["p"] = 1

        extras.add_operator(mod)
    else:
        mof = extras.load_force("modify_orbits_forces")

        extras.add_force(mof)

    if(control['tcl']):
        tides_force = extras.load_force("tides_spin")
        extras.add_force(tides_force)
        print("Experimental Tidal Parameters in Use")
    if(control['gr']):
        gr_force = extras.load_force("gr")
        gr_force.params["c"] = alc.c_AUyr
        extras.add_force(gr_force)
        print("GR ACTIVE")

    track = extras.load_operator("track_min_distance")
    extras.add_operator(track)

    s_radius = alc.sun_radius*static_args['stellar_radius']
    if(not control['tcl']):
        s_radius = s_radius*alc.roche_limit_constant_density

    sim.add(m=static_args['stellar_mass'],r=s_radius,hash=0)
    for i in range(static_args['num_planets']):
        sim.add(m=static_args['planet_masses'][i],
                a=static_args['semimajor_axi'][i],
                e=static_args['eccentricities'][i],
                inc=static_args['inclinations'][i],
                r=alutil.mr_ref(static_args['planet_masses'][i]/alc.neptune_mass),
                pomega=static_args['pomega'][i],
                Omega=static_args['Omega'][i],
                hash=i+1)
        
    sim.move_to_com()
    ps = sim.particles

    if(control['integrator'] == 'trace'):
        sim.dt = 0.002*ps[1].P
    if(control['integrator'] == 'WHFast'):
        sim.dt = 0.01*ps[1].P
    
    if(control['gr']):
        ps[0].params["gr_source"] = 1
    if(control['tcl']):
        #Adapted in part from https://github.com/dtamayo/reboundx/blob/main/ipython_examples/TidesSpinPseudoSynchronization.ipynb
        ps[0].params['k2'] = static_args['k2_star']  ## See also tremaine Dyn of Pl Sys; default solar parameter
        ps[0].params['tau'] = static_args['tau_star']
        spin_period_star = static_args['spin_period_star']/365.25 ## OmegaMag is in rebound units, spin period is in days
        obliquity_star = np.radians(static_args['obliquity_star'])
        phase_star = np.radians(static_args['phase_star'])

        ps[0].params['Omega'] = rebound.spherical_to_xyz(magnitude=2*np.pi/spin_period_star, theta=obliquity_star, phi=phase_star)
        ps[0].params['I'] = static_args['c_star']*ps[0].m*ps[0].r*ps[0].r

    for i in range(static_args['num_planets']):
        ps[i+1].params["tau_a"] = static_args['tau_as'][i]
        ps[i+1].params["tau_e"] = static_args['tau_es'][i]
        ps[i+1].params["min_distance"] = ps[i+1].a

        if(control['tcl']): 
            ps[i+1].params['k2'] = static_args['k2_planets'][i] ## See also Tremaine Dyn of Pl Sys.
            ps[i+1].params['tau'] = static_args['tau_planets'][i]
            spin_period_planet = static_args['spin_period_planets'][i]/365.25
            obliquity_planet = np.radians(static_args['obliquity_planets'][i])
            phase_planet = np.radians(static_args['phase_planets'][i])

            ps[i+1].params['Omega'] = rebound.spherical_to_xyz(magnitude=2*np.pi/spin_period_planet, theta=obliquity_planet, phi=phase_planet)
            ps[i+1].params['I'] = static_args['c_planets'][i]*ps[i+1].m*ps[i+1].r*ps[i+1].r

    if(control['printfile']):
        ## Make sure path tractable
        try:
            os.makedirs(control['filepath'])
        except:
            print("WARNING: Directory already exists. Files will be overwritten")
            pass

    if(control['tcl'] and control['tcl_ode']):
        extras.initialize_spin_ode(tides_force)
        print("Spin Control Initialized")

    return sim, extras

def save_sim(sim,extras,outputs,static_args,control,collisions):
    sim.save_to_file(control['filepath']+control['filename']+"archive"+".bin")
    sim.save_to_file(control['filepath']+control['filename']+"sim"+".bin",delete_file=True)
    if(control['tcl']):
        extras.remove_force(extras.get_force("tides_spin"))
        extras.save(control['filepath']+control['filename']+"ext"+".bin")
        extras.add_force(extras.load_force("tides_spin"))
        extras.initialize_spin_ode(extras.get_force("tides_spin"))
    else:
        extras.save(control['filepath']+control['filename']+"ext"+".bin")

    ## Save temporary arrays
    np.savez(control['filepath']+control['filename']+"out"+"tmp.npz",outputs=outputs,static_args=static_args,control=control)
    np.savez(control['filepath']+control['filename']+"col"+"tmp.npz",collisions=collisions)

    ## Safe save (will not corrupt on crash during saving large arrays)
    ## (sim has a backup in archive that can be reloaded or vice versa in the event
    ## of a crash during those saves)
    os.replace(control['filepath']+control['filename']+"out"+"tmp.npz",
               control['filepath']+control['filename']+"out"+".npz")
    os.replace(control['filepath']+control['filename']+"col"+"tmp.npz",
               control['filepath']+control['filename']+"col"+".npz")

def load_sim(filename,filepath,verbose=True,load_extras=True,index_to_load=-1):
    if(verbose):
        print("Path: "+filepath+filename)
    sim = rebound.Simulation(filepath+filename+"sim"+".bin")
    sim.collision_resolve = "merge"

    extras = []
    if(verbose):
        print("Attempting extras load...")
    try:
        if(load_extras):
            extras = reboundx.Extras(sim, filepath+filename+"ext"+".bin")
        elif(verbose):
            print("Extras not loaded; they should be reloaded if the simulation is to be restarted")
    except:
        print("Could not reload extras. Simulation should not be run from this point.")
        raise NameError("No extras loaded.")

    # Adapted from documentation for np.load
    outputs = {}
    static_args = {}
    control = {}
    collisions = np.array([])
    if(os.path.exists(filepath+filename+"out"+".npz")):
        with np.load(filepath+filename+"out"+".npz",allow_pickle=True) as output_zfile:
            try:
                outputs = output_zfile['outputs'].item()
            except:
                print("outputs not passed; output empty dictionary")
            try:
                static_args = output_zfile['static_args'].item()
            except:
                print("static_args not passed; output empty dictionary")
            try:
                control = output_zfile['control'].item()
            except:
                print("control not passed; output empty dictionary")
    else:
        print("Output file/path does not exist, no static_args passed")
    if(os.path.exists(filepath+filename+"col"+".npz")):
        with np.load(filepath+filename+"col"+".npz",allow_pickle=True) as output_zfile:
            try:
                collisions = output_zfile['collisions'].item()
            except:
                if(verbose): print("collisions not passed; output empty")
    else:
        print("Collision file/path does not exist, no collisions passed")

    if(control['tcl']):
        extras.add_force(extras.load_force("tides_spin"))
        extras.initialize_spin_ode(extras.get_force("tides_spin"))

    if(collisions.__class__ == alstats.collision):
        collisions = [collisions]
    elif(collisions.__class__ == dict):
        collisions = []
    else:
        collisions=collisions.tolist()

    return sim, extras, outputs, static_args, control, collisions

def total_sim(static_args,control):

    total_outputs = np.sum(control['N_stages'])+1+control['N_output_extra']
    num_bodies = static_args['num_planets']+static_args['num_asteroids']+1
    collisions=np.array([])
    collisions=collisions.tolist()

    start_index = -1
    ## Load Stage Properly
    if(control['to_load']):
        print("Loading from single simulation set...",flush=True)
        if(control['filename'][-6:] == "extend"):
            sim, extras, outputs, _, _, collisions = load_sim(control['filename'],control['filepath'])
            sim.integrator = control['integrator']
            if(control['integrator'] == 'trace'):
                sim.dt = 0.1
        else:
            sim, extras, outputs, static_args, control, collisions = load_sim(control['filename'],control['filepath'])
        if(control['gr']): print(extras.get_force("gr"))
        print("Current Time:  "+str(sim.t))
        print("Original Time: "+str(outputs['ti'][0]))
    else:
        ## Setup simulation    
        sim, extras = setup_sim(static_args,control)
        outputs = initialize_outputs(total_outputs,num_bodies,
                                     nones=True,gr=control['gr'],tcl=control['tcl'])
        update_outputs(outputs,-1,sim,extras,static_args,num_bodies=num_bodies,gr=control['gr'],tcl=control['tcl'])
        start_index = 0
    save_sim(sim,extras,outputs,static_args,control,collisions)
    print("Simulation Instantiated",flush=True)
    ps = sim.particles
    if(control['debug']):
       alutil.debug_particles(ps,"DEBUG",static_args)

    #sim.integrate(100)
    #for i,p in enumerate(ps):
    #    if(i != 0):
    #        print("   " +"Particle "+ str(p.hash) + " | min_dist: " + str(p.params['min_distance']))

    ## Setup simulation controls
    sim.integrator = control['integrator']
    sim.ri_bs.eps_rel = control['eps_rel']
    sim.ri_bs.eps_abs = control['eps_abs']

    ## May need to be changed later
    sim.configure_box(control['box_size'])             
    sim.boundary = "open"
    sim.collision = control['collision_type']        

    staging_functions = []

    ## See python documentation https://docs.python.org/3/tutorial/inputoutput.html#reading-and-writing-files
    ## for usage of f.write()
    with open(control['filepath']+control['filename']+"seedfile"+".txt",'w') as f:
        f.write("Seed (Planetary): "+str(control['seed'])+'\n')
        f.write("Seed (Asteroids): "+str(control['seed']+control['seed_mod']))
        print("File Printed")

    ## Staging
    staging_functions = []
            
    t_initial = 0
    for i in range(control['num_stages']):
        staging_functions.append([alsf.blank_function,   alsf.blank_function])
        staging_functions[i][0] = alsf.staging_functions.return_function(control['sf_initial'][i])
        staging_functions[i][1] = alsf.staging_functions.return_function(control['sf_bysteps'][i])
        
        if(static_args['stage_times'][i] > 0):
            if(sim.t > t_initial+static_args['stage_times'][i]):
                print("Stage "+str(i+1)+" completed",flush=True)
            else:
                print("Stage "+str(i+1)+" begun",flush=True)
                sim, extras, outputs, static_args, control, collisions = stage_sim(sim,extras,outputs,static_args,control,collisions,
                                        i,staging_functions[i][0],staging_functions[i][1],
                                        t_initial=t_initial,start_index=start_index)
        else:
            print("Stage "+str(i+1)+" passed; stage_time<=0")
        t_initial = np.sum(static_args['stage_times'][:i+1])

#### Generic Staging Function
def stage_sim(sim,extras,outputs,static_args,control,collisions,
                stage_num,initial_function,staging_function,
                start_index=0,t_initial=0):

    integration_time = static_args['stage_times'][stage_num]
    N = control['N_stages'][stage_num]
    N_read = control['N_read'][stage_num]

    ps = sim.particles
    if(start_index == 0):
        initial_function(sim, extras, ps, t_initial, static_args)
    elif(start_index == -1):
        start_index = 0

    def merge_mass_sim_folder(sim_pointer,collision,collisions=collisions,control=control,static_args=static_args,extras=extras,outputs=outputs):
        sim = sim_pointer.contents           # get simulation object from pointer
        ps = sim.particles
        
        ## INDICES
        ip1 = collision.p1
        ip2 = collision.p2

        ## Append collision
        if ((ip1 != 0) and (ip2 != 0)):
            event = alstats.collision(sim.t,alstats.collision_event(1))
        else:
            event = alstats.collision(sim.t,alstats.collision_event(2))
        
        if(ps[ip1].m >= 0.5*alc.neptune_mass and ps[ip2].m >= 0.5*alc.neptune_mass ):
            collisions.append(event)
        
        if(control['printfile']):
            save_sim(sim,extras,outputs,static_args,control,collisions)
            print("Collision flagged at index i="+str(outputs['index']),flush=True)
            update_outputs(outputs,-1,sim,extras,static_args,num_bodies=num_asteroids+num_planets+1,gr=control['gr'],tcl=control['tcl'])

        result = alcf.merge_mass(sim_pointer,collision,collision_array=collisions,
                               filename=(control['filepath']+"col"+control['filename']),
                               printfile=control['printfile'],tcl=control['tcl'])

        #print(sim.status(),flush=True)

        return 0

    sim.collision_resolve_keep_sorted = False
    sim.collision_resolve = merge_mass_sim_folder

    tau_factor = static_args['tau_factor']
    tau_exp_cutoff_timescale = static_args['tau_exp_cutoff_timescale']
    stage_times = static_args['stage_times']
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    resonant_int = static_args['resonant_int']
    resonant_order = static_args['resonant_order']

    print("Current Time:  "+str(sim.t))
    if(N_read == 0): N_read = 2*N
    print("N, # outputs:  "+str((int(N),int(N/(N_read)))))

    times = np.linspace(t_initial,t_initial+integration_time,N+start_index+1)
    stepsize = times[1]-times[0]
    print(t_initial,sim.t)
    print("Stepsize: "+str(stepsize))

    ## Run simulation
    if(control['printfile']):
        save_sim(sim,extras,outputs,static_args,control,collisions)
        sim, extras, outputs, static_args, control, collisions = load_sim(control['filename'],control['filepath'],verbose=False)
        sim.collision_resolve = lambda s,c: merge_mass_sim_folder(s,c,extras=extras,collisions=collisions,control=control,static_args=static_args,outputs=outputs)
    ## REMARK: modifying each step, for functions not added in rebound (specifically, stage 2 is the only one this matters for)
    filespacing = int(N_read)
    for i,timei in enumerate(times):
        if(i <= start_index):
            continue
        if(timei < sim.t):
            if(control['percentage_print'] == True):
                print('{:5s}'.format(str(len(ps)-1))+'{:0.5f}'.format((100*i/(N+start_index)))+"% : loaded "+str(timei),flush=True)
            continue

        #print(str(sim.t)+"/"+str(timei))
        starttime = time.time()
        startsteps = sim.steps_done
        if(control['fine_timestep_control'] == 1):
            sim.integrate(timei)
            update_outputs(outputs,-1,sim,extras,static_args,num_bodies=num_asteroids+num_planets+1,gr=control['gr'],tcl=control['tcl'])
            if(control['printfile']):
                save_sim(sim,extras,outputs,static_args,control,collisions)
                sim, extras, outputs, static_args, control, collisions = load_sim(control['filename'],control['filepath'],verbose=False)
                sim.collision_resolve = lambda s,c: merge_mass_sim_folder(s,c,extras=extras,collisions=collisions,control=control,static_args=static_args,outputs=outputs)
        else:
            startwalltime = time.time()
            fine_index = 0
            walltimesteps = 0
            while(sim.t < timei):
                fine_time = (times[i] - times[i-1])/control['fine_timestep_control']*(fine_index+1) + times[i-1]
                sim.integrate(fine_time)
                if(time.time() - startwalltime > control['walltime']):
                    walltimesteps += 1
                    update_outputs(outputs,-1,sim,extras,static_args,num_bodies=num_asteroids+num_planets+1,gr=control['gr'],tcl=control['tcl'])
                    if(control['printfile']):
                        save_sim(sim,extras,outputs,static_args,control,collisions)
                        sim, extras, outputs, static_args, control, collisions = load_sim(control['filename'],control['filepath'],verbose=False)
                        sim.collision_resolve = lambda s,c: merge_mass_sim_folder(s,c,extras=extras,collisions=collisions,control=control,static_args=static_args,outputs=outputs)
                    startwalltime = time.time()
                fine_index += 1
            update_outputs(outputs,-1,sim,extras,static_args,num_bodies=num_asteroids+num_planets+1,gr=control['gr'],tcl=control['tcl'])
            if(control['printfile']):
                save_sim(sim,extras,outputs,static_args,control,collisions)
                sim, extras, outputs, static_args, control, collisions = load_sim(control['filename'],control['filepath'],verbose=False)
                sim.collision_resolve = lambda s,c: merge_mass_sim_folder(s,c,extras=extras,collisions=collisions,control=control,static_args=static_args,outputs=outputs)
        endtime = time.time()
        endsteps = sim.steps_done

        ps = sim.particles

        ## Debug
        if(control['percentage_print'] == True):
            printstring = ('{:5s}'.format(str(len(ps)-1))+'{:0.3f}'.format((100*i/(N+start_index)))+"% : "
                  +'{:>12s}'.format('{:0.5f}'.format((endtime-starttime)))+" s since last tick "
                  +"["+str(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1000)+" MB"+"]"+" : "+'{:>8s}'.format(str(endsteps-startsteps))+" steps")
            if(control['fine_timestep_control'] != 1): printstring += " / "+str(walltimesteps)+" additional outputs"
            print(printstring,flush=True)
        if((i%filespacing == 0) and control['debug']):
            alplot.reboundx_resonance_plot(## Output Parameters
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
                    "Debug :: current_stage",
                    locstring=control['locstring'],
                    use_bounds=True,
                    bounds=[t_initial,t_initial+integration_time])
            
            print(collisions)

            print(" ---- " + '{:0.5f}'.format((100*i/(N+start_index)))+"%" +" ---- ")
            for i,p in enumerate(ps):
                if(i != 0):
                    print("   " +"Particle "+ str(p.hash) + " | min_dist: " + str(p.params['min_distance']))

        staging_function(sim, extras, ps, t_initial, static_args)

    alplot.reboundx_resonance_plot(## Output Parameters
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
                            "Debug :: all_stages",
                            locstring=control['locstring'])
    
    return sim, extras, outputs, static_args, control, collisions

if __name__ == '__main__':
    parser = argparse.ArgumentParser(prog='sim.py')
    parser.add_argument("run_id", nargs=1, help="ID Number (-1 -> no ID number)",type=int)
    parser.add_argument("filename", nargs='+', help="Filename of parameter list following standards for this module")
    args = parser.parse_args()

    output_string = "output/"
    for arg in args.filename:
        parameters = alrp.read_params(arg)
        num_runs = int(parameters["runs"])

        ### TRYING TO FIGURE OUT HOW TO QUEUE FILES
        file_array = []
        for i in range((num_runs)):
            locstring = parameters["locstring"]
            filename = parameters["filename"]
            try:
                os.makedirs(output_string+locstring+"/")
            except:
                pass
            file_array.append(open(output_string+locstring+"/"+"out"+"{:04d}".format(i+args.run_id[0])+".txt",'w'))

        seed_mod_gen = alsimt.isBool(parameters["seed_mod_gen"])
        seed_mod_list = []
        if(seed_mod_gen == False):
            seed_mod_list = np.fromstring(parameters["seed_list"].strip('[]'),dtype=int,sep=' ')

        def run_sims(num_sim,file_array=file_array):
            print(output_string+locstring)
            sys.stdout = file_array[num_sim]
            filename_mod = ""
            if(filename_mod != -1):
                filename_mod = "{:03d}".format(args.run_id[0])+"N"
            print(filename_mod)
            print("Simulation "+str(num_sim),flush=True)
            print("----")
            print("Begin Simulation",flush=True)

            if(seed_mod_gen):
                random_generator = np.random.default_rng()
                s_args,control = alsimt.generate_static_args_from_params(parameters,filename_mod=filename_mod,
                    seed_mod2=random_generator.integers(0,2147483647))
                total_sim(s_args,control)
            else:
                s_args,control = alsimt.generate_static_args_from_params(parameters,filename_mod=filename_mod,
                    seed_mod2=seed_mod_list[num_sim])
                total_sim(s_args,control)

            print("End Simulation",flush=True)

        for i in range((num_runs)):
            run_sims(i)
        
        for i in range((num_runs)):
            file_array[i].close()
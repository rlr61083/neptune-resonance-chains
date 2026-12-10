##### Code
from enum import Enum
import copy as copy

##### Mathematics
import numpy as np
import scipy as scipy
import math as m
import time as time

##### Astro
import astropy as ap
import astropy.constants as apc
import astropy.units as apu

import local.archive.sim.constants as alc
import local.archive.sim.util as alutil

def count_survivors(outputs,static_args):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    
    planets_survived = 0
    asteroids_survived = 0
    indices_survived = []

    final_masses = outputs['ms'][-1]
    for index, mass in enumerate(final_masses):
        if not(np.isnan(mass)):
            indices_survived.append(index)
            if(index < num_planets):
                planets_survived += 1
            elif(index < num_planets+num_asteroids):
                asteroids_survived += 1

    return planets_survived, asteroids_survived, indices_survived

### Equation in the form given by Obertas et al. 2017 (doi:10.1016/j.icarus.2017.04.010)
def gladman_destabilization_time(outputs,static_args,verbose=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    stellar_mass = static_args['stellar_mass']

    output_ti = outputs['ti']
    output_as = outputs['as']
    output_ms = outputs['ms']

    if not(len(output_ms[0]) > num_planets+num_asteroids):
        output_ti = np.nanmean(output_ti, axis=1)
        if(verbose):
            print("Old outputs; no stellar mass")

    valid_tis = []

    for i in range((num_planets-1)):
        ai = output_as[:,i]
        aj = output_as[:,i+1]
        M_pi = output_ms[:,i]
        M_pj = output_ms[:,i+1]

        pair_mhr, X = alutil.MHR(ai,aj,M_pi,M_pj,stellar_mass)
        DC = 2*np.sqrt(3)/(1+2*np.sqrt(3)*X)
        maximal_mhr = (aj-ai)/DC

        mhr_ratio = pair_mhr/maximal_mhr
        
        ti_mask = mhr_ratio > 1
        disrupted_tis = (output_ti[ti_mask])
        if(len(disrupted_tis) > 0):
            valid_tis.append(disrupted_tis[0])
        else:
            if(verbose):
                print("No P"+str(i+2)+"-P"+str(i+1)+" disruption")
    if(len(valid_tis) > 0):
        valid_tis = np.array(valid_tis)
        return np.min(valid_tis)
    else:
        return np.inf

def delta_destabilization_time(outputs,static_args,N=1,verbose=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    stellar_mass = static_args['stellar_mass']

    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']
    output_ms = outputs['ms']

    if not(len(output_ms[0]) > num_planets+num_asteroids):
        output_ti = np.nanmean(output_ti, axis=1)
        if(verbose):
            print("Old outputs; no stellar mass")

    valid_tis = []

    for i in range((num_planets-1)):
        ai = output_as[:,i]
        aj = output_as[:,i+1]
        ei = output_es[:,i]
        ej = output_es[:,i+1]
        M_pi = output_ms[:,i]
        M_pj = output_ms[:,i+1]

        pair_mhr, X = alutil.MHR(ai,aj,M_pi,M_pj,stellar_mass)
        delta = aj*(1-ej) - ai*(1+ei)

        ti_mask = N*pair_mhr > delta
        disrupted_tis = (output_ti[ti_mask])
        if(len(disrupted_tis) > 0):
            valid_tis.append(disrupted_tis[0])
        else:
            if(verbose):
                print("No P"+str(i+2)+"-P"+str(i+1)+" delta disruption")
    if(len(valid_tis) > 0):
        valid_tis = np.array(valid_tis)
        return np.min(valid_tis)
    else:
        return np.inf

def a_passage_time(outputs,static_args,a=0.1,verbose=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']

    output_ti = outputs['ti']
    output_ms = outputs['ms']

    if not(len(output_ms[0]) > num_planets+num_asteroids):
        output_ti = np.nanmean(output_ti, axis=1)
        if(verbose):
            print("Old outputs; no stellar mass")

    valid_tis = []

    for i in range(num_planets):
        mindisti = outputs['mindist'][:,i]

        ti_mask = mindisti < a
        inside_tis = (output_ti[ti_mask])
        if(len(inside_tis) > 0):
            valid_tis.append(inside_tis[0])
        else:
            if(verbose):
                print("P"+str(i+1)+"not inside a="+str(a))

    if(len(valid_tis) > 0):
        valid_tis = np.array(valid_tis)
        return np.min(valid_tis)
    else:
        return np.inf
    
def maximum_orbit_bounds(outputs,static_args,verbose=False):
    num_planets = static_args['num_planets']
    output_as = outputs['as']
    output_es = outputs['es']

    ai = output_as[:,:num_planets]
    ei = output_es[:,:num_planets]
        
    peri = alutil.perihelion(ai,ei)
    apo  = alutil.aphelion(ai,ei)

    peri_min = np.array([alutil.propagate_min_values(peri.T[i])[0] for i in range(num_planets)]).T
    apo_max  = np.array([alutil.propagate_max_values( apo.T[i])[0] for i in range(num_planets)]).T

    return peri_min,apo_max

def maximum_orbit_bounds_ast(outputs,static_args,verbose=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    output_as = outputs['as']
    output_es = outputs['es']

    ai = output_as[:,num_planets:]
    ei = output_es[:,num_planets:]
        
    peri = alutil.perihelion(ai,ei)
    apo  = alutil.aphelion(ai,ei)

    peri_min = np.array([alutil.propagate_min_values(peri.T[i])[0] for i in range(num_asteroids)]).T
    apo_max  = np.array([alutil.propagate_max_values( apo.T[i])[0] for i in range(num_asteroids)]).T

    return peri_min,apo_max

def gen_stats_at_approach(outputs,static_args,au_min=0.1,t_max=np.inf,verbose=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']
    output_is = outputs['is']
    output_ps = outputs['ps']
    output_ws = outputs['ws']
    output_ls = outputs['ls']
    output_ms = outputs['ms']
    output_Os = outputs['Os']

    if not(len(output_ms[0]) > num_planets+num_asteroids):
        output_ti = np.nanmean(output_ti, axis=1)
        if(verbose):
            print("Old outputs; no stellar mass")

    ti = output_ti 
    ai = output_as[:,:num_planets+num_asteroids]
    ei = output_es[:,:num_planets+num_asteroids]
    ii = output_is[:,:num_planets+num_asteroids]
    pi = output_ps[:,:num_planets+num_asteroids]
    wi = output_ws[:,:num_planets+num_asteroids]
    li = output_ls[:,:num_planets+num_asteroids]
    mi = output_ms[:,:num_planets+num_asteroids]
    Oi = output_Os[:,:num_planets+num_asteroids] 

    mindisti = outputs['mindist'][:,:num_planets+num_asteroids] 

    num_incs_planets = 0
    num_incs_asteroids = 0 
    num_incs = 0
    
    approach_ts = np.full(num_planets+num_asteroids,np.nan)
    approach_as = np.full(num_planets+num_asteroids,np.nan)
    approach_es = np.full(num_planets+num_asteroids,np.nan)
    approach_is = np.full(num_planets+num_asteroids,np.nan)
    approach_ps = np.full(num_planets+num_asteroids,np.nan)
    approach_ws = np.full(num_planets+num_asteroids,np.nan)
    approach_ls = np.full(num_planets+num_asteroids,np.nan)
    approach_ms = np.full(num_planets+num_asteroids,np.nan)
    approach_Os = np.full(num_planets+num_asteroids,np.nan)

    for j in range(num_planets+num_asteroids):
        a_min = au_min ## AU
        is_approach = True
        for k, a in enumerate(mindisti.T[j]):
            if a < a_min and ti[k] < t_max and is_approach:

                #print(j+1,ti[k],ai[k][j]*(1-ei[k][j]),ai[k-1][j]*(1-ei[k-1][j]),ii[k][j],ii[k-1][j])

                approach_ts[j] = ti[k]
                approach_as[j] = ai[k][j]
                approach_es[j] = ei[k][j]
                approach_is[j] = ii[k][j]
                approach_ps[j] = pi[k][j]
                approach_ws[j] = wi[k][j]
                approach_ls[j] = li[k][j]
                approach_ms[j] = mi[k][j]
                approach_Os[j] = Oi[k][j]
                #print(str(j+1),ti[k],a,approach_is[j]*180.0/np.pi)
                
                is_approach = False
                num_incs += 1
                if(j < num_planets):
                    num_incs_planets += 1
                else:
                    num_incs_asteroids += 1

    approach_outputs={}
    approach_outputs['ts'] = approach_ts
    approach_outputs['as'] = approach_as
    approach_outputs['es'] = approach_es
    approach_outputs['is'] = approach_is
    approach_outputs['ps'] = approach_ps
    approach_outputs['ws'] = approach_ws
    approach_outputs['ls'] = approach_ls
    approach_outputs['ms'] = approach_ms
    approach_outputs['Os'] = approach_Os

    #print(approach_outputs['ts'][:5],approach_outputs['is'][:5])

    return approach_outputs, num_incs

## Read for planetplanetesimalcollisionerror
def contains_planetplanetesimalcollisionerror(outputs,static_args,verbose=True):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    if(num_asteroids == 0): return False
    mi = outputs['ms']

    mi_ast = mi[:,num_planets:num_planets+num_asteroids]

    mi_ast_mask = mi_ast > alc.neptune_mass
    mi_ast_max = np.max(mi_ast_mask)

    if(verbose):
        print(str(np.max(mi_ast_mask,axis=0)))
    if(mi_ast_max): return True
    else: return False
    
def spacing():
    return None

def track_events(outputs,static_args,destab_time,verbose=False,archive_save=True):
    num_planets = static_args['num_planets']

    destab_index = -1

    event_ar = []
    index_ar = []
    body_ar = []
    t_ej_ar = []
    N_ej_ar = []

    nan_count = np.sum(np.isnan(outputs['ms'][0][0:num_planets])) ## In case there are non-zero NaN planets at the beginning; this should not occur, though
    for i in range(len(outputs['ms'])):
        time = outputs['ti'][i]
        if(archive_save == False):
            time = np.nanmean(time, axis=0)

        if(time >= destab_time) and (destab_index == -1):
            destab_index = i

        nan_count_i = np.sum(np.isnan(outputs['ms'][i][0:num_planets]))
        
        if(nan_count_i > nan_count):
            events, indices_affected = process_event(outputs,static_args,i,verbose=verbose,archive_save=archive_save)

            #print(len(events),len(indices_affected))

            for j,event in enumerate(events):
                k = indices_affected[j]
                
                event_ar.append(event)
                index_ar.append(i)
                body_ar.append(k)

                if(archive_save == True):
                    ### Compute N_ej; bonan pu and dong lai 2021
                    if(event.collision_e == collision_event.E):
                        t_ej = time - destab_time
                        t_ej_ar.append(t_ej)

                        x = outputs['ti'][destab_index:i]
                        y = 1/outputs['ps'][destab_index:i,k]

                        #print(k,x,y)

                        N_ej = scipy.integrate.simpson(y,x=x)
                        N_ej_ar.append(N_ej)

        nan_count = nan_count_i

    if(verbose):
        print("Ouch")

    return event_ar,index_ar,body_ar,t_ej_ar,N_ej_ar

def process_event(outputs,static_args,i,verbose=False,archive_save=True,experimental=False):
    ## EXPERIMENTAL ARGUMENT: using sim_tides.py or if outputting at collision, this should be True
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    planet_masses = static_args['planet_masses']

    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']
    output_ms = outputs['ms']


    ti = output_ti
    ai = output_as[:,:num_planets]
    ei = output_es[:,:num_planets]
    mi = output_ms[:,:num_planets]

    Ei = []
    if(experimental):
        output_Es = outputs['Es']
        Ei = output_Es

    if not(len(output_ms[0]) > num_planets+num_asteroids):
        mstar = np.zeros(len(ti))
        ti = np.nanmean(output_ti, axis=1)
        if(verbose):
            print("No stellar mass; only counting scatterings")
            print("Old outputs; no stellar mass")
    mstar = output_ms[:,-1]

    peri = alutil.perihelion(ai,ei)
    apo  = alutil.aphelion(ai,ei)

    events = []
    indices_affected = []

    for j in range((num_planets)):
        if (np.isnan(mi[i][j])) and (not (np.isnan(mi[i-1][j]))):
            indices_affected.append(j)
    
    mis_old = copy.deepcopy(mi[i-1])
    mstar_old = copy.deepcopy(mstar[i-1])

    if(experimental):
        mis_old = copy.deepcopy(mi[i-2])
        mstar_old = copy.deepcopy(mstar[i-2])

    for j in indices_affected:
        collision_determined = False
        #print(ti[i-1],ai[i-1][j],ei[i-1][j],mi[i-1][j],peri[i-1][j],apo[i-1][j])
        ## Check p-p collisions
        for k in range((num_planets)):
            #print(j,mi[i-2][k],mi[i-1][k],mi[i][k])
            if (j != k):
                dM = mi[i][k] - mis_old[k]
                ## print(dM)
                if (dM > 0.95*mis_old[j] and collision_determined==False):
                    collision_determined = True
                    event = collision(np.nanmean(ti[i]),collision_event(1))
                    events.append(event)

                    ## 
                    mis_old[k] += mis_old[j]
        #print(len(events))
        ## Check solar collisions / ejections
        if (collision_determined == False):
            ## ARCHIVE TRUE
            if(archive_save):
                dM = mstar[i] - mstar_old
                if (dM > 0.95*mis_old[j]):
                    collision_determined = True
                    event = collision(np.nanmean(ti[i]),collision_event(2))
                    events.append(event)

                    ##
                    mstar_old += mis_old[j]
                #elif(experimental):
                #    dE = (Ei[i] - Ei[i-1])/Ei[j] 
                #    if():
                else:
                    #print((apo[i-1][j] < 10 or peri[i-1][j] < 0.1))
                    collision_determined = True
                    event = collision(np.nanmean(ti[i]),collision_event(3))
                    events.append(event)
            ## SIM ESTIMATE
            else:
                if verbose: print(j,peri[i-1][j],apo[i-1][j])
                if ((apo[i-1][j] < 10 or peri[i-1][j] < 0.1) and apo[i-1][j] > 0):
                    collision_determined = True
                    event = collision(np.nanmean(ti[i]),collision_event(2))
                    events.append(event)
                else:
                    collision_determined = True
                    event = collision(np.nanmean(ti[i]),collision_event(3))
                    events.append(event)
    
    if(verbose):
        for event in events:
            print(event.collision_e)

    return events, indices_affected

class collision():
    def __init__(self,time,collision_e):
        self.time = time
        self.collision_e = collision_e

    def __str__(self):
        return str(self.collision_e)

class collision_event(Enum):
    ERROR   = 0
    C       = 1
    CS      = 2
    E       = 3

def planetesimal_flux(outputs,static_args,verbose=True):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    
    output_ti = outputs['ti']
    if not(len(outputs['ms'][0]) > num_planets+num_asteroids):
        output_ti = np.nanmean(output_ti, axis=1)
        if(verbose):
            print("Old outputs; no stellar mass")

    ti = output_ti 

    ai = outputs['as']
    ei = outputs['es']
    mi = outputs['ms']
    pi = outputs['ps']

    ai_ast = ai[:,num_planets:num_planets+num_asteroids]
    ei_ast = ei[:,num_planets:num_planets+num_asteroids]
    mi_ast = mi[:,num_planets:num_planets+num_asteroids]
    pi_ast = pi[:,num_planets:num_planets+num_asteroids]

    peri_ast = alutil.perihelion(ai_ast,ei_ast)
    apo_ast  = alutil.aphelion(ai_ast,ei_ast)

    peri_ast_mask = peri_ast < 1
    apo_ast_mask = apo_ast > 1
    total_mask = peri_ast_mask*apo_ast_mask

    ## Flux = 1/surface ares * number of inwards crossings per time ((1*1/P) frequency of crossings*timestep)
    flux = 1 / (4*np.pi) * np.sum(1*(1/pi_ast*total_mask)*(ti[1]-ti[0]),axis=1)

    return flux

def get_proj_dist(outputs,static_args):
    num_planets = static_args['num_planets']
    planet_as = outputs['as'][:,:num_planets]
    planet_es = outputs['es'][:,:num_planets]

    r_average = planet_as*(1+1/2*np.power(planet_es,2))

    return(r_average)

def get_stability_time(outputs,static_args,verbose=False,condition=0):
    num_planets = static_args['num_planets']
    ti = outputs['ti']
    ai = outputs['as'][:,:num_planets]
    ei = outputs['es'][:,:num_planets]

    peri = ai*(1-ei)

    stable = True
    current_time = ti[-1]
    for t in range(len(ti)-1):
        if(not stable):
            break
        j_index = -2-t
        current_time = ti[j_index]

        ## Simple condition
        if(condition == 0):
            frac_diff = np.abs(ai[j_index,:]-ai[-1,:])/ai[-1,:]
            if (np.any(frac_diff > 1e-2) or np.any(peri[j_index]<0.1)):
                #if verbose: 
                #    print("oops at t="+str(current_time))
                #    print(frac_diff)
                #    print(peri[j_index])
                stable=False

    stability_time = ti[-1] - current_time

    if verbose: print("^--- Stable over the last "+str(stability_time/1e6)+" Myr")

    return stability_time

def generate_stats(outputs,static_args=None,verbose=False,archive_save=True):
    
    if(static_args == None):
        print("Static Args Not Provided!")
        static_args = {}
        static_args['stellar_mass'] = 1
        static_args['num_planets'] = 5
        static_args['num_asteroids'] = 15

    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']

    #print(static_args['filename'])
    #print(outputs)

    error = contains_planetplanetesimalcollisionerror(outputs,static_args,verbose=verbose)
    if(error):
        print("WARNING: PLANETESIMAL COLLISION ERROR")

    ## Calculations
    planets_survived, asteroids_survived, indices_survived = count_survivors(outputs,static_args)
    #gl_destabilization_time = gladman_destabilization_time(outputs,static_args,verbose=verbose) ## VALID ONLY IN 0 ECCENTRICITY CASE
    de_destabilization_time = delta_destabilization_time(outputs,static_args,verbose=verbose,N=1)
    #de2_destabilization_time = delta_destabilization_time(outputs,static_args,verbose=verbose,N=2)
    #de05_destabilization_time = delta_destabilization_time(outputs,static_args,verbose=verbose,N=0.5)

    a_002_time = a_passage_time(outputs,static_args,a=0.1)
    a_01_time = a_passage_time(outputs,static_args,a=0.1)
    a_03_time = a_passage_time(outputs,static_args,a=0.3)
    a_05_time = a_passage_time(outputs,static_args,a=0.5)

    i_002, ni_002 = gen_stats_at_approach(outputs,static_args,au_min=0.02)
    i_003, ni_003 = gen_stats_at_approach(outputs,static_args,au_min=0.03)
    i_01, ni_01 = gen_stats_at_approach(outputs,static_args,au_min=0.1)
    i_03, ni_03 = gen_stats_at_approach(outputs,static_args,au_min=0.3)
    i_05, ni_05 = gen_stats_at_approach(outputs,static_args,au_min=0.5)

    peri_min = outputs['mindist'][:,:num_planets]
    peri_min_ast = outputs['mindist'][:,num_planets:num_planets+num_asteroids]

    ## Propagate minimum values through NaN values after planet/asteroid is lost
    if(num_planets != 0):
        peri_min = np.array([alutil.propagate_min_values(peri_min.T[i])[0] for i in range(num_planets)]).T
    if(num_asteroids != 0):
        peri_min_ast = np.array([alutil.propagate_min_values(peri_min_ast.T[i])[0] for i in range(num_planets)]).T

    #peri_min,apo_max = maximum_orbit_bounds(outputs,static_args)
    #peri_min_ast,apo_max_ast = maximum_orbit_bounds_ast(outputs,static_args)

    destab_time = de_destabilization_time
    events, index_ar, body_ar, t_ej_ar, N_ej_ar = track_events(outputs,static_args,destab_time,archive_save=archive_save,verbose=verbose)

    flux = planetesimal_flux(outputs,static_args,verbose=verbose)

    #import local.lorusso.stats.stats as lstat
    #events = lstat.track_events(outputs,static_args)
    initial_as = []
    initial_es = []
    destabi_as = []
    destabi_es = []
    if(np.inf != (destab_time)):
        destab_index = np.nonzero(outputs['ti'] == destab_time)[0][0]
        initial_index = np.nonzero(outputs['ti'] == 5e6)[0][0]
        #print(initial_index,flush=True)
        #print(destab_index,flush=True)
        for initial_a in outputs['as'][initial_index,:num_planets]:
            initial_as.append(initial_a)
        for initial_e in outputs['es'][initial_index,:num_planets]:
            initial_es.append(initial_e)
        for destabi_a in outputs['as'][destab_index-1,:num_planets]:
            destabi_as.append(destabi_a)
        for destabi_e in outputs['es'][destab_index-1,:num_planets]:
            destabi_es.append(destabi_e)
        #print(initial_as)
        #print(destabi_as)

    ## Package stats into dictionary
    sim_stats = {}
    #sim_stats['outputs'] = outputs
    sim_stats['static_args'] = static_args
    sim_stats['planets_survived'] = planets_survived
    sim_stats['asteroids_survived'] = asteroids_survived
    sim_stats['indices_survived'] = indices_survived
    #sim_stats['gladman_destabilization_time'] = gl_destabilization_time
    sim_stats['delta_destabilization_time'] = de_destabilization_time
    #sim_stats['delta2_destabilization_time'] = de2_destabilization_time
    #sim_stats['delta05_destabilization_time'] = de05_destabilization_time

    sim_stats['initial_as'] = np.array(initial_as)
    sim_stats['initial_es'] = np.array(initial_es)
    sim_stats['destabi_as'] = np.array(destabi_as)
    sim_stats['destabi_es'] = np.array(destabi_es)

    ## Track times when planets interior to a
    sim_stats['a_002_time'] = a_002_time
    sim_stats['a_01_time'] = a_01_time
    sim_stats['a_03_time'] = a_03_time
    sim_stats['a_05_time'] = a_05_time

    ## Stats at moment of entry into a
    sim_stats['i_002_outputs'] = i_002
    sim_stats['i_003_outputs'] = i_003
    sim_stats['i_01_outputs'] = i_01
    sim_stats['i_03_outputs'] = i_03
    sim_stats['i_05_outputs'] = i_05
    
    sim_stats['i_002_n'] = ni_002
    sim_stats['i_003_n'] = ni_003
    sim_stats['i_01_n'] = ni_01
    sim_stats['i_03_n'] = ni_03
    sim_stats['i_05_n'] = ni_05

    #print(a_002_time,i_002['is'])

    sim_stats['proj_dist'] = get_proj_dist(outputs,static_args)
    sim_stats['stability_time'] = get_stability_time(outputs,static_args,verbose=False)

    sim_stats['peri_min'] = peri_min
    #sim_stats['apo_max'] = apo_max

    sim_stats['peri_min_ast'] = peri_min_ast
    #sim_stats['apo_max_ast'] = apo_max_ast

    sim_stats['flux'] = flux

    sim_stats['ti'] = outputs['ti']

    sim_stats['ti_final'] = outputs['ti'][-1]
    sim_stats['as_final'] = outputs['as'][-1][indices_survived]
    sim_stats['es_final'] = outputs['es'][-1][indices_survived]
    sim_stats['is_final'] = outputs['is'][-1][indices_survived]
    sim_stats['ps_final'] = outputs['ps'][-1][indices_survived]
    sim_stats['ws_final'] = outputs['ws'][-1][indices_survived]
    sim_stats['ls_final'] = outputs['ls'][-1][indices_survived]
    sim_stats['ms_final'] = outputs['ms'][-1][indices_survived]
    try:
        sim_stats['Os_final'] = outputs['Os'][-1][indices_survived]
        sim_stats['Es_final'] = outputs['Es'][-1]
    except:
        print("Simulation is 2D or predates addition of energies. Recommend re-instantiation with energies")

    sim_stats['events'] = events
    sim_stats['t_ej_ar'] = t_ej_ar
    sim_stats['N_ej_ar'] = N_ej_ar

    ## Print statistics
    #if(verbose):
    #    print(sim_stats)

    return sim_stats

def generate_stats_ar(outputs_ar,static_args_ar=None,verbose=False):
    stats_ar = []
    for i,outputs in enumerate(outputs_ar):
        if(verbose):
            print("Index "+str(i))
        if(static_args_ar == None):
            stats_ar.append(generate_stats(outputs,verbose=verbose))
        else:
            stats_ar.append(generate_stats(outputs,verbose=verbose,static_args=static_args_ar[i]))
    return stats_ar

## Class for probability distribution functions; we define several for lstats here.
## RMK: linear_pdf should be a function taking a numpy array x which returns the 
## probability distribution function on a linear scale.
class distribution:
    def __init__(self,linear_pdf):
        self.linear_pdf = linear_pdf
    def get_linear_pdf(self,x): ## Inputs are in linear-scale (i.e., -1 = -1, 1 = 1)
        return self.linear_pdf(x)
    def get_log_pdf(self,x): ## Inputs are in log-scale (i.e., -1 = 0.1, 1 = 10)
        return self.linear_pdf(np.exp(x))*np.exp(x)

class uniform(distribution):
    def __init__(self,bounds=[0,1]):
        a = bounds[0]
        b = bounds[1]
        F = lambda x: x ## integrated probability density function
        self.C = 1/(F(b)-F(a))

        def linear_pdf(x):
            x = np.copy(x)
            mask = (x >= bounds[0])*(x <= bounds[1])
            x = np.isfinite(x)*mask
            x = x*self.C
            return x

        distribution.__init__(self, linear_pdf)

class log_uniform(distribution):
    def __init__(self,bounds=[1e-1,1]):
        a = bounds[0]
        b = bounds[1]
        F = lambda x: (np.log(x)) ## integrated probability density function
        self.C = 1/(F(b)-F(a))

        def linear_pdf(x):
            x = np.copy(x)
            mask = (x >= bounds[0])*(x <= bounds[1])
            x[mask] = 1/x[mask]
            x = x*mask
            x = x*self.C
            return x

        distribution.__init__(self, linear_pdf)

class rayleigh(distribution):
    def __init__(self,sigma=1):
        self.C = 1/np.power(sigma,2)

        def linear_pdf(x):
            x = np.copy(x)
            x = x*np.exp(-np.power(x,2)/(2*np.power(sigma,2)))
            x = x*self.C
            return x

        distribution.__init__(self, linear_pdf)

def mad(array):
    mad = np.median(np.abs(array - np.median(array)))
    return mad
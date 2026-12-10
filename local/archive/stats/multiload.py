import os

##### Mathematics
import numpy as np
import math as m
import time as time

import resource as resource
import tracemalloc

import rebound as rebound

import matplotlib.pyplot as plt

import local.archive.plot.plot as alplot
import local.archive.plot.plottingfunctions as alpf
import local.archive.sim.constants as alc
import local.obsolete.sim as alsim
import local.archive.sim.util as alutil
import local.archive.stats.stats as alstats

## LOAD MULTIPLE SIMULATIONS
def load_multi_sim(filepath,filenames,numberstring="",load_old=False,history=False,folder_strings=['/s1','/s2','/s3','/s4'],verbose=True,mint=0,load_archive=False):
    sim_ar = []
    extras_ar = []
    ps_ar = []
    outputs_ar = []
    s_args_ar = []
    for filename in filenames: 
        if verbose: print("Started "+filename,flush=True)
        #snapshot1 = tracemalloc.take_snapshot()
        path = filepath+"/archive"+filename+numberstring+".bin"
        if(os.path.exists(path) and not history):
            if(verbose):
                print("Paths Approved")
        elif(history):
            path = filepath+folder_strings[-1]+"/archive"+filename+numberstring+".bin"
            if(os.path.exists(path)):
                if(verbose):
                    print("Paths Approved")
            else:
                print(path+" could not be found")
                continue
        else:
            print(path+" could not be found")
            continue

        sim,extras,ps,outputs = None,None,None,None
        ## combine all four stage outputs
        if(history):
            outputs = {}
            s_args = {}
            for i,folder in enumerate(folder_strings):
              
                archive, sim, extras, collisions, s_args = alsim.load_sim(filename,filepath+folder,verbose=verbose)
                num_planets = s_args['num_planets']
                num_asteroids = s_args['num_asteroids']
                outputs_i = alsim.gen_outputs(archive,num_bodies=num_planets+num_asteroids+1,nones=True,gr=s_args['gr'])
                ps = sim.particles
                if(load_archive == False): del archive

                if(i == 0):
                    outputs = outputs_i
                else:
                    outputs = alutil.concatenate_outputs(outputs,outputs_i)

            if(sim.t>=(mint)):
                #print(outputs['ti'])
                if(load_archive == False): sim_ar.append(sim)
                else: sim_ar.append(archive)
                extras_ar.append(extras)
                ps_ar.append(ps)
                outputs_ar.append(outputs)
                s_args_ar.append(s_args)
            else:
                print("Simulation "+str(filename)+" did not finish")
        ## load a single stage
        else:
            s_args = {}
            
            archive, sim, extras, collisions, s_args = alsim.load_sim(filename,filepath,verbose=verbose)
            num_planets = s_args['num_planets']
            num_asteroids = s_args['num_asteroids']
            outputs = alsim.gen_outputs(archive,num_bodies=num_planets+num_asteroids+1,nones=True,gr=s_args['gr'])
            if(load_archive == False): del archive
            
            if(load_archive == False): sim_ar.append(sim)
            else: sim_ar.append(archive)
            extras_ar.append(extras)
            ps_ar.append(ps)
            outputs_ar.append(outputs)
            s_args_ar.append(s_args)


        #snapshot2 = tracemalloc.take_snapshot()

        if(verbose==True):
            #top_stats = snapshot2.compare_to(snapshot1, 'lineno')

            print("[ Top 10 differences ]")
            #for stat in top_stats[:10]:
            #    print(stat)            

        #    print("Loaded "+path)
            print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        #    current, peak = tracemalloc.get_traced_memory()
        #    print(str(current/1e6)+" MB",str(peak/1e6)+" MB")
        #    tracemalloc.reset_peak()
            if(load_archive == False): print(sim_ar[-1].t,sim_ar[-1].t>=(1.46e8))
            else: print(sim_ar[-1][-1].t,sim_ar[-1][-1].t>=(1.46e8))

    return sim_ar, extras_ar, ps_ar, outputs_ar, s_args_ar

def load_from_filename_base(filepath,filename_base,num_to_load=10,numberstring="",load_old=False,history=False,folder_strings=['/s1','/s2','/s3','/s4'],verbose=True,array_to_load=False):
    filenames = []
    filename_mod = ""
    for i in range(num_to_load):
        if(array_to_load):
            filename_mod = "{:03d}".format(i+1)+"N"
        else:
            filename_mod = "{:03d}".format(i)+"N"
        filenames.append(filename_mod+filename_base)

    sim_ar, extras_ar, ps_ar, outputs_ar, s_args_ar = load_multi_sim(filepath,filenames,numberstring=numberstring,load_old=load_old,history=history,folder_strings=folder_strings,verbose=verbose)
    return sim_ar, extras_ar, ps_ar, outputs_ar, s_args_ar

### For loading sim, extras, ps from the same stage with outputoutput=false
def load_versions(filepath,filename,numberstrings=[],load_old=False):
    sim_ar = []
    extras_ar = []
    ps_ar = []
    s_args = None
    for numberstring in numberstrings: 
        sim,extras,ps = None,None,None

        _, sim, extras, _, s_args = alsim.load_sim(filename,filepath,numberstring=numberstring)
        ps = sim.particles

        sim_ar.append(sim)
        extras_ar.append(extras)
        ps_ar.append(ps)
    outputs=None
    archive,_,_,_,s_args = alsim.load_sim(filename,filepath,numberstring="")
    num_planets = s_args['num_planets']
    num_asteroids = s_args['num_asteroids']
    outputs = alsim.gen_outputs(archive,num_bodies=num_planets+num_asteroids+1,nones=True)
    del archive

    return sim_ar, extras_ar, ps_ar, outputs, s_args

if (__name__ == '__main__'):
    filepath = "data/obsolete"
    filename_base = "6n2m4a"
    sim_ar, extras_ar, ps_ar, outputs_ar, s_arg_ar = load_from_filename_base(filepath,filename_base,load_old=True,history=True,num_to_load=10)
    sim_ar2, extras_ar2, ps_ar2, outputs_ar2, _ = load_from_filename_base(filepath+"/s2",filename_base,load_old=True,history=False,num_to_load=10)
    stats_ar = alstats.generate_stats_ar(outputs_ar,verbose=False,lower_mass_bound=alc.earth_mass)
    stats_ar2 = alstats.generate_stats_ar(outputs_ar2,verbose=False,lower_mass_bound=alc.earth_mass)
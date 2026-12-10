import os

##### Mathematics
import numpy as np
import math as m
import time as time

import rebound as rebound

import matplotlib.pyplot as plt

import local.archive.plot.plot as lplot
import local.archive.plot.plottingfunctions as lpf
import local.archive.sim.constants as lc
import local.obsolete.toi1136.sim as lsim
import local.archive.sim.util as lutil
import local.archive.stats.stats as lstats

## LOAD MULTIPLE SIMULATIONS
def load_multi_sim(filepath,filenames,numberstring="",load_old=False,history=False,folder_strings=['/s1','/s2','/s3','/s4'],verbose=True):
    sim_ar = []
    extras_ar = []
    ps_ar = []
    outputs_ar = []
    s_args_ar = []
    for filename in filenames: 
        path = filepath+"/sim"+filename+numberstring+".bin"
        if(os.path.exists(path) and not history):
            if(verbose):
                print("Paths Approved")
        elif(history):
            path = filepath+folder_strings[-1]+"/sim"+filename+numberstring+".bin"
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
                
                if(load_old):
                    sim, extras, ps, outputs_i = lsim.load_sim_old(filename,filepath+folder,numberstring=numberstring,verbose=verbose)
                else:
                    sim, extras, ps, outputs_i, s_args = lsim.load_sim(filename,filepath+folder,numberstring=numberstring,verbose=verbose)

                if(i == 0):
                    outputs = outputs_i
                else:
                    outputs = lutil.concatenate_outputs(outputs,outputs_i)

            #print(outputs['ti'])
            sim_ar.append(sim)
            extras_ar.append(extras)
            ps_ar.append(ps)
            outputs_ar.append(outputs)
            s_args_ar.append(s_args)
        ## load a single stage
        else:
            s_args = {}
            if(load_old):
                sim, extras, ps, outputs = lsim.load_sim_old(filename,filepath,numberstring=numberstring,verbose=verbose)
            else:
                sim, extras, ps, outputs, s_args = lsim.load_sim(filename,filepath,numberstring=numberstring,verbose=verbose)

            sim_ar.append(sim)
            extras_ar.append(extras)
            ps_ar.append(ps)
            outputs_ar.append(outputs)
            s_args_ar.append(s_args)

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
        if(load_old):
            sim, extras, ps, _ = lsim.load_sim_old(filename,filepath,numberstring=numberstring)
        else:
            sim, extras, ps, _, _ = lsim.load_sim(filename,filepath,numberstring=numberstring)

        sim_ar.append(sim)
        extras_ar.append(extras)
        ps_ar.append(ps)
    outputs=None
    if(load_old):
        _,_,_,outputs = lsim.load_sim_old(filename,filepath,numberstring="")
    else:
        _,_,_,outputs,s_args = lsim.load_sim(filename,filepath,numberstring="")

    return sim_ar, extras_ar, ps_ar, outputs, s_args

if (__name__ == '__main__'):
    filepath = "../slate/slatebackup/jun18andbefore/resonant-chains/saves/fivebody_detail"
    filename_base = "a5N020332"
    sim_ar, extras_ar, ps_ar, outputs_ar, s_arg_ar = load_from_filename_base(filepath,filename_base,load_old=True,history=True,num_to_load=10)
    sim_ar2, extras_ar2, ps_ar2, outputs_ar2, _ = load_from_filename_base(filepath+"/s2",filename_base,load_old=True,history=False,num_to_load=10)
    stats_ar = lstats.generate_stats_ar(outputs_ar,verbose=False,lower_mass_bound=lc.earth_mass)
    stats_ar2 = lstats.generate_stats_ar(outputs_ar2,verbose=False,lower_mass_bound=lc.earth_mass)
    
    """
    ## Simple Destabilization Plot
    fig, ax = plt.subplots(1)
    lpf.simple_destabilization_plot(ax,stats_ar)
    lplot.save_plot("stats/"+filename_base+"/")

    ## Simple a-distribution Plot
    fig, ax = plt.subplots(1)
    lpf.stats_histogram_compare(ax,'as_final',stats_ar2,stats_ar,keyname="Semimajor Axis (AU)",
                                cs=[('crimson',0.7),('steelblue',0.7)],
                                logx=True,logy=False,N=16,
                                limits=[0.01,100],density=True,
                                labels=["0 Myr","100 Myr"])
    plt.legend()
    lplot.save_plot("stats/"+filename_base+"/")

    ## Simple a-distribution Plot
    fig, ax = plt.subplots(1)
    lpf.stats_histogram_compare(ax,'as_final',stats_ar2,stats_ar,keyname="Semimajor Axis (AU)",
                                cs=[('crimson',0.7),('steelblue',0.7)],
                                logx=True,logy=False,N=16,
                                limits=[0.01,100],density=False,
                                labels=["0 Myr","100 Myr"])
    plt.legend()
    lplot.save_plot("stats/"+filename_base+"/")

    ## Simple e-distribution Plot
    fig, ax = plt.subplots(1)
    lpf.stats_histogram_compare(ax,'es_final',stats_ar2,stats_ar,keyname="Eccentricity",
                                cs=[('crimson',0.7),('steelblue',0.7)],
                                logx=True,logy=False,N=15,
                                limits=[0.001,1],density=False,
                                labels=["0 Myr","100 Myr"])
    plt.legend()
    lplot.save_plot("stats/"+filename_base+"/")

    ## Simple i-distribution Plot
    fig, ax = plt.subplots(1)
    lpf.stats_histogram_compare(ax,'is_final',stats_ar2,stats_ar,keyname="Inclination (degrees)",
                                cs=[('crimson',0.7),('steelblue',0.7)],
                                logx=True,logy=False,N=18,
                                limits=[0.018,180],density=False,
                                labels=["0 Myr","100 Myr"],scalefactor=180.0/np.pi)
    plt.legend()
    lplot.save_plot("stats/"+filename_base+"/")

    ## Simple w-distribution Plot
    fig, ax = plt.subplots(1)
    lpf.stats_histogram_compare(ax,'ws_final',stats_ar2,stats_ar,keyname="Longitude of Pericenter (degrees)",
                                cs=[('crimson',0.7),('steelblue',0.7)],
                                logx=False,logy=False,N=18,
                                limits=[0,360],density=False,
                                labels=["0 Myr","100 Myr"],scalefactor=180.0/np.pi)
    plt.legend()
    lplot.save_plot("stats/"+filename_base+"/")

    ## Simple pdf-distribution Plot
    #fig, ax = plt.subplots(1)
    #xs = np.linspace(0,1,201)
    #unif = lstats.uniform([0,1])
    #logunif = lstats.log_uniform([0.1,1])
    #rayleigh = lstats.rayleigh(0.3)
    #plt.plot(xs,unif.get_linear_pdf(xs))
    #plt.plot(xs,logunif.get_linear_pdf(xs))
    #plt.plot(xs,rayleigh.get_linear_pdf(xs))
    #lplot.save_plot("stats/"+filename_base+"/")
    """
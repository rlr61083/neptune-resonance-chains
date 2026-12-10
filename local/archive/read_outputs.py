import local.archive.sim.sim as alsimti
import local.archive.stats.stats as alstatsi
import local.archive.stats.statfunctions as alstf
import resource as resource
import numpy as np
import os
import time
import labellines as ll
import colorcet as cc

import matplotlib as mpl
import matplotlib.pyplot as plt
import local.archive.plot.plot as alplot
import local.archive.plot.plottingfunctions as alpf
import local.archive.sim.constants as alc

num_sims = 30

f56n0m4atuple = ("6n0m4a","data/saves/fivebody","f5_revised_aug4",15,3.1e9,True,'b')

f53n1m4atuple = ("3n1m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'lightcoral')
f53n2m4atuple = ("3n2m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'indianred')
f53n4m4atuple = ("3n4m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'brown')
f56n1m4atuple = ("6n1m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'lightskyblue')
f56n2m4atuple = ("6n2m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'cornflowerblue')
f56n4m4atuple = ("6n4m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'royalblue')
f5Cn1m4atuple = ("Cn1m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'darkseagreen')
f5Cn2m4atuple = ("Cn2m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'mediumseagreen')
f5Cn4m4atuple = ("Cn4m4a","data/saves/fivebody","f5_revised_aug4",30,3.1e9,True,'seagreen')

f53n4m_3otuple_final = ("3n4m4a-3o","data/saves/fivebody","om_revised_aug4",30,3.1e9,True,'dimgrey')
f53n4m3otuple_final = ("3n4m4a3o","data/saves/fivebody","om_revised_aug4",30,3.1e9,True,'darkgrey')
f53n4m18otuple_final = ("3n4m4a18o","data/saves/fivebody","om_revised_aug4",30,3.1e9,True,'black')

d56n2m4atuple = ("6n2m4a","data/saves/threebody","d5_revised_aug4",30,3.1e9,True,'m')
e56n2m4atuple = ("6n2m4a","data/saves/fourbody","e5_revised_aug4",30,3.1e9,True,'g')

tuples = [(d56n2m4atuple,True,True),
          (e56n2m4atuple,True,True),
          (f56n0m4atuple,True,True),
          (f53n1m4atuple,True,True),
          (f53n2m4atuple,True,True),
          (f53n4m4atuple,True,True),
          (f56n1m4atuple,True,True),
          (f56n2m4atuple,True,True),
          (f56n4m4atuple,True,True),
          (f5Cn1m4atuple,True,True),
          (f5Cn2m4atuple,True,True),
          (f5Cn4m4atuple,True,True),
          (f53n4m_3otuple_final,True,True),
          (f53n4m3otuple_final,True,True),
          (f53n4m18otuple_final,True,True)
]

header = "   "

## Read Tuples and Save Stats
def gen_stats(tuples,prefix_filepath="",allow_regen=True,allow_plotting=True):
    s_ar_ar = []
    for i,enumerable in enumerate(tuples):
        t,regen,plotting = enumerable
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        filepath = prefix_filepath+filepath

        print(filename)
        print("~ ~ ~")

        stats_ar = []
        if(regen and allow_regen):
            for j in range(num_to_load):
                numberstring = "{:03d}".format(j+1)+"N"
                sim, extras, outputs, static_args, control, collisions = None, None, None, None, None, None

                starttime=time.time()

                ## Try loading simulation v3 outputs
                try:
                    sim, extras, outputs, static_args, control, collisions = alsimti.load_sim(numberstring+filename,filepath+"/"+filename+"/",verbose=False)
                    if(sim.t > min_t):
                        if(verbose):
                            print("Path: "+filepath+"/"+filename+"/"+numberstring+filename+" succeeded with t = "+'{:0.0f}'.format(sim.t/1e6)+" Myr")
                    else:
                        print("Path: "+filepath+"/"+filename+"/"+numberstring+filename+" failed with t = "+'{:0.0f}'.format(sim.t/1e6)+" Myr")
                except:
                    print("Path: "+filepath+"/"+filename+"/"+numberstring+filename+" failed (files not recognized!)")

                if(sim != None):
                    endtime=time.time()
                    if(verbose):
                        print(header+"Load Time: "+'{:0.3f}'.format(endtime-starttime)+" s")
                    if(sim.t < (min_t)):
                        print(header+"Simulation "+str(numberstring+filename)+" did not finish")
                        continue

                    ## Trim outputs to remove trailing NaN values
                    starttime=time.time()
                    for key in list(outputs.keys()):
                        if(key != 'index'):
                            outputs[key] = outputs[key][:outputs['index']]
                    endtime=time.time()
                    if(verbose):
                        print(header+"Trim Time: "+'{:0.3f}'.format(endtime-starttime)+" s")

                    ## Generate summary statistics
                    starttime=time.time()
                    stats = alstatsi.generate_stats(outputs,verbose=False,static_args=static_args,archive_save=True)
                    stats['filename'] = numberstring+filename
                    stats_ar.append(stats)
                    endtime=time.time()
                    if(verbose):
                        print(header+"Stat Time: "+'{:0.3f}'.format(endtime-starttime)+" s")

                    ## Generate plot to check for growing errors in energy
                    if(plotting and allow_plotting):
                        ## Disruptions plot
                        disr_offset_time = 5e6
                        bounds=[1e5,3.107e9-disr_offset_time]
                        
                        fig_disr, ax_disr = plt.subplot_mosaic([['ae'],
                                                                ['energy'],
                                                                ['mass']],
                                                                height_ratios=(2,1,1),
                                                                layout='constrained')
                        alpf.semimajor_plot(ax_disr['ae'],outputs,static_args,plot_ast=True,offset_time=disr_offset_time)
            
                        ax_disr['ae'].set_xscale('log')
                        ax_disr['ae'].set_xlim(bounds[0],bounds[1])
                        ax_disr['ae'].set_ylim(3e-2,3e2)
                        ax_disr['ae'].grid(alpha=0.2)
            
                        ax_disr['energy'].plot(outputs['ti']-disr_offset_time,outputs['Es'],c='k')
                        ax_disr['energy'].set_ylabel("System Energy")
                        ax_disr['energy'].set_xscale('log')
                        ax_disr['energy'].set_xlim(bounds[0],bounds[1])
                        ax_disr['energy'].grid(alpha=0.2)
            
                        ax_disr['mass'].plot(outputs['ti']-disr_offset_time,(outputs['ms'][:,-1]-1)/alc.neptune_mass,c='k')
                        ax_disr['mass'].set_ylabel("Stellar Mass Change (in Neptune Masses)")
                        ax_disr['mass'].set_xscale('log')
                        ax_disr['mass'].set_ylim(-1,5)
                        ax_disr['mass'].set_xlim(bounds[0],bounds[1])
                        ax_disr['mass'].grid(alpha=0.2)
            
                        fig_disr.set_size_inches(10,9)
                        fig_disr.tight_layout()
                        alplot.save_plot(fig_disr,prefix_filepath+"stats/"+"allsims"+"/"+"individual_revised"+"/"+filename,
                                        filetype=numberstring+filename+"f5_disr_plot",print_outloc=False)

                        endtime=time.time()
                        if(verbose):
                            print(header+"Plot Time: "+'{:0.3f}'.format(endtime-starttime)+" s")

                    if(verbose):
                        print(header+"Memory Usage: "+str(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1000)+" MB",flush=True)

        try:
            os.makedirs(prefix_filepath+"stats/"+stats_folder+"/")
        except:
            pass

        if(regen and allow_regen):
            np.savez(prefix_filepath+"stats/"+stats_folder+"/stats_suite"+filename+".npz",stats_ar)
        with np.load(prefix_filepath+"stats/"+stats_folder+"/stats_suite"+filename+".npz",allow_pickle=True) as output_zfile:
            stats_ar = output_zfile['arr_0']
            print("Successfully Loaded Statistics File!")

        s_ar_ar.append(stats_ar)

    return s_ar_ar

## Transform event list into numbers of C/D/E
def gen_collisions(stats_ar,verbose=False):
    """
    Transforms events generated through generate_stats() into numbers of collisions, disruptions, ejections
    
    Paramters:
    stats_ar (list): List of dictionaries produced with generate_stats
    verbose (bool): Whether to print results to console or not (default: True)

    Returns:
    (int,int,int): The number of collisions, disruptions, and ejections respectively
    """
    ppcollisions = 0
    disruptions = 0
    ejections = 0
    sims = 0
    for i,stats in enumerate(stats_ar):
        sims += 1

        has_collision = False
        has_disruption = False
        has_ejection = False

        for event in stats['events']:
            if(event.collision_e == alstatsi.collision_event.C):
                ppcollisions += 1
                has_collision = True
            elif(event.collision_e == alstatsi.collision_event.CS):
                disruptions += 1
                has_disruption = True
            else:
                ejections += 1
                has_ejection = True

        if(has_collision and has_disruption and has_ejection and verbose):
            (print("Simulation "+str(i+1)+" has an ejection, disruption, and collision"))

    if(verbose):
        print("p-p Collisions: "+str(ppcollisions))
        print("Disruptions:    "+str(disruptions))
        print("Ejections:      "+str(ejections))
        print("TOTAL SIMS: "+str(sims))
    return(ppcollisions,disruptions,ejections)

def print_summary(tuple, stats_ar,destab_offset_time=5e6,total_simnum=0,total_pnum=0,total_rggnum=0):
    filename,filepath,stats_folder,num_to_load,min_t,verbose,color = tuple

    #### Print header for stats_ar
    simnum = len(stats_ar)
    total_simnum += simnum
    header = "   "

    ## Collision Statistics
    collision_count = gen_collisions(stats_ar,verbose=True)
    print(filename+" ||| "+str(simnum)+" simulations loaded",flush=True)
    print(header+"Collision Statistics: "+str(collision_count))
    coll_ar = np.zeros(len(stats_ar))
    disr_ar = np.zeros(len(stats_ar))
    ejec_ar = np.zeros(len(stats_ar))
    for s,stats in enumerate(stats_ar):
        #print("Sim "+str(s+1))
        for event in stats['events']:
            #print(header+str(event.collision_e)+" at "+str(event.time))
            if(event.collision_e == alstatsi.collision_event.C):
                coll_ar[s] += 1
            elif(event.collision_e == alstatsi.collision_event.CS):
                disr_ar[s] += 1
            else:
                ejec_ar[s] += 1

    print(header+header+"C: "+str(collision_count[0])+" +/- "+str(np.std(coll_ar)*np.sqrt(len(stats_ar))))
    print(header+header+"D: "+str(collision_count[1])+" +/- "+str(np.std(disr_ar)*np.sqrt(len(stats_ar))))
    print(header+header+"E: "+str(collision_count[2])+" +/- "+str(np.std(ejec_ar)*np.sqrt(len(stats_ar))))
    print(header+header+"D+E: "+str(collision_count[1]+collision_count[2])+" +/- "+str(np.std(disr_ar+ejec_ar)*np.sqrt(len(stats_ar))))

    print(header+"% Systems with disruptions: "+'{:3.1f}'.format(100*np.sum(disr_ar > 0)/len(stats_ar))+"%")

    ## Destabilization Statistics
    times = []
    num_not_destabilized = 0
    not_destabilized_j = []
    for j,stats in enumerate(stats_ar):
        if(np.inf == (stats['delta_destabilization_time'])): 
            num_not_destabilized += 1
            not_destabilized_j.append(j)
        else: 
            times.append(stats['delta_destabilization_time'])
    if(len(times) == 0):
        times.append(-1)
    times=np.array(times)
    times=times-destab_offset_time

    min_times = np.min((times/1e6))
    max_times = np.max((times/1e6))

    print(header+"Mean Destabilization Time:      "+'{:0.2f}'.format(np.mean((times/1e6)))+" ± "+'{:0.2f}'.format(np.std((times/1e6)))+" Myr",flush=True)
    print(header+"Log. Mean Destabilization Time: "+'{:0.2f}'.format(np.mean((np.log10(times))))+" ± "+'{:0.2f}'.format(np.std((np.log10(times)))),flush=True)
    print(header+"Median Destabilization Time:    "+'{:0.2f}'.format(np.median((times/1e6)))+" ± "+'{:0.2f}'.format(alstatsi.mad((times/1e6)))+" Myr",flush=True)
    print(header+"Log. Median Destab. Time:       "+'{:0.2f}'.format(np.median((np.log10(times))))+" ± "+'{:0.2f}'.format(alstatsi.mad((np.log10(times)))),flush=True)
    print(header+"Min. Destabilization Time:      "+'{:0.2f}'.format(min_times),flush=True)
    print(header+"Max. Destabilization Time:      "+'{:0.2f}'.format(max_times),flush=True)
    
    print(header+"Stable Systems: "+str(num_not_destabilized))
    print(header+header+"System Numbers: "+str(not_destabilized_j))#[1:-1])

    ## Multiplicities
    multiplicity = alstf.multiplicity(stats_ar)
    print(header+"Multiplicities: ")
    print(header+header+"5: "+str(multiplicity[-1]))
    print(header+header+"4: "+str(multiplicity[-2]))
    print(header+header+"3: "+str(multiplicity[-3]))
    print(header+header+"2: "+str(multiplicity[-4]))
    print(header+header+"1: "+str(multiplicity[-5]))

    for s,stats in enumerate(stats_ar):
        print(header+header+header+str(stats['static_args']['filename'])+","+str(stats['planets_survived']))

    print(header+"---")
    expected_pnum = simnum*stats_ar[0]['static_args']['num_planets']
    total_pnum += expected_pnum
    print(header+"Expected Number of Planets: "+str(expected_pnum))
    print(header+" Counted Number of Planets: "+str(int(collision_count[0]+collision_count[1]+collision_count[2]+np.sum(multiplicity*np.linspace(0,5,6)))))    

    print("                  ")

    perimins = np.array([])
    unstab = 0
    for s, stats in enumerate(stats_ar):
        if(np.inf != (stats['delta_destabilization_time'])): 
            peri_min = np.array([np.min(stats_ar[s]['peri_min'][-1])])
            perimins = np.concatenate((perimins,peri_min),axis=0)
            unstab += 1
    print(header+"% of unstable systems with close approach < 0.1 AU: "+'{:3.1f}'.format(100*np.sum(perimins < 0.1)/unstab)+"%")
    print(header+"% of unstable systems with close approach < 0.03 AU: "+'{:3.1f}'.format(100*np.sum(perimins < 0.03)/unstab)+"%")
    print(header+"% of unstable systems with close approach < 0.01 AU: "+'{:3.1f}'.format(100*np.sum(perimins < 0.01)/unstab)+"%")

    avg_dist = []
    for s,system in enumerate(disr_ar > 0):
        for dist in (stats_ar[s]['as_final'][0:stats_ar[s]['planets_survived']]):
            avg_dist.append(dist)
    avg_dist = np.array(avg_dist)
    print(header+"Median a for surviving planets in a system w/ a disruption: "+str(np.median(avg_dist)))

    ### Simple 100 Myr Condition
    unstable = 0
    unstable_j = []
    for j,stats in enumerate(stats_ar):
        if(1e8 > (stats['stability_time'])):
            unstable += 1
            unstable_j.append(j+1)
    print(header+"100 MYR Condition ///")
    print(header+header+"Dyn. Active Systems: "+str(unstable))
    print(header+header+"System Numbers: "+str(unstable_j))#[1:-1])

    def simple_condition(params_inner,params_outer):
        return 1

    ### Simple r_apo Condition
    def r_apo_condition(stats_ar,threshold_condition=simple_condition):
        unstable = 0
        unstable_j = []
        stable_a_ratio = []
        for j,stats in enumerate(stats_ar):
            planets_survived = stats['planets_survived']
            sorted_indices = np.argsort(stats['as_final'][:planets_survived])
            
            as_final = stats['as_final'][:planets_survived][sorted_indices]
            es_final = stats['es_final'][:planets_survived][sorted_indices]

            ms_final = stats['ms_final'][:planets_survived][sorted_indices]
            mu_final = ms_final/stats['static_args']['stellar_mass']

            if(planets_survived != 2): continue ## have written so can use on any X>1 # of systems with specified criteria, but here limit to 2

            r_apo_ar = np.zeros(len(as_final)-1)

            unstable_yet = False
            for s in range(len(as_final)-1):
                if(not unstable_yet):
                    r_apo_ar[s] = as_final[s+1]*(1-es_final[s+1]) / (as_final[s]*(1+es_final[s]))

                    params_inner = (as_final[s],es_final[s],mu_final[s])
                    params_outer = (as_final[s+1],es_final[s+1],mu_final[s+1])

                    if((r_apo_ar[s] < threshold_condition(params_inner,params_outer))):
                        unstable_yet = True
                        unstable += 1
                        unstable_j.append(j+1)
                    if(not unstable_yet):
                        stable_a_ratio.append(as_final[s+1]/as_final[s])

        return unstable, unstable_j, stable_a_ratio

    ## As expressed in Petrovich 2015
    def YEK95(params_inner,params_outer):
        a_out, e_out, mu_out = params_outer
        a_in, e_in, mu_in = params_inner

        return 1 + 3.7*np.power(mu_out,1/3) + 2.2/(1+np.power(mu_out,-1/3)) + 1.4*np.power(mu_in,1/3)*(np.power(mu_out,-1/3)-1)/(np.power(mu_out,-1/3)+1)

    def YMA01(params_inner,params_outer):
        a_out, e_out, mu_out = params_outer
        a_in, e_in, mu_in = params_inner

        return 2.8 * (1-e_out)/(1+e_in) * np.power((1+mu_out)*(1+e_out)/np.sqrt(1-e_out),2/5)

    def YGMC13(params_inner,params_outer):
        a_out, e_out, mu_out = params_outer
        a_in, e_in, mu_in = params_inner

        return 1+1.57*(np.power(mu_in,2/7)+np.power(mu_out,2/7)*(a_out/a_in))

    def YP15(params_inner,params_outer):
        a_out, e_out, mu_out = params_outer
        a_in, e_in, mu_in = params_inner

        return 1.15 + 2.4*np.power(np.max([mu_in,mu_out]),1/3)*np.sqrt(a_out/a_in)

    temp_un,temp_un_j,_ = r_apo_condition(stats_ar)
    print(header+"Simple (r_apo > 1) Condition ///")
    print(header+header+"Unstable Systems: "+str(temp_un)+"/"+str(int(alstf.multiplicity(stats_ar)[-4])))
    print(header+header+"System Numbers: "+str(temp_un_j))#[1:-1])

    temp_un,temp_un_j,_ = r_apo_condition(stats_ar,threshold_condition=YEK95)
    print(header+"YEK95 Condition ///")
    print(header+header+"Unstable Systems: "+str(temp_un)+"/"+str(int(alstf.multiplicity(stats_ar)[-4])))
    print(header+header+"System Numbers: "+str(temp_un_j))#[1:-1])

    temp_un,temp_un_j,_ = r_apo_condition(stats_ar,threshold_condition=YMA01)
    print(header+"YMA01 Condition ///")
    print(header+header+"Unstable Systems: "+str(temp_un)+"/"+str(int(alstf.multiplicity(stats_ar)[-4])))
    print(header+header+"System Numbers: "+str(temp_un_j))#[1:-1])

    temp_un,temp_un_j,_ = r_apo_condition(stats_ar,threshold_condition=YGMC13)
    print(header+"YGMC13 Condition ///") 
    print(header+header+"Unstable Systems: "+str(temp_un)+"/"+str(int(alstf.multiplicity(stats_ar)[-4])))
    print(header+header+"System Numbers: "+str(temp_un_j))#[1:-1])

    temp_un,temp_un_j,temp_a_ratios = r_apo_condition(stats_ar,threshold_condition=YP15)
    print(header+"YP15 Condition ///")
    print(header+header+"Unstable Systems: "+str(temp_un)+"/"+str(int(alstf.multiplicity(stats_ar)[-4])))
    print(header+header+"System Numbers: "+str(temp_un_j))#[1:-1])

    print(header+"Median relaxed a_out/a_in: "+str(np.median(np.array(temp_a_ratios))))

    num_rgg10 = 0
    num_rgg20 = 0
    num_rgg50 = 0
    for j,stats in enumerate(stats_ar):
        planets_survived = stats['planets_survived']

        ## Isolate planets from outputs
        planet_as = stats['as_final'][:planets_survived]
        planet_es = stats['es_final'][:planets_survived]

        r_average = planet_as*(1+1/2*np.power(planet_es,2))

        num_rgg10 += np.sum(r_average > 10)
        num_rgg20 += np.sum(r_average > 20)
        num_rgg50 += np.sum(r_average > 50)
    print(header+"N{<R>>10}: "+str(num_rgg10))
    print(header+"N{<R>>20}: "+str(num_rgg20))
    print(header+"N{<R>>50}: "+str(num_rgg50))

    total_rggnum += num_rgg20

    initial_as = []
    initial_es = []
    destabi_as = []
    destabi_es = []
    for stats in stats_ar:
        for initial_a in stats['initial_as']:
            initial_as.append(initial_a)
        for initial_e in stats['initial_es']:
            initial_es.append(initial_e)
        for destabi_a in stats['destabi_as']:
            destabi_as.append(destabi_a)
        for destabi_e in stats['destabi_es']:
            destabi_es.append(destabi_e)

        if(stats['destabi_as'].size != stats['initial_as'].size):
            print(stats['filename'],stats['destabi_as'],stats['initial_as'],flush=True)
    initial_as = np.array(initial_as)
    initial_es = np.array(initial_es)
    destabi_as = np.array(destabi_as)
    destabi_es = np.array(destabi_es)

    print(header+"Mean frac. deviation in a from pre-planetesimal values by destabilization: "+str(np.mean(np.abs(initial_as-destabi_as)/initial_as)))
    print(header+"Mean frac. deviation in e from pre-planetesimal values by destabilization: "+str(np.mean(np.abs(initial_es-destabi_es)/initial_es)))

    return total_simnum, total_pnum, total_rggnum

def label10(x,pos):
    y = '{:0d}'.format(int(x))

    return '$10^{'+y+'}$'

def figure_4_setup():
    ## Begin setup of figure
    fig, ax = plt.subplots(1,1)
    gs = ax.get_subplotspec()
    axi = gs.subgridspec(1, 10)
    ax.set_axis_off()

    x_min = 1e6
    x_max = 1.12e9

    ax_CDF = fig.add_subplot(axi[0:9])
    ax_CDF.set_xlabel("Time (yr)")
    ax_CDF.set_xscale("log")
    ax_CDF.set_xlim(x_min,x_max)
    ax_CDF.set_ylabel("planets per system")
    ax_CDF.set_ylim(0,5.01)
    ax_CDF.yaxis.set_minor_locator(mpl.ticker.MultipleLocator(.2))

    ax_bar = fig.add_subplot(axi[9:10])
    ax_bar.yaxis.set_tick_params(labelleft=False,labelright=True,left=False,right=True,which='both')
    ax_bar.yaxis.set_minor_locator(mpl.ticker.MultipleLocator(.2))
    ax_bar.xaxis.set_tick_params(labelbottom=False,bottom=False)
    ax_bar.set_ylabel("planets per system")
    ax_bar.yaxis.set_label_position("right")
    ax_bar.set_ylim(0,5.01)

    fig.subplots_adjust(hspace=1.5)
    fig.subplots_adjust(wspace=0.5)

    fig.set_size_inches(5,3.5)

    return fig, ax_CDF, ax_bar

def produce_basic_figures(tuples,s_ar_ar,destab_offset_time=5e6):

    ## Output times for fitting in 3.3
    ### Manually copy over to fit_NM.txt
        ### TO-DO: Write a routine that does this automatically
    #for i,stats_ar in enumerate(s_ar_ar):
    #    for stats in stats_ar:
    #        print(stats['static_args']['f_planetesimal_mass'],stats['static_args']['num_asteroids'],stats['delta_destabilization_time'],flush=True)

    ## Output N_ej for 3.4
    ### Manually copy over to fiducial_n_ejection.txt (only f5.6n2m4a) and fiducial_all_n_ejection.txt (all simulations)
        ### TO-DO: Write a routine that does this automatically
    #for i,stats_ar in enumerate(s_ar_ar):
    #    t,_,_ = tuples[i]
    #    filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t
    #    print(filename)

    #    for stats in stats_ar:
    #        for j in range(len(stats['t_ej_ar'])):
    #            print(stats['t_ej_ar'][j],stats['N_ej_ar'][j])


    ### FIGURE 3
    ## Adapted from https://matplotlib.org/stable/gallery/subplots_axes_and_figures/subplots_demo.html
    num_suites = 9
    num_masses = 3
    num_plnums = num_suites/num_masses

    fig_dest_line = plt.figure()
    gs = fig_dest_line.add_gridspec(num_masses, hspace=0)
    axs_dest_line = gs.subplots(sharex=True, sharey=False)
    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        if(filename[0] == 'C'):
            filename = '12'+filename[1:]

        ## temp plot
        fig,ax_dest = plt.subplots(1)

        ## Destabilization Times
        dts = alpf.simple_destabilization_plot(ax_dest,stats_ar,'delta_destabilization_time',label='f5.'+filename,c=color,constant=i+1,yrs_to_planetesimals=destab_offset_time)
        for j in range(len(dts)):
            if (dts[j] == np.inf):
                dts[j] = 3102e6+destab_offset_time ## max simulation runtime
        log10dts = np.log10(dts-destab_offset_time)

        row = int(i/num_masses)
        column = i%num_masses
        #if(i >= 6): column += 1

        plt.close(fig)

        ## Markers
        marker='^'
        if (row == 1):
            marker='D'
        if(row == 2):
            marker='s'

        spacing_constant = 0.7
        spacing = spacing_constant/num_plnums

        ## Plotting
        axs_dest_line[column].hlines(column+row*spacing, np.power(10,np.quantile(log10dts,0.2)), np.power(10,np.quantile(log10dts,0.8)), color=(color,0.4), linestyle='-', lw=5,zorder=3)
        axs_dest_line[column].hlines(column+row*spacing, np.power(10,np.min(log10dts)), np.power(10,np.max(log10dts)), color=(color,0.4), linestyle='-', lw=1,zorder=2)
        axs_dest_line[column].scatter(np.power(10,np.median(log10dts)), column+row*spacing, marker=marker, color=color, s=30, zorder=4) #,label="f5"+filename)
        axs_dest_line[column].scatter(np.power(10,log10dts),np.ones(len(log10dts))*column+(row+0.5+0.05*np.random.normal(0,1,len(log10dts)))*spacing,
                                marker=marker, color=(color,0.4), s=8, zorder=8, linewidth=1, edgecolor=(color),alpha=0.3)
        axs_dest_line[0].scatter(0,column+row*spacing, marker=marker, color=color, s=30, zorder=4,label="f5."+filename[:-2])

        ## Value Labeling
        text=False
        text_string = " Myr"
        text_string = ""
        if(text):
            axs_dest_line[column].text(np.quantile(log10dts,0.2),column+row*spacing,'{:03.1f}'.format(np.power(10,np.quantile(log10dts,0.2))/1e6)+text_string,
                ha='right',va='center',color=color)
            axs_dest_line[column].text(np.quantile(log10dts,0.8),column+row*spacing,'{:03.1f}'.format(np.power(10,np.quantile(log10dts,0.8))/1e6)+text_string,
                ha='left',va='center',color=color)

        ## Adapted from https://matplotlib.org/stable/gallery/subplots_axes_and_figures/subplots_demo.html
        for ax in axs_dest_line:
            ax.label_outer()

    axs_dest_line[0].legend(loc='upper left', bbox_to_anchor=(1.0, 1.0))
    for i,ax_dest_line in enumerate(axs_dest_line):
        ax_dest_line.set_ylim(-0.1+i,0.7+i)
        ax_dest_line.set_xlim(1e5,3e9)
        ax_dest_line.set_xscale('log')
    #    ax_dest_line.xaxis.set_major_locator(mpl.ticker.MultipleLocator(1.0))
    #    ax_dest_line.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.1))
        ax_dest_line.tick_params(left=False,labelleft=False)
    #    ax_dest_line.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(label10))
    axs_dest_line[0].set_ylabel("1%")
    axs_dest_line[1].set_ylabel("2%")
    axs_dest_line[2].set_ylabel("4%")
    axs_dest_line[-1].set_xlabel("time from introduction of planetesimals to destabilization (yr)")
    fig_dest_line.set_size_inches(8,3.5)
    fig_dest_line.tight_layout()
    fig_dest_line.text(0.01,0.5,"total planetesimal mass / total planet mass",ha='center',va='center',rotation=90)
    plt.show()
    alplot.save_plot(fig_dest_line,"../exps/"+"fig_final"+"/",filetype="fig03_",svg=False,dpi=300)

    ### FIGURE 4
    total_pnum = 0
    total_simnum = 0
    #total_rggnum = 0

    collision_times = []
    disruption_times = []
    ejection_times = []
    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        fig_local, ax_CDF_local, ax_bar_local = figure_4_setup()

        simnum = len(stats_ar)
        expected_pnum = simnum*stats_ar[0]['static_args']['num_planets']

        #### Use collision count to know times of collision events
        local_collision_times = []
        local_disruption_times = []
        local_ejection_times = []

        for stats in stats_ar:
            total_simnum += 1
            total_pnum += stats['static_args']['num_planets']
            for event in stats['events']:
                #print(stats['filename'],event.collision_e,event.time)
                if(event.collision_e == alstatsi.collision_event.C):
                    local_collision_times.append(event.time-stats['delta_destabilization_time'])
                elif(event.collision_e == alstatsi.collision_event.CS):
                    local_disruption_times.append(event.time-stats['delta_destabilization_time'])
                else:
                    local_ejection_times.append(event.time-stats['delta_destabilization_time'])

        local_collision_times = np.array(local_collision_times)
        local_disruption_times = np.array(local_disruption_times)
        local_ejection_times = np.array(local_ejection_times)

        collision_times = np.concatenate((collision_times,local_collision_times),axis=0)
        disruption_times = np.concatenate((disruption_times,local_disruption_times),axis=0)
        ejection_times = np.concatenate((ejection_times,local_ejection_times),axis=0)

        local_collision_CDF, local_collision_num = alstf.generate_cdf(stats_ar[0]['ti'],local_collision_times)
        local_disruption_CDF, local_disruption_num = alstf.generate_cdf(stats_ar[0]['ti'],local_disruption_times)
        local_ejection_CDF, local_ejection_num = alstf.generate_cdf(stats_ar[0]['ti'],local_ejection_times)

        print(expected_pnum,local_collision_num,local_disruption_num,local_ejection_num)
        print(np.median(local_collision_times))
        print(np.median(local_disruption_times))
        print(np.median(local_ejection_times))

        local_bound_num = (expected_pnum-local_collision_num-local_disruption_num-local_ejection_num)
        local_bound_times = np.ones(local_bound_num)*2e9

        local_bound_times = np.concatenate((local_collision_times,local_disruption_times,local_ejection_times,local_bound_times),axis=0)
        local_bound_CDF, _ = alstf.generate_cdf(stats_ar[0]['ti'],local_bound_times,less=False)

        ax_CDF_local.plot(stats_ar[0]['ti']-destab_offset_time,local_bound_CDF*expected_pnum/simnum,c='mediumorchid',label="Bound")
        ax_CDF_local.plot(stats_ar[0]['ti']-destab_offset_time,local_collision_CDF*local_collision_num/simnum,c='mediumblue',label="Collisions")
        ax_CDF_local.plot(stats_ar[0]['ti']-destab_offset_time,local_disruption_CDF*local_disruption_num/simnum,c='darkred',label="Disruptions & Captures")
        ax_CDF_local.plot(stats_ar[0]['ti']-destab_offset_time,local_ejection_CDF*local_ejection_num/simnum,c='darkgreen',label="Ejections")

        ax_CDF_local.set_xlim(1e5,1e9)

        limit = 0.75
        nums = [local_collision_num,local_disruption_num,local_ejection_num,local_bound_num]
        colors_bar = ['mediumblue','darkred','darkgreen','mediumorchid']
        labels_bar = ["Collisions","Disruptions\n& Captures","Ejections","Bound"]
        bottom = 0
        for q,num in enumerate(nums):
            barq = ax_bar_local.bar("a",num/simnum,color=colors_bar[q],bottom=bottom)
            if(num/simnum >= limit):
                ax_bar_local.bar_label(barq,label_type='center',color='w',labels=[labels_bar[q]],rotation=90,size=6)
            bottom += num/simnum

        ax_CDF_local.text(np.power(10,5.4),4.7,"$\epsilon = $"+str(0.01*np.power(2,i%3)),ha='left',va='center')
        if(i == 4): ax_CDF_local.text(np.power(10,5.4),4.4,"(Fiducial)",ha='left',va='center')

        if(i == 5): ax_CDF_local.text(np.power(10,5.1),4.7,"c)",ha='left',va='center',weight='bold')
        if(i == 4): ax_CDF_local.text(np.power(10,5.1),4.7,"b)",ha='left',va='center',weight='bold')
        if(i == 3): ax_CDF_local.text(np.power(10,5.1),4.7,"a)",ha='left',va='center',weight='bold')

        fig_local.tight_layout()

        alplot.save_plot(fig_local,"../exps/"+"fig_final"+"/",filetype="fig04_f5"+filename+"_local",svg=False,dpi=300)
        plt.close(fig_local)

    if(len(s_ar_ar) > 0):
        fig, ax_CDF, ax_bar = figure_4_setup()

        collision_CDF, collision_num = alstf.generate_cdf(s_ar_ar[0][0]['ti'],collision_times)
        disruption_CDF, disruption_num = alstf.generate_cdf(s_ar_ar[0][0]['ti'],disruption_times)
        ejection_CDF, ejection_num = alstf.generate_cdf(s_ar_ar[0][0]['ti'],ejection_times)

        bound_num = (total_pnum-collision_num-disruption_num-ejection_num)
        bound_times = np.ones(bound_num)*2e9

        bound_times = np.concatenate((collision_times,disruption_times,ejection_times,bound_times),axis=0)
        bound_CDF, _ = alstf.generate_cdf(s_ar_ar[0][0]['ti'],bound_times,less=False)

        print(total_pnum,collision_num,disruption_num,ejection_num,bound_num)

        ax_CDF.plot(s_ar_ar[0][0]['ti']-destab_offset_time,bound_CDF*total_pnum/total_simnum,c='mediumorchid',label="Bound")
        ax_CDF.plot(s_ar_ar[0][0]['ti']-destab_offset_time,collision_CDF*collision_num/total_simnum,c='mediumblue',label="Collisions")
        ax_CDF.plot(s_ar_ar[0][0]['ti']-destab_offset_time,disruption_CDF*disruption_num/total_simnum,c='darkred',label="Disruptions & Captures")
        ax_CDF.plot(s_ar_ar[0][0]['ti']-destab_offset_time,ejection_CDF*ejection_num/total_simnum,c='darkgreen',label="Ejections")

        ax_CDF.legend()

        alpha = 1.0
        limit = 0.8
        nums = [collision_num,disruption_num,ejection_num,bound_num] #,bound_num-total_rggnum]
        colors_bar = ['mediumblue','darkred','darkgreen',('mediumorchid',alpha),'mediumorchid']
        labels_bar = ["Collisions","Disruptions\n& Captures","Ejections","Bound"] #Bound \n (Wide-Orbiting)","Bound  \n (Close-Orbiting)"]
        bottom = 0

        for q,num in enumerate(nums):
            barq = ax_bar.bar("a",num/total_simnum,color=colors_bar[q],bottom=bottom)
            if(num/total_simnum >= limit):
                ax_bar.bar_label(barq,label_type='center',color='w',labels=[labels_bar[q]],rotation=90,size=8)
            bottom += num/total_simnum

        alplot.save_plot(fig,"../exps/"+"fig_final"+"/",filetype="fig04_AAoverall_f5"+"_fig4",svg=False,dpi=300)
        plt.show()

    ### FIGURE 7 ALTERNATE
    fig, axs_aeis = plt.subplots(2,2)

    cmap = cc.m_CET_C1
    num_colors_aeis = 6 ## max num planets + 1
    offset_aeis = 1/(num_colors_aeis*2)
    color_indices_aeis = np.linspace(offset_aeis,1-offset_aeis,num_colors_aeis)
    colors_aeis=cmap(color_indices_aeis)

    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        print(i,filename)

        if(i == 0):
            for j in range(2):
                axs_aeis[0][j].set_ylim(0,1)
                axs_aeis[1][j].set_ylim(0,180)

                axs_aeis[j][0].set_xlim(0.5,1e3)
                axs_aeis[j][0].set_xscale('log')

                axs_aeis[j][1].set_xlim(0.5,1e3)
                axs_aeis[j][1].set_xscale('log')

                x_circ = np.logspace(-2,3,401)
                circ_min = 1-(1e-2)/x_circ
                circ_max = 1-(1e-1)/x_circ
                axs_aeis[0][j].fill_between(x_circ, circ_min,circ_max,
                        alpha=0.15,color=('k'))

                num_planets = 5
                planet_initial_posns = np.array([3.17505419, 4.16378477, 5.46286801, 7.17013745, 9.42064936])

                for posn in planet_initial_posns:
                    axs_aeis[j][0].plot([posn,posn],[0,180],linestyle=':',color='darkgrey')
                    axs_aeis[j][1].plot([posn,posn],[0,180],linestyle=':',color='darkgrey')
                
                axs_aeis[j][0].text(np.average(planet_initial_posns),0.95*180**j,
                                        "location of resonance chain",va='center',
                                        ha='center',color='darkgrey')
                axs_aeis[j][1].text(np.average(planet_initial_posns),0.95*180**j,
                                                        "location of resonance chain",va='center',
                                                        ha='center',color='darkgrey')

        for stats in stats_ar:
            if(stats['delta_destabilization_time'] != np.inf):
                planets_survived = stats['planets_survived']
                as_i = stats['as_final'][:planets_survived]
                es_i = stats['es_final'][:planets_survived]
                ms_i = np.power(stats['ms_final'][:planets_survived],2)*10/np.power(alc.neptune_mass,2)

                for j in range(planets_survived):
                    marker ='.'
                    color = 'g'
                    #sorted_as_i = np.sort(np.copy(as_i))

                    if(planets_survived == 1):
                        marker = '*'
                    elif(as_i[j] == np.min(as_i)):
                        marker = '*'
                    
                    color=colors_aeis[planets_survived]

                    #for k in range(planets_survived):
                    #    if(sorted_as_i[k] == as_i[j]):
                    #        color=colors_aeis[k]

                    if(planets_survived == 2):
                        axs_aeis[0][0].scatter(as_i[j],es_i[j],s=ms_i[j],marker=marker,color=color)
                        axs_aeis[0][1].scatter(as_i[j],es_i[j],s=ms_i[j],marker=marker,color='lightgray',zorder=0)
                    else:
                        axs_aeis[0][1].scatter(as_i[j],es_i[j],s=ms_i[j],marker=marker,color=color)
                        axs_aeis[0][0].scatter(as_i[j],es_i[j],s=ms_i[j],marker=marker,color='lightgray',zorder=0)

        #axs_aeis[0].scatter(-1,-1,c=color,label="f5"+filename)  
        
        for stats in stats_ar:
            if(stats['delta_destabilization_time'] != np.inf):
                planets_survived = stats['planets_survived']
                as_i = stats['as_final'][:planets_survived]
                is_i = stats['is_final'][:planets_survived]
                ms_i = np.power(stats['ms_final'][:planets_survived],2)*10/np.power(alc.neptune_mass,2)

                for j in range(planets_survived):
                    marker ='.'
                    color = 'g'
                    #sorted_as_i = np.sort(np.copy(as_i))

                    if(planets_survived == 1):
                        marker = '*'
                    elif(as_i[j] == np.min(as_i)):
                        marker = '*'
                    
                    color=colors_aeis[planets_survived]

                    #for k in range(planets_survived):
                    #    if(sorted_as_i[k] == as_i[j]):
                    #        color=colors_aeis[k]

                    if(planets_survived == 2):
                        axs_aeis[1][0].scatter(as_i[j],is_i[j]/np.pi*180.0,s=ms_i[j],marker=marker,color=color)
                        axs_aeis[1][1].scatter(as_i[j],is_i[j]/np.pi*180.0,s=ms_i[j],marker=marker,color='lightgray',zorder=0)
                    else:
                        axs_aeis[1][1].scatter(as_i[j],is_i[j]/np.pi*180.0,s=ms_i[j],marker=marker,color=color)
                        axs_aeis[1][0].scatter(as_i[j],is_i[j]/np.pi*180.0,s=ms_i[j],marker=marker,color='lightgray',zorder=0)

        #axs_aeis[1].scatter(-1,-1,c=color,label="f5"+filename)

    axs_aeis[0][1].scatter(-1,-1,color=colors_aeis[1],s=40,label="1 Bound Planet",marker='.')
    axs_aeis[0][1].scatter(-1,-1,color=colors_aeis[2],s=40,label="2 Bound Planets",marker='.')
    axs_aeis[0][1].scatter(-1,-1,color=colors_aeis[3],s=40,label="3 Bound Planets",marker='.')
    axs_aeis[0][1].scatter(-1,-1,color=colors_aeis[4],s=40,label="4 Bound Planets",marker='.')
    axs_aeis[0][1].scatter(-1,-1,color=colors_aeis[5],s=40,label="5 Bound Planets",marker='.')

    c1 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=10,label="1 MNep",marker='.')
    c2 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=40,label="2 MNep",marker='.')
    c3 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=90,label="3 MNep",marker='.')
    c4 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=160,label="4 MNep",marker='.')
    c5 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=250,label="5 MNep",marker='.')
    s1 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=10,label="1 MNep",marker='*')
    s2 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=40,label="2 MNep",marker='*')
    s3 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=90,label="3 MNep",marker='*')
    s4 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=160,label="4 MNep",marker='*')
    s5 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=250,label="5 MNep",marker='*')

    i2 =axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=40,label="Innermost Planet",marker='*')
    o2 = axs_aeis[1][1].scatter(-1,-1,c='darkgrey',s=40,label="Outer Planets",marker='.')

    axs_aeis[1][1].set_xlabel("Semimajor Axis (AU)")
    axs_aeis[0][0].set_ylabel("Eccentricity")
    axs_aeis[0][1].legend(loc='lower left', bbox_to_anchor=[1.05,-0.1])

    axs_aeis[1][0].set_xlabel("Semimajor Axis (AU)")
    axs_aeis[1][0].set_ylabel("Inclination (deg)")
    axs_aeis[1][1].legend([(c1, s1),(c2, s2),(c3, s3),(c4, s4),(c5, s5),i2,o2], ['1 MNep','2 MNep','3 MNep','4 MNep','5 MNep',"Innermost Planet","Outer Planets"], numpoints=1,
                        handler_map={tuple: mpl.legend_handler.HandlerTuple(ndivide=None)},
                        loc='upper left', bbox_to_anchor=[1.05,1])

    fig.tight_layout()
    fig.set_size_inches(14,7)
    #fig.set_size_inches(8,12)

    fig.subplots_adjust(hspace=0.1)
    fig.subplots_adjust(wspace=0.1)

    axs_aeis[1][1].yaxis.set_tick_params(labelleft=False)
    axs_aeis[1][1].set_ylabel("")

    axs_aeis[0][1].xaxis.set_tick_params(labelbottom=False)
    axs_aeis[0][1].yaxis.set_tick_params(labelleft=False)
    axs_aeis[0][1].set_xlabel("")
    axs_aeis[0][1].set_ylabel("")

    axs_aeis[0][0].xaxis.set_tick_params(labelbottom=False)
    axs_aeis[0][0].set_xlabel("")

    plt.show()
    alplot.save_plot(fig,"../exps/"+"fig_final"+"/",filetype="fig07_alt_f5"+"_fig6",svg=False,dpi=300)

    ### FIGURE 7
    fig, axs_aeis = plt.subplots(2,1)

    cmap = cc.m_CET_C1
    num_colors_aeis = 6 ## max num planets + 1
    offset_aeis = 1/(num_colors_aeis*2)
    color_indices_aeis = np.linspace(offset_aeis,1-offset_aeis,num_colors_aeis)
    colors_aeis=cmap(color_indices_aeis)

    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        print(i,filename)

        if(i == 0):
            for j in range(2):
                axs_aeis[j].set_xlim(0.1,1000)
                axs_aeis[j].set_xscale('log')

                num_planets = 5
                planet_initial_posns = np.array([3.17505419, 4.16378477, 5.46286801, 7.17013745, 9.42064936])

                for posn in planet_initial_posns:
                    axs_aeis[j].plot([posn,posn],[0,180],linestyle=':',color='gainsboro')
                
                axs_aeis[j].text(np.average(planet_initial_posns),0.95*180**j,
                                        "location of resonance chain",va='center',
                                        ha='center',color='darkgrey')

        for stats in stats_ar:
            if(stats['delta_destabilization_time'] != np.inf):
                planets_survived = stats['planets_survived']
                as_i = stats['as_final'][:planets_survived]
                es_i = stats['es_final'][:planets_survived]
                ms_i = np.power(stats['ms_final'][:planets_survived],2)*10/np.power(alc.neptune_mass,2)

                for j in range(planets_survived):
                    marker ='.'
                    color = 'g'
                    #sorted_as_i = np.sort(np.copy(as_i))

                    if(planets_survived == 1):
                        marker = '*'
                    elif(as_i[j] == np.min(as_i)):
                        marker = '*'
                    
                    color=colors_aeis[planets_survived]

                    #for k in range(planets_survived):
                    #    if(sorted_as_i[k] == as_i[j]):
                    #        color=colors_aeis[k]

                    axs_aeis[0].scatter(as_i[j],es_i[j],s=ms_i[j],marker=marker,color=color)
#                    if(ms_i[j] > 100):
#                        axs_aeis[0].text(as_i[j],es_i[j],stats['static_args']['filename'],fontsize=6)

        #axs_aeis[0].scatter(-1,-1,c=color,label="f5"+filename)  
        
        for stats in stats_ar:
            if(stats['delta_destabilization_time'] != np.inf):
                planets_survived = stats['planets_survived']
                as_i = stats['as_final'][:planets_survived]
                is_i = stats['is_final'][:planets_survived]
                ms_i = np.power(stats['ms_final'][:planets_survived],2)*10/np.power(alc.neptune_mass,2)

                for j in range(planets_survived):
                    marker ='.'
                    color = 'g'
                    #sorted_as_i = np.sort(np.copy(as_i))

                    if(planets_survived == 1):
                        marker = '*'
                    elif(as_i[j] == np.min(as_i)):
                        marker = '*'
                    
                    color=colors_aeis[planets_survived]

                    #for k in range(planets_survived):
                    #    if(sorted_as_i[k] == as_i[j]):
                    #        color=colors_aeis[k]
                
                    axs_aeis[1].scatter(as_i[j],is_i[j]/np.pi*180.0,s=ms_i[j],marker=marker,color=color)

        #axs_aeis[1].scatter(-1,-1,c=color,label="f5"+filename)

    axs_aeis[0].set_ylim(0,1)
    axs_aeis[1].set_ylim(0,180)

    axs_aeis[0].scatter(-1,-1,color=colors_aeis[1],s=40,label="1 Bound Planet",marker='.')
    axs_aeis[0].scatter(-1,-1,color=colors_aeis[2],s=40,label="2 Bound Planets",marker='.')
    axs_aeis[0].scatter(-1,-1,color=colors_aeis[3],s=40,label="3 Bound Planets",marker='.')
    axs_aeis[0].scatter(-1,-1,color=colors_aeis[4],s=40,label="4 Bound Planets",marker='.')
    axs_aeis[0].scatter(-1,-1,color=colors_aeis[5],s=40,label="5 Bound Planets",marker='.')

    c1 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=10,label="1 MNep",marker='.')
    c2 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=40,label="2 MNep",marker='.')
    c3 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=90,label="3 MNep",marker='.')
    c4 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=160,label="4 MNep",marker='.')
    c5 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=250,label="5 MNep",marker='.')
    s1 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=10,label="1 MNep",marker='*')
    s2 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=40,label="2 MNep",marker='*')
    s3 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=90,label="3 MNep",marker='*')
    s4 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=160,label="4 MNep",marker='*')
    s5 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=250,label="5 MNep",marker='*')

    i2 =axs_aeis[1].scatter(-1,-1,c='darkgrey',s=40,label="Innermost Planet",marker='*')
    o2 = axs_aeis[1].scatter(-1,-1,c='darkgrey',s=40,label="Outer Planets",marker='.')

    axs_aeis[0].set_xlabel("Semimajor Axis (AU)")
    axs_aeis[0].set_ylabel("Eccentricity")
    axs_aeis[0].legend(loc='lower left', bbox_to_anchor=[1.05,-0.1])

    axs_aeis[1].set_xlabel("Semimajor Axis (AU)")
    axs_aeis[1].set_ylabel("Inclination (deg)")
    axs_aeis[1].legend([(c1, s1),(c2, s2),(c3, s3),(c4, s4),(c5, s5),i2,o2], ['1 MNep','2 MNep','3 MNep','4 MNep','5 MNep',"Innermost Planet","Outer Planets"], numpoints=1,
                        handler_map={tuple: mpl.legend_handler.HandlerTuple(ndivide=None)},
                        loc='upper left', bbox_to_anchor=[1.05,1])

    fig.tight_layout()
    fig.set_size_inches(14,6)
    #fig.set_size_inches(8,12)

    fig.subplots_adjust(hspace=0.1)
    #fig.subplots_adjust(wspace=0.1)
    axs_aeis[0].xaxis.set_tick_params(labelbottom=False)
    axs_aeis[0].set_xlabel("")

    plt.show()
    alplot.save_plot(fig,"../exps/"+"fig_final"+"/",filetype="fig07_f5"+"_fig6",svg=False,dpi=300)

def produce_advanced_figures(tuples,s_ar_ar,destab_offset_time=5e6):
    print(tuples)

    ### FIGURE 10
    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        fig_CDF_peri, ax_CDF_peri = plt.subplots(1)
        
        ### CDF plots
        indices = [2000,3050,3145,3200,3250,3400,4000,14000-1]
        indices.reverse()
        colors=[(color,0.12),(color,0.24),(color,0.36),(color,0.48),
                (color,0.60),(color,0.72),(color,0.84),(color,0.96)]
        colors.reverse()
        
        times = np.flip(np.array([0,7,14,28,102]))*1e6
        labels = ['{:3.1f}'.format(time/1e6)+" Myr" for time in times]
        labels[-1] = "100 kyr"
        xvals = [0.03,0.08,0.06,0.5,2.7]
    
        if(i == 4):
            xvals[2] = 0.06
    
        x_min = 0.01
        x_max = 4
    
        def f(array):
            f_out = np.min(array)
            return np.array([f_out])
    
        xs = np.logspace(np.log10(x_min),np.log10(x_max),1001)
        for j,time in enumerate(times):
            ys = alstf.generate_cdf_at_time(xs,time,stats_ar,'peri_min',f=f)
            ax_CDF_peri.loglog(xs,ys,c=colors[j],label=labels[j])
        ax_CDF_peri.set_xlabel("Innermost Approach (AU)")
        ax_CDF_peri.set_ylabel("CDF")
        ax_CDF_peri.set_ylim(0.01,1)
        ax_CDF_peri.set_yscale('linear')
    
        ax_CDF_peri.grid(which='both',color='gainsboro')
    
        #ax_CDF_peri.plot([0.3,0.3],[0,0.5],c='darkgrey',linestyle=':')
        #ax_CDF_peri.plot([1e-2,0.3],[0.5,0.5],c='darkgrey',linestyle=':')
    
        #ax_CDF_peri.plot([0.1,0.1],[0,0.5],c='k',linestyle=':')
        #ax_CDF_peri.plot([1e-2,0.1],[0.5,0.5],c='k',linestyle=':')
    
        ax_CDF_peri.plot(alc.sun_radius*alc.roche_limit_constant*np.ones(2),[0,1],c='k',linestyle=':')
        ax_CDF_peri.set_xlim(max(x_min,alc.sun_radius*alc.roche_limit_constant),x_max)
        ax_CDF_peri.annotate("Roche Limit", xytext=(-0.05, -0.1), xy=(0.0, 0.0),
            arrowprops=dict(arrowstyle="->"),xycoords='axes fraction')
    
        ll.labelLines(ax_CDF_peri.get_lines(), zorder=2.5,xvals=xvals)
    
        if(filename[0] == 'C'): temp_filename = "12"+filename[1:]
        else: temp_filename = filename
        #ax_CDF_peri.set_title("f5."+temp_filename)
    
        fig_CDF_peri.set_size_inches(5,3.5)
        fig_CDF_peri.tight_layout()
        alplot.save_plot(fig_CDF_peri,"../exps/"+"fig_final"+"/",filetype="fig10_f5"+filename+"_cdfperi",svg=False,dpi=300)
        plt.close(fig_CDF_peri)

    ### FIGURE 8
    wo_bounds = [3e6, 3e9]

    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t
        
        fig_wo, ax_wo = plt.subplots(1)

        ## WO plot
        threshs = np.array([10,20,50,80,400])

        times = np.logspace(np.log10(wo_bounds[0]),np.log10(wo_bounds[1]),300)
        num_bound_at_time = np.zeros(times.size)
        num_wo_thresh = np.zeros((threshs.size,times.size))

        for stats in stats_ar:
            num_bound = np.sum(1-np.isnan(stats['proj_dist']),axis=1)
            #num_bound = np.interp(times,stats['ti']-destab_offset_time,num_bound)
            num_bound = np.interp(times,stats['ti']-stats['delta_destabilization_time'],num_bound)
            num_bound_at_time += num_bound

            for j,thresh in enumerate(threshs):
                num_thresh = np.sum(stats['proj_dist'] > thresh,axis=1)
                #num_thresh = np.interp(times,stats['ti']-destab_offset_time,num_thresh)
                num_thresh = np.interp(times,stats['ti']-stats['delta_destabilization_time'],num_thresh)

                num_wo_thresh[j] += num_thresh

        cmap = cc.m_linear_grey_10_95_c0_r
        num_colors_wo = 6 ## max num planets + 1
        offset_wo = 1/(num_colors_wo*2)
        color_indices_wo = np.linspace(offset_wo,1-offset_wo,num_colors_wo)
        colors_wo=cmap(color_indices_wo)

        ax_wo.text(3.3e9,1,"ff : bound")
        for j in range(len(threshs)):
            ax_wo.plot(times,num_wo_thresh[j]/num_bound_at_time,c=colors_wo[j],label=str(threshs[j])+" AU")
        
            final_ratio = (num_wo_thresh[j]/num_bound_at_time)[-1]
            ax_wo.text(3.3e9,final_ratio,'{:0.2f}'.format(1/(1-final_ratio) - 1)+":1",va='center')

        ax_wo.set_xscale('log')
        ax_wo.set_xlim(wo_bounds[0],wo_bounds[1])
        ax_wo.set_ylim(0,1)

        #ax_wo.set_xlabel("Time since introduction of planetesimals (yr)")
        ax_wo.set_xlabel("Time since destabilization (yr)")
        ax_wo.set_ylabel("Fraction of bound planets\nclassified as wide-orbiting")

        ax_wo.legend(loc='upper left') #, bbox_to_anchor=[1.05,1.0])

        #ax_wo.set_title("f5"+filename)

        fig_wo.set_size_inches(6,3.5)
        fig_wo.tight_layout()
        plt.show()
        alplot.save_plot(fig_wo,"../exps/"+"fig_final"+"/",filetype="fig08_f5"+filename+"_wo",svg=False,dpi=300)
        plt.close(fig_wo)

    ### FIGURE 6
    nep_dts = []

    num_suites = 9
    num_masses = 3
    num_plnums = num_suites/num_masses

    fig_inner_line = plt.figure(dpi=300)
    gs = fig_inner_line.add_gridspec(11, hspace=0)
    axs_inner_line = gs.subplots(sharex=True, sharey=False)
    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        if(filename[0] == 'C'):
            filename = '12'+filename[1:]

        ## Close Approach Times Less Destab
        times = np.ones(len(stats_ar))*0
        mark_min = np.zeros(len(stats_ar))
        for s,stats in enumerate(stats_ar):
            stat_time = stats['ti']
            times[s] = (stats['a_01_time'])
            times[s] = times[s] - stats['delta_destabilization_time']

        times = times[times > 0]
        times = times[times < 3.102e9]

        log10dts = np.log10(times)

        print(times)
        print("Median Destab Time: "+str(np.median(log10dts)))
        print("Median Destab Time: "+'{:03.2f} Myr'.format(np.power(10,np.median(log10dts)-6)))

        for dt in log10dts:
            nep_dts.append(dt)

        row = 1
        column = i

        statslabel ="f5."+filename[:-2]

        if(column == 10):
            statslabel = "mm(+3)f5."+filename[:-5]
            color = 'k'
        if(column == 0):
            statslabel = "mm(-3)f5."+filename[:-5]
            color = 'dimgrey'

        ## Markers
        marker='^'
        if (column == 4 or column == 5 or column == 6):
            marker='D'
        if(column == 7 or column == 8 or column == 9):
            marker='s'

        spacing_constant = 0.6
        spacing = 0.3

        ## Plotting
        axs_inner_line[column].hlines(column+row*spacing, np.power(10,np.quantile(log10dts,0.2)), np.power(10,np.quantile(log10dts,0.8)), color=(color,0.4), linestyle='-', lw=5,zorder=3)
        axs_inner_line[column].hlines(column+row*spacing, np.power(10,np.min(log10dts)), np.power(10,np.max(log10dts)), color=(color,0.4), linestyle='-', lw=1,zorder=2)
        axs_inner_line[column].scatter(np.power(10,np.median(log10dts)), column+row*spacing, marker=marker, color=color, s=30, zorder=4) #,label="f5"+filename)
        axs_inner_line[column].scatter(np.power(10,log10dts),np.ones(len(log10dts))*column+(row+0.7+0.05*np.random.normal(0,1,len(log10dts)))*spacing,
                                marker=marker, color=(color,0.4), s=8, zorder=8, linewidth=1, edgecolor=(color),alpha=0.3)
        
        legend_index = 2
        if(column == 0 or column == 10):
            legend_index = column
        collecta = axs_inner_line[legend_index].scatter(0,column+row*spacing, marker=marker, color=color, s=30, zorder=4,label=statslabel)

        #axs_inner_line[column].text(1.2e9,column+row*spacing/2,statslabel,color=color)
        
        #axs_inner_line[column].hlines(column+row*spacing, np.quantile(log10dts,0.2), np.quantile(log10dts,0.8), color=(color,0.4), linestyle='-', lw=5,zorder=3)
        #axs_inner_line[column].hlines(column+row*spacing, np.min(log10dts), np.max(log10dts), color=(color,0.4), linestyle='-', lw=1,zorder=2)
        #axs_inner_line[column].scatter(np.median(log10dts), column+row*spacing, marker=marker, color=color, s=30, zorder=4) #,label="f5"+filename)
        #for d,dt in enumerate(log10dts):
        #    error_str = int(mark_min[d])*min(max((9-dt)/3,0.01),0.3)
        #    axs_inner_line[column].errorbar(dt,column+(row+0.5+0.2*int(mark_min[d])+0.1*np.random.normal(0,1,1))*spacing,
        #                        xerr = error_str, xlolims=mark_min[d], ecolor=color,
        #                        marker=marker, color=(color,0.4), markersize=np.sqrt(8), 
        ##                        zorder=8, linewidth=1, markeredgecolor=(color,0.3))
        #axs_inner_line[0].scatter(0,column+row*spacing, marker=marker, color=color, s=30, zorder=4,label="f5."+filename)

            ## Value Labeling
        text=False
        text_string = " Myr"
        text_string = ""
        if(text):
            axs_inner_line[column].text(np.quantile(log10dts,0.2),column+row*spacing,'{:03.1f}'.format(np.power(10,np.quantile(log10dts,0.2))/1e6)+text_string,
                ha='right',va='center',color=color)
            axs_inner_line[column].text(np.quantile(log10dts,0.8),column+row*spacing,'{:03.1f}'.format(np.power(10,np.quantile(log10dts,0.8))/1e6)+text_string,
                ha='left',va='center',color=color)

        axs_inner_line[column].text(np.power(10,5.1),column+row*spacing,
                ("("+str(len(times))+'/'+str(len(stats_ar))+")"),
                ha='left',va='center',color=color)
        axs_inner_line[column].text(np.power(10,5.5),column+row*spacing,
                ('{:03.1f}'.format(len(times)/len(stats_ar)*100)+"%"),
                ha='left',va='center',color=color)

        ## Adapted from https://matplotlib.org/stable/gallery/subplots_axes_and_figures/subplots_demo.html
        for ax in axs_inner_line:
            ax.label_outer()

    axs_inner_line[0].legend(loc='upper left', bbox_to_anchor=(1.0, 1.2))
    axs_inner_line[2].legend(loc='upper left', bbox_to_anchor=(1.0, 1.6))
    axs_inner_line[10].legend(loc='upper left', bbox_to_anchor=(1.0, 1.2))
    for i,ax_inner_line in enumerate(axs_inner_line):
        ax_inner_line.set_ylim(-0.1+i,0.7+i)
        ax_inner_line.set_xlim(1e5,3e9)
        ax_inner_line.set_xscale('log')
    #    ax_inner_line.xaxis.set_major_locator(mpl.ticker.MultipleLocator(1.0))
    #    ax_inner_line.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.1))
        ax_inner_line.tick_params(left=False,labelleft=False)
        if(i != 0 and i != 10): 
            ax_inner_line.tick_params(bottom=False,labelbottom=False)
            ax_inner_line.spines['bottom'].set_visible(False)
            if(i != 1):
                ax_inner_line.spines['top'].set_visible(False)
    #    ax_inner_line.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(label10))
    axs_inner_line[0].set_ylabel("Sub-Neptunes\n1/3 $M_{Nep}$")
    axs_inner_line[5].set_ylabel("Neptunes\n1 $M_{Nep}$")
    axs_inner_line[10].set_ylabel("Super-Neptunes\n3 $M_{Nep}$")
    axs_inner_line[10].set_xlabel("time from destabilization to 0.1 AU approach (yr)")
    fig_inner_line.suptitle(" ")
    fig_inner_line.set_size_inches(10,3.5)
    
    fig_inner_line.text(0.0,0.5,"planetary mass",ha='center',va='center',rotation=90)
    fig_inner_line.tight_layout()

    plt.show()
    alplot.save_plot(fig_inner_line,"../exps/"+"fig_final"+"/",filetype="fig06_f5_inner2_line_plot",svg=False,dpi=300)

    ## FIGURE 5
    for i,stats_ar in enumerate(s_ar_ar):
        t,_,_ = tuples[i]
        filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

        if (i==0): 
            color = "dimgrey"

        fig_CDF_peri, ax_CDF_peri = plt.subplots(1)

        ### CDF plots
        indices = [2000,3050,3145,3200,3250,3400,4000,14000-1]
        indices.reverse()
        colors=[(color,0.12),(color,0.24),(color,0.36),(color,0.48),
                (color,0.60),(color,0.72),(color,0.84),(color,0.96)]
        colors.reverse()
        
        times = np.flip(np.array([0,7,14,28,102,408,1000]))*1e6
        labels = ['{:3.1f}'.format(time/1e6)+" Myr" for time in times]
        labels[-1] = "100 kyr"
        xvals = [0.02,0.06,0.03,0.1,0.3,0.5,2.5]

        if(i == 0):
            xvals = [0.02,0.1,0.034,0.5,1,2,2.5]

        if(i == 5):
            xvals = [0.02,0.06,0.03,0.1,0.5,2.5]

        x_min = 0.01
        x_max = 4

        def f(array):
            f_out = np.min(array)
            return np.array([f_out])

        xs = np.logspace(np.log10(x_min),np.log10(x_max),1001)
        for j,time in enumerate(times):
            if(i == 5):
                if(j == 1):
                    continue
            ys = alstf.generate_cdf_at_time(xs,time,stats_ar,'peri_min',f=f)
            ax_CDF_peri.loglog(xs,ys,c=colors[j],label=labels[j])
        ax_CDF_peri.set_xlabel("Innermost Approach (AU)")
        ax_CDF_peri.set_ylabel("CDF")
        ax_CDF_peri.set_ylim(0.01,1)
        ax_CDF_peri.set_yscale('linear')

        ax_CDF_peri.grid(which='both',color='gainsboro')

        if(i == 0): ax_CDF_peri.text(0.015,4.7/5,"b)",ha='left',va='center',weight='bold')
        if(i == 5): ax_CDF_peri.text(0.015,4.7/5,"a)",ha='left',va='center',weight='bold')

        #ax_CDF_peri.plot([0.3,0.3],[0,0.5],c='darkgrey',linestyle=':')
        #ax_CDF_peri.plot([1e-2,0.3],[0.5,0.5],c='darkgrey',linestyle=':')

        #ax_CDF_peri.plot([0.1,0.1],[0,0.5],c='k',linestyle=':')
        #ax_CDF_peri.plot([1e-2,0.1],[0.5,0.5],c='k',linestyle=':')

        ax_CDF_peri.plot(alc.sun_radius*alc.roche_limit_constant*np.ones(2),[0,1],c='k',linestyle=':')
        ax_CDF_peri.set_xlim(max(x_min,alc.sun_radius*alc.roche_limit_constant),x_max)
        ax_CDF_peri.annotate("Roche Limit", xytext=(-0.05, -0.1), xy=(0.0, 0.0),
            arrowprops=dict(arrowstyle="->"),xycoords='axes fraction')

        ll.labelLines(ax_CDF_peri.get_lines(), zorder=2.5,xvals=xvals)

        if(filename[0] == 'C'): temp_filename = "12"+filename[1:]
        else: temp_filename = filename
        #ax_CDF_peri.set_title("f5."+temp_filename)

        fig_CDF_peri.set_size_inches(5,3.5)
        fig_CDF_peri.tight_layout()
        alplot.save_plot(fig_CDF_peri,"../exps/"+"fig_final"+"/",filetype="fig05_f5"+filename+"_cdfperi",svg=False,dpi=600)
        plt.close(fig_CDF_peri)

#tuples = [(f53n2m4atuple,True,True),
#          (f56n2m4atuple,True,True)]

if(__name__ == "__main__"):
    s_ar_ar = gen_stats(tuples, prefix_filepath="", allow_regen=False, allow_plotting=True)
    total_simnum = 0
    total_pnum = 0
    total_rggnum = 0
    for i,stats_ar in enumerate(s_ar_ar):
        total_simnum, total_pnum, total_rggnum = print_summary(tuples[i][0],stats_ar,total_simnum=total_simnum,total_pnum=total_pnum,total_rggnum=total_rggnum)
    #for i,stats_ar in enumerate([s_ar_ar[j] for j in [5]+list(range(12,14))+list(range(15,19))]):
    #    for stats in stats_ar:
    #        print(stats['static_args']['planet_masses'][0],stats['static_args']['semimajor_axi'][0],stats['delta_destabilization_time'],stats['a_01_time'],flush=True)

    #raise ValueError("OW")
    
    produce_basic_figures(tuples[3:12],s_ar_ar[3:12])
    produce_advanced_figures([tuples[j] for j in [12]+list(range(3,12))+[13]],
                             [s_ar_ar[j] for j in [12]+list(range(3,12))+[13]])

    
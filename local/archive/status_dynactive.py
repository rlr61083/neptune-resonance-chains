# %%
import numpy as np
import scipy as scp
import local.archive.sim.sim as alsimtr
import local.archive.plot.plottingfunctions as alpf
import local.archive.plot.plot as alplt
import local.archive.sim.util as alutil
import local.archive.sim.constants as alc

import local.archive.stats.stats as alstatsi
import local.archive.stats.statfunctions as alstf

import colorcet as cc

import rebound
import copy

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import time as time

num_sims_ar = [1, 3, 5, 9, 12, 
               18, 23, 24, 26, 30]
locstrings = ["6n2m4a_extend"]
#locstrings = ["3n4m4a-3o"]

for i,locstring in enumerate(locstrings):
    verbose = False
    folderstring="fivebody/"+locstring+"/"
    folder = "data"

    #num_sims = num_sims_ar[i]
    stats_ar = []

    numberstrings = []
    for j in num_sims_ar:
        numberstring = "{:03d}".format(j)
        numberstrings.append(numberstring)
    
    for numberstring in numberstrings:
        print("~~~")
        print(numberstring)
        sim, extras, outputs, static_args, control, collisions = alsimtr.load_sim(numberstring+"N"+locstring,
                                                                            folder+"/saves/"+folderstring,
                                                                            load_extras=False)
        #print(len(outputs['ti'][np.logical_not(np.isnan(outputs['ti']))]))

        max_index = len(outputs['ti'][np.logical_not(np.isnan(outputs['ti']))])

        max_time = outputs['ti'][max_index-1]

        starttime=time.time()
        for key in list(outputs.keys()):
            if(key != 'index'):
                outputs[key] = outputs[key][:outputs['index']]
        endtime=time.time()
        if(verbose):
            print("Trim Time: "+'{:0.3f}'.format(endtime-starttime)+" s")

        roche_lim = static_args['stellar_radius']*alc.sun_radius*alc.roche_limit_constant_density

        ## Compute N_coll, N_ej
        events, index_ar, body_ar, t_ej_ar, N_ej_ar = alstatsi.track_events(outputs,static_args,0,archive_save=True,verbose=False)

        ### Planetary losses plots
        if(len(events) >= 1):
            fig = plt.figure()
            axs = fig.subplots(2,len(events),sharey=True) 

            for i,event in enumerate(events):

                ## Last datapoint time, not time at which no longer have a planet
                eventtime = outputs['ti'][index_ar[i]-1]
                
                if(len(events) > 1):
                    ax1 = axs[0][i]
                    ax2 = axs[1][i]
                else:
                    ax1 = axs[0]
                    ax2 = axs[1]
                alpf.semimajor_plot(ax1,outputs,static_args)
                alpf.semimajor_plot(ax2,outputs,static_args)

                rounded_time = np.round(eventtime/1e6,0)*1e6

                ax1.set_xscale('linear')
                ax1.set_xlim(rounded_time-3e6,rounded_time+1e6)
                ax1.set_ylim(1e-2,1e2)

                ax2.set_xscale('linear')
                ax2.set_xlim(eventtime-2e5,eventtime+1)
                ax2.set_ylim(1e-2,1e2)

                if(event.collision_e == alstatsi.collision_event.CS):
                    ax1.set_title("Disruption")
                elif(event.collision_e == alstatsi.collision_event.C):
                    ax1.set_title("Collision")
                    #print(outputs['ms'][index_ar[i],:5])
                elif(event.collision_e == alstatsi.collision_event.E):
                    ax1.set_title("Ejection")

            fig.suptitle(static_args['filename']+" Planetary Losses")

            fig.set_size_inches(1+len(events)*3,7)
            #alplt.save_plot(fig,"../../../exps/system_plots/pl_losses/",filetype=locstring+numberstring+"N",dpi=300)
            plt.close()

        destab_time = alstatsi.delta_destabilization_time(outputs,
            static_args,verbose=verbose,N=-10)
        destab_time_original = alstatsi.delta_destabilization_time(outputs,
                static_args,verbose=verbose,N=1.0)
        print(destab_time)

        ###PLOT LONG-TERM INSTABILITIES
        fig = plt.figure()

        axs = fig.subplots(1,4,sharey=True) 

        for ax in axs:
            ax.plot([0,0],[0,1e4],c='dimgrey')
            ax.plot([destab_time_original-destab_time,
                    destab_time_original-destab_time],[0,1e4],c='lightgrey')

        ax1 = axs[0]
        ax2 = axs[1]
        ax3 = axs[2]
        ax4 = axs[3]
        alpf.semimajor_plot(ax1,outputs,static_args,offset_time=5e6) #destab_time)
        alpf.semimajor_plot(ax2,outputs,static_args,offset_time=5e6) #destab_time)
        alpf.semimajor_plot(ax3,outputs,static_args,offset_time=5e6) #destab_time)
        alpf.semimajor_plot(ax4,outputs,static_args,offset_time=5e6) #destab_time)

        ax1.set_xscale('linear')
        ax1.set_yscale('log')
        ax1.set_xlim(1.007e9,1.107e9)
        ax1.set_ylim(1e-2,1e4)

        ax2.set_xscale('linear')
        ax2.set_xlim(3.007e9,3.107e9)

        ax3.set_xscale('linear')
        ax3.set_xlim(5.007e9,5.107e9)

        ax4.set_xscale('linear')
        ax4.set_xlim(10.007e9,10.107e9)

        for ax in axs:
            ax.set_xlabel("yr since orbit-swapping")

        fig.suptitle(static_args['filename']+" Semimajor Axis, Eccentricity, Inclination, & AMD Evolution")

        fig.set_layout_engine('constrained')
        fig.set_size_inches(13,4)

        plt.show()
        #plt.close()

        def r_apo_condition(stats_ar,threshold_condition=None):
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
                else: print(planets_survived) 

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

        stats = alstatsi.generate_stats(outputs,verbose=False,static_args=static_args,archive_save=True)
        stats_ar.append(stats)

    header = "   "
    temp_un,temp_un_j,temp_a_ratios = r_apo_condition(stats_ar,threshold_condition=YP15)
    print(header+"YP15 Condition ///")
    print(header+header+"Unstable Systems: "+str(temp_un)+"/"+str(int(alstf.multiplicity(stats_ar)[-4])))
    print(header+header+"System Numbers: "+str(temp_un_j))#[1:-1])  
    
    unstable = 0
    unstable_j = []
    print(alstf.multiplicity(stats_ar))
    print(len(stats_ar))
    for stats in stats_ar:
        if(1e8 > (stats['stability_time'])):
            unstable += 1
            unstable_j.append(stats['static_args']['filename'])
        planets_survived = stats['planets_survived']
        #print(stats['static_args']['filename'],planets_survived,stats['stability_time'])

    print(header+"100 MYR Condition ///")
    print(header+header+"Dyn. Active Systems: "+str(unstable))
    print(header+header+"System Numbers: "+str(unstable_j))
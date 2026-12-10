## Code
import os

## Mathematics
import numpy as np
import math as m
import time as time

## Plotting
import colorcet as cc
import matplotlib as mpl
import matplotlib.pyplot as plt

import local.archive.sim.constants as alc
import local.archive.sim.util as alutil
import local.archive.plot.plottingfunctions as alpf

def ouch():
    print("OUCH")

### rebound X resonance plot
def reboundx_resonance_plot(## Output Parameters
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
                            titletext,
                            locstring="",
                            AMD=True,
                            inclinations_usage = True,
                            MHR=True,
                            use_bounds=False,
                            bounds=[0, 0]):

    if(use_bounds):
        offset_time=bounds[0]
    else:
        offset_time=0


    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']
    output_is = outputs['is']

    fig = plt.figure()

    nrows_def = 5
    ncols_def = 5
    nplots = 2 #ncols-3
    if(inclinations_usage):
        ncols_def = 6
        nplots = 3
    nres = 2
    npr = max(num_planets-1,4) ## 4
    
    if(npr > 8):
        nrows_def = 7

    nrows = npr+nrows_def
    ncols = ncols_def

    gs = mpl.gridspec.GridSpec(nrows,ncols,figure=fig)
    
    ax_main = []  ## Main orbits, descriptive outputs
    ax_res  = []  ## Resonant Plots (2-body & 3 body)
    ax_pr   = []  ## Period Ratios
    ax_mhr  = []  ## Mutual Hill Radii (now test plots)
    for i in range(ncols):
        ax_main.append(fig.add_subplot(gs[0:nrows_def,i]))
    for i in range(nres):
        ax_res.append(fig.add_subplot(gs[nrows_def:nrows,i]))
    for i in range(npr):
        if(AMD):
            if(MHR):
                ax_pr.append(fig.add_subplot(gs[nrows_def+i:nrows_def+1+i,max(nplots,nres)+1:-1]))
            else:
                ax_pr.append(fig.add_subplot(gs[nrows_def+i:nrows_def+1+i,max(nplots,nres)+1:]))
        else:
            if(MHR):
                ax_pr.append(fig.add_subplot(gs[nrows_def+i:nrows_def+1+i,max(nplots,nres):-1]))
            else:
                ax_pr.append(fig.add_subplot(gs[nrows_def+i:nrows_def+1+i,max(nplots,nres):]))

    ax_amd  = [] 
    if(AMD):
        ax_amd.append((fig.add_subplot(gs[nrows_def:nrows,max(nplots,nres)])))

    ax_mhr = []
    if(MHR):
        gs_sub = mpl.gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec = gs[nrows_def:nrows,-1]) ## Adapted from https://matplotlib.org/stable/gallery/subplots_axes_and_figures/gridspec_nested.html
        for spec in gs_sub:
            ax_mhr.append(fig.add_subplot(spec))

    labels = [[],
              [],
              []]

    for i in range(static_args['num_planets']):
        labels[0].append("a"+str(i+1))
        labels[1].append("e"+str(i+1))
        labels[2].append("i"+str(i+1))

    viridis = mpl.colormaps['viridis']
    plasma = mpl.colormaps['plasma']
    cividis = mpl.colormaps['cividis']

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = [viridis(color_indices),
              plasma(color_indices),
              cividis(color_indices)]

    ## First Subplot
    for i in range(num_planets):
        ax_main[0].semilogy(output_ti,output_as[:,i]*0,
                   label=labels[0][i],
                   color=colors[0][i])
    for i in range(num_planets):
        ax_main[0].semilogy(output_ti,output_es[:,i]*0,linestyle='--',
                   label=labels[1][i],
                   color=colors[1][i])
    for i in range(num_planets):
        ax_main[0].semilogy(output_ti,output_is[:,i]*0,linestyle=':',
                   label=labels[2][i],
                   color=colors[2][i])
    ax_main[0].legend(ncols=nplots,loc=1)

    ## First Subplot
    alpf.eccentricity_plot(ax_main[0],outputs,static_args,offset_time=offset_time)

    ## Second Subplot
    alpf.semimajor_plot(ax_main[1],outputs,static_args,lower_bound=0.01,offset_time=offset_time,force_bound=True) #,linear=True) #,lower_bound=1e-1,upper_bound=3e-1)

    ## Third Subplot
    if(inclinations_usage):
        alpf.inclination_plot(ax_main[2],outputs,static_args,offset_time=offset_time)

    ## Output Text Tables
    alpf.text_output_plots(ax_main[nplots],ax_main[nplots+1],ax_main[nplots+2],outputs,static_args,ps,limiting_mass=2*alc.earth_mass)

    if(num_planets > 1):
    ###### Two Body Resonant Parameters (set manually for now)
    ## Using the formulation of Tamayo et al. 2017 (doi:10.3847/2041-8213/aa70ea)
        alpf.two_body_res_plot(ax_res[0],outputs,static_args,offset_time=offset_time)

    if(num_planets > 2):
    ###### Three Body Resonant Parameters (set manually for now)
    ## Using the formulation of Tamayo et al. 2017 (doi:10.3847/2041-8213/aa70ea)
        alpf.three_body_res_plot(ax_res[1],outputs,static_args,offset_time=offset_time)

    ## PR Plots
    for i in range(num_planets-1):
        alpf.period_ratio_plot(ax_pr[i],outputs,static_args,planet_index_i=i,planet_index_j=i+1,offset_time=offset_time)
    if(i+1 < npr):
        for j in range(npr-i-1):
            ax_pr[j+i+1].set_axis_off()

    ## MHR Plots
    if(MHR):
        alpf.semimajor_plot(ax_mhr[0],outputs,static_args,plot_ast=True,offset_time=offset_time)
        #ax.set_xscale('linear')
        #ax[0].plot(outputs[0]['ti'],outputs[0]['as'])

        ax_mhr[0].set_xscale('log')
        #ax[0].set_ylim(-20,20)
        #ax_mhr[0].set_xlim(bounds[0],bounds[1])
        ax_mhr[0].set_ylim(3e-2,3e2)
        ax_mhr[0].grid(alpha=0.2)

        ax_mhr[1].plot(outputs['ti']-offset_time,outputs['Es'],c='k')
        ax_mhr[1].set_ylabel("System Energy")
        #ax[1].set_yscale('log')
        ax_mhr[1].set_xscale('log')
        #ax_mhr[1].set_xlim(bounds[0],bounds[1])
        #ax.set_ylim(0.01,4e1)
        ax_mhr[1].grid(alpha=0.2)

        ax_mhr[2].plot(outputs['ti']-offset_time,(outputs['ms'][:,-1]-1)/alc.neptune_mass,c='k')
        ax_mhr[2].set_ylabel("Stellar Mass Change (in Neptune Masses)")
        #ax[1].set_yscale('log')
        ax_mhr[2].set_xscale('log')
        ax_mhr[2].set_ylim(-1,5)
        #ax_mhr[2].set_xlim(bounds[0],bounds[1])
        #ax.set_ylim(0.01,4e1)
        ax_mhr[2].grid(alpha=0.2)

    if(AMD):
        alpf.AMD_plot(ax_amd[0],outputs,static_args)

    if(use_bounds):
        for ax in ax_main:
            ax.set_xlim(0,bounds[1]-bounds[0])
        for ax in ax_amd:
            ax.set_xlim(0,bounds[1]-bounds[0])
        for ax in ax_mhr:
            ax.set_xlim(0,bounds[1]-bounds[0])
        for ax in ax_res:
            ax.set_xlim(0,bounds[1]-bounds[0])
        for ax in ax_pr:
            ax.set_xlim(0,bounds[1]-bounds[0])

    fig.suptitle(titletext)
    fig.set_size_inches(22,12)
    if(inclinations_usage):
        fig.set_size_inches(28,12)
    fig.tight_layout()

    ## Save and close to file
    save_plot(fig,locstring)

def save_plot(fig,locstring,filetype="Experiment",print_outloc=True,svg=False,dpi=120):
    ## Make sure path exists; if exists, timestamps ensure no outputs will be overridden
    try:
        if(print_outloc):
            print(locstring)
        os.makedirs("exps/"+locstring)
    except:
        pass
    fileformat = ".png"
    if(svg):
        fileformat = ".svg"
    fig.savefig("exps/"+locstring+"/"+filetype+str(time.time())+fileformat,dpi=dpi,bbox_inches='tight')
    #plt.show()
    plt.close(fig)
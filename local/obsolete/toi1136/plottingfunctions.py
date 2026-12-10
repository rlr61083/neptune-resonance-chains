## Mathematics
import numpy as np
import math as m
import time as time

## Plotting
import colorcet as cc
import matplotlib as mpl

import local.archive.sim.constants as lc
import local.archive.sim.util as lutil

import astropy.constants as apc

## DEFINE A PLOT MANAGER THAT PASSES APPROPRIATE ARGUMENTS TO PLOTS??

## Alei plot, or (a(1-e) vs. i plot)
def alei_plot(ax,outputs,static_args,planet_highlight=0,cmap=mpl.colormaps['viridis']):
    num_planets = static_args['num_planets']
    output_as = outputs['as']
    output_es = outputs['es']
    output_is = outputs['is']

    labels = ["P1","P2","P3","P4","P5","P6","P7","P8","P9","P10","P11"]

    #alei = cc.m_bmw
    viridis = cmap

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = viridis(color_indices)

    for i in range(num_planets):
        if(planet_highlight == 0 or planet_highlight == i+1):
            ale = output_as[:,i]*(1-output_es[:,i])
            inc = output_is[:,i]*180/np.pi

            ax.loglog(ale,inc,
                    label=labels[i],
                    color=colors[i])

    ax.loglog([apc.R_sun/apc.au,apc.R_sun/apc.au],[0.9,90],c='r',linestyle='-')
    ax.loglog([1e-1,1e-1],[0.9,90],c='k',linestyle='--')

    ax.set_xlabel("a(1-e) (AU)")
    ax.set_xlim(1e-3,1e0)
    ax.set_ylabel("i (degrees)")
    ax.set_ylim(0.9,90)

## Plot of eccentricities over time
def eccentricity_plot(ax,outputs,static_args,cmap = mpl.colormaps['plasma']):
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_es = outputs['es']

    labels = ["e1","e2","e3","e4","e5","e6","e7","e8","e9","e10","e11"]

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    for i in range(num_planets):
        ax.loglog(output_ti[:,i]-output_ti[0,i],output_es[:,i],linestyle='--',
                   label=labels[i],color=colors[i])

    ax.set_ylim(1e-4,1e1)
    ax.set_ylabel("e")
    ax.set_xlabel("yr")

## Plot of semimajor axi over time, with perihelion and aphelion
def semimajor_plot(ax,outputs,static_args,cmap=mpl.colormaps['viridis'],offset_time=0,plot_ast=True):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']

    labels = ["a1","a2","a3","a4","a5","a6","a7","a8","a9","a10","a11"]

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    initial_time = np.nanmean(output_ti[0])
    #print(initial_time)

    for i in range(num_planets):
        #print(output_ti[0,i],output_as[0,i],output_es[0,i])
        #print(output_ti[1,i],output_as[1,i],output_es[1,i])

        ax.loglog(output_ti[:,i]-initial_time-offset_time,output_as[:,i],color=colors[i],label=labels[i])

        ## Eccentricity Bounds
        ax.loglog(output_ti[:,i]-initial_time-offset_time,output_as[:,i]*(1+output_es[:,i]),color=colors[i],alpha=0.4)
        ax.loglog(output_ti[:,i]-initial_time-offset_time,output_as[:,i]*(1-output_es[:,i]),color=colors[i],alpha=0.4)
    if(plot_ast):
        for i in range(num_asteroids):
            timeavgposnvalue = output_as*(1+np.power(output_es,2)/2) ## source on this?
            ax.loglog(output_ti[:,i+num_planets]-initial_time-offset_time,timeavgposnvalue[:,i+num_planets],color='k',linestyle=':',alpha=0.4)

            ## Diamond markers at end
            #isAlive = True
            #for j,timeout in enumerate(output_ti[:,i+num_planets]):
            #    if(isAlive and np.isnan(timeout)):
            #        isAlive = False
            #        if(j > 0):
            #            ax.scatter(output_ti[j-1,i+num_planets]-output_ti[0,i],timeavgposnvalue[j-1,i+num_planets],color='k',alpha=0.2,marker='D')

            ### Eccentricity Bounds
            #ax_main[1].semilogy(output_ti[:,i+num_planets],output_as[:,i+num_planets]*(1+output_es[:,i+num_planets]),color='k',linestyle=':',alpha=0.0)
            #ax_main[1].semilogy(output_ti[:,i+num_planets],output_as[:,i+num_planets]*(1-output_es[:,i+num_planets]),color='k',linestyle=':',alpha=0.0)

    lower_bound = 1e-2
    upper_bound = 1e2
    if(np.nanmin(output_as) < lower_bound):
        lower_bound = np.nanmin(output_as)
    if(np.nanmax(output_as) > upper_bound):
        upper_bound = np.nanmax(output_as)
    #print("LB: "+str(lower_bound))
    #print(np.nanmin(output_as))
    ax.set_ylim(lower_bound,upper_bound)
    ax.set_xlabel("yr")
    ax.set_ylabel("AU")

## Plot of inclinations over time
def inclination_plot(ax,outputs,static_args,cmap=mpl.colormaps['cividis']):    
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_is = outputs['is']

    labels = ["i1","i2","i3","i4","i5","i6","i7","i8","i9","i10","i11"]

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    for i in range(num_planets):
        ax.semilogx(output_ti[:,i]-output_ti[0,i],output_is[:,i]*180/np.pi,color=colors[i],label=labels[i])
    ax.set_xlabel("yr")
    ax.set_ylabel("i (Degrees)")

def text_output_plots(ax1,ax2,ax3,outputs,static_args,ps):
    num_planets = static_args['num_planets']
    planet_masses = static_args['planet_masses']
    orbital_periods = static_args['orbital_periods']
    semimajor_axi = static_args['semimajor_axi']
    eccentricities = static_args['eccentricities']
    inclinations = static_args['inclinations']
    tau_as = static_args['tau_as']
    tau_es = static_args['tau_es']
    tau_factor = static_args['tau_factor']
    tau_exp_cutoff_timescale = static_args['tau_exp_cutoff_timescale']
    stage_times = static_args['stage_times']
    stellar_mass = static_args['stellar_mass']
    num_asteroids = static_args['num_asteroids']
    resonant_int = static_args['resonant_int']
    resonant_order = static_args['resonant_order']

    total_integration_time = np.sum(stage_times)

    ## Generate Strings
    parameter_string = ("Run Parameters \n"
                        + "   " + "Total Int. Time:     " + str(total_integration_time) + " yr\n"
                        + "   " + "Stellar Mass (MSun): " + str(stellar_mass) + "\n"
                        + "   " + "Expected Resonance:  " + str(resonant_int+resonant_order) + "/" + str(resonant_int) + "\n"
                        + "   " + "Tau Factor:          " + str(tau_factor) + "\n"
                        + "   " + "Tau Exp. Factor:     " + str(tau_exp_cutoff_timescale) + "\n"
                        + "   " + "Stage Times: \n")
    for i in range(len(stage_times)):
        parameter_string = (parameter_string + "   "+"   "+"Stage "+str(i+1)+" Time: "+str(stage_times[i])+ "\n")
    
    initial_planet_string = ("Planet Initial Parameters \n")
    for i in range(num_planets):
        initial_planet_string = initial_planet_string + ("Planet "+str(i+1)+":" + "\n"
                        + "   " + "a:  " + '{:>8}'.format('{:0.4f}'.format(semimajor_axi[i]))
                        + "   " + "e:  " + '{:>6}'.format('{:0.4f}'.format(eccentricities[i]))
                        + "   " + "i:  " + '{:>6}'.format('{:0.4f}'.format(inclinations[i]*180/np.pi)) + "\n"
                        + "   " + "P:  " + '{:>8}'.format('{:0.4f}'.format((orbital_periods[i])))
                        + "   " + "tau_a/tau_e:  " + '{:>9}'.format('{:0.4f}'.format(tau_as[i]/tau_es[i])) + "\n"
                        + "   " + "M:  " + '{:>8}'.format('{:0.4f}'.format((planet_masses[i]/lc.earth_mass)))
                        + "   " + "tau_e/T1:     " + '{:>9}'.format('{:0.4f}'.format(tau_es[i]/stage_times[0])) + "\n"
                        + "")
    
    current_indices = np.full(num_planets+num_asteroids+1,np.nan) ## 0 index is the star; should not be referenced
    for i in range(min(num_planets,len(ps)-1)):
        if(ps[i+1].m > 2*lc.earth_mass):
            j = int(ps[i+1].hash.value)
            current_indices[j] = i  ## Set up mapping for planet current parameters

    current_planet_string = ("Planet Current Parameters \n")
    for i in range(num_planets):
        j = (current_indices[i+1])
        if (not np.isnan(j)):
            j = int(j)
            current_planet_string = current_planet_string + ("Planet "+str(i+1)+":" + "\n"
                        + "   " + "a:  " + '{:>8}'.format('{:0.4f}'.format(ps[j+1].a))
                        + "   " + "e:  " + '{:>6}'.format('{:0.4f}'.format(ps[j+1].e))
                        + "   " + "i:  " + '{:>6}'.format('{:0.4f}'.format(ps[j+1].inc*180/np.pi)) + "\n"
                        + "   " + "P:  " + '{:>8}'.format('{:0.4f}'.format((ps[j+1].P)))
                        + "   " + "tau_a/tau_e:  " + '{:>9}'.format('{:0.4f}'.format(ps[j+1].params["tau_a"]/ps[j+1].params["tau_e"])) + "\n"
                        + "   " + "M:  " + '{:>8}'.format('{:0.4f}'.format((ps[j+1].m/lc.earth_mass)))
                        + "   " + "tau_e/T1:     " + '{:>9}'.format('{:0.4f}'.format(ps[j+1].params["tau_e"]/stage_times[0])) + "\n"
                        + "")

    period_table = ("Final Period Ratios Table" + "\n" +
                    "Num/Den ")
    for i in range(min(num_planets,len(ps)-1)):
        if(ps[i+1].m > lc.earth_mass):
            period_table = period_table+("      "+"P"+str(ps[i+1].hash.value))
    period_table = period_table + "\n"
    l = 0
    for i in range(min(num_planets,len(ps)-1)):
        k = 0
        if(ps[i+1].m > lc.earth_mass):
            period_table = period_table +("P"+str(ps[i+1].hash.value)+"      ")
            for j in range(i+1):
                if (ps[j+1].m > lc.earth_mass):
                    if(k == l-1):
                        period_table = period_table + '{:>8}'.format("["+'{:1.4f}'.format(ps[i+1].P/ps[j+1].P))
                        period_table = period_table + "]"
                    elif(j == i and i != 0):
                        period_table = period_table + '{:>7}'.format('{:1.4f}'.format(ps[i+1].P/ps[j+1].P))
                    else:
                        period_table = period_table + '{:>8}'.format('{:1.4f}'.format(ps[i+1].P/ps[j+1].P))
                    k += 1
            period_table = period_table + "\n"
            l += 1

    ax3.text(0,1,period_table + "\n" + parameter_string,family="monospace",va="top")
    #ax[2].text(0,0.5,period_table,family="monospace")
    ax3.set_axis_off()

    ax1.text(0,1,initial_planet_string,family="monospace",va="top")
    #ax[2].text(0,0.5,period_table,family="monospace")
    ax1.set_axis_off()

    ax2.text(0,1,current_planet_string,family="monospace",va="top")
    #ax[2].text(0,0.5,period_table,family="monospace")
    ax2.set_axis_off()

def two_body_res_plot(ax,outputs,static_args,cmap=cc.m_bkr):
    num_planets = static_args['num_planets']
    resonant_int = static_args['resonant_int']
    resonant_order = static_args['resonant_order']

    output_ti = outputs['ti']
    output_ls = outputs['ls']
    output_ws = outputs['ws']

    ###### Two Body Resonant Parameters (set manually for now)
    ## Using the formulation of Tamayo et al. 2017 (doi:10.3847/2041-8213/aa70ea)
    p_vals = np.ones(num_planets - 1,dtype=np.int64)*resonant_int  ## 3 p 1 q for 4:3 ; 2 p 1 q for 3:2
    q_vals = np.ones(num_planets - 1,dtype=np.int64)*resonant_order
    
    num_colors_2br = num_planets - 1
    offset_2br = 1/(num_colors_2br*2)
    color_indices_2br = np.linspace(offset_2br,1-offset_2br,num_colors_2br)

    colors_2br=cmap(color_indices_2br)
    labels_2br = []
    for i in range(num_planets-1):
        labels_2br.append("P"+str(i+1)+",P"+str(i+2)+"  ("+str((p_vals[i]+q_vals[i]))+":"+str(p_vals[i])+")")

    for i in range(num_planets-1):
        rot_constant = 120
        ## See Eqn. 8.8 of Solar System Dynamics
        twobodyresonance = ((p_vals[i]+q_vals[i])*output_ls[:,i+1]
                              - p_vals[i]*output_ls[:,i] 
                              - q_vals[i]*output_ws[:,i]) * 180/np.pi
        twobodyresonance = (twobodyresonance + rot_constant ) % 360

        ax.scatter(output_ti[:,i]-output_ti[0,i],twobodyresonance,
                       color=colors_2br[i],label=labels_2br[i],marker='+')
        #ax.set_xscale('log')
        ax.set_ylim(0,360)
        ax.set_ylabel("Two-Body Resonant Angle (+"+str(rot_constant)+" deg.)")
        ax.legend(loc=1)

    ax.set_xlabel("yr")

def three_body_res_plot(ax,outputs,static_args,cmap=cc.m_bkr):
    num_planets = static_args['num_planets']
    resonant_int = static_args['resonant_int']
    resonant_order = static_args['resonant_order']

    output_ti = outputs['ti']
    output_ls = outputs['ls']

    ###### Three Body Resonant Parameters (set manually for now)
    num_colors_3br = num_planets - 2
    offset_3br = 1/(num_colors_3br*2)
    color_indices_3br = np.linspace(offset_3br,1-offset_3br,num_colors_3br)

    colors_3br=cmap(color_indices_3br)
    labels_3br = []
    for i in range(num_planets-2):
        labels_3br.append("P"+str(i+1)+",P"+str(i+2)+",P"+str(i+3))

    ## Using the formulation of Tamayo et al. 2017 (doi:10.3847/2041-8213/aa70ea)
    p_vals = np.ones(num_planets - 1,dtype=np.int64)*resonant_int
    q_vals = np.ones(num_planets - 1,dtype=np.int64)*resonant_int+resonant_order

    for i in range(num_planets-2):
        ## See Eqn. 8.258 of Solar System Dynamics
        threebodyresonance = (p_vals[i]*output_ls[:,i] 
                              - (p_vals[i]+q_vals[i])*output_ls[:,i+1]
                              + q_vals[i]*output_ls[:,i+2]) * 180/np.pi
        threebodyresonance = (threebodyresonance) % 360

      #  print(len(colors_3br),len(labels_3br))

        ax.scatter(output_ti[:,i]-output_ti[0,i],threebodyresonance,
                       color=colors_3br[i],label=labels_3br[i],marker='+')
        ax.set_xscale('log')
        ax.set_ylim(0,360)
        ax.set_ylabel("Three-Body Resonant Angle")
        ax.legend(loc=1)

    ax.set_xlabel("yr")

def energy_plot(ax,outputs,static_args,cmap=cc.m_cyclic_ymcgy_60_90_c67):
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_Es = outputs['Es']

    ax.set_xlabel("yr")

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    labels=["P1","P2","P3","P4","P5","P6"]

    for i in range(num_planets):
        ax.semilogx(output_ti[:,i],output_Es,color=colors[i],label=labels[i])
    ax.legend(loc=3)

def period_ratio_plot(ax,outputs,static_args,planet_index_i=0,planet_index_j=1):
    num_planets = static_args['num_planets']
    resonant_order = static_args['resonant_order']
    resonant_int = static_args['resonant_int']

    if(type(resonant_int) != int):
        resonant_order = resonant_order[planet_index_i]
        resonant_int = resonant_int[planet_index_i]
        for i in range(planet_index_j-planet_index_i-1):
            resonant_order = resonant_order*resonant_order[planet_index_i+i+1]
            resonant_int = resonant_int*resonant_int[planet_index_i+i+1]

    output_ti = outputs['ti']
    output_ps = outputs['ps']

    ax.plot(output_ti[:,planet_index_i],
            output_ps[:,planet_index_j]/output_ps[:,planet_index_i],
            color='k')

    min_time = 0
    min_time = np.nanmin(output_ti)
    max_time = np.nanmax(output_ti)

    ## Resonance Calc
    color_res = 'g'
    if(resonant_order == 1):
        color_res='r'
    elif(resonant_order == 2):
        color_res='b'

    ratio_of_commensurability = (resonant_int + resonant_order)/resonant_int
    ax.semilogx([0,max_time],[ratio_of_commensurability,ratio_of_commensurability],c=color_res,linestyle=':')

    ax.set_xlabel("P"+str(planet_index_j+1)+"/P"+str(planet_index_i+1))
    ax.set_xlim(min_time,max_time)

def mutual_hill_radius_plot(ax,outputs,static_args,planet_index_i=0,planet_index_j=1):
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_as = outputs['as']
    output_ms = outputs['ms']

    min_time = 0
    min_time = np.nanmin(output_ti)
    max_time = np.nanmax(output_ti)

    a_bar = (output_as[:,planet_index_i]+output_as[:,planet_index_j])/2 
    X = np.power(((output_ms[:,planet_index_i]+output_ms[:,planet_index_j])/3*static_args['stellar_mass']),1/3)/2
    pair_mhr = a_bar*2*X ## Using the definition of Tremaine
    ax.semilogx(output_ti[:,planet_index_i],pair_mhr,color='k') ## Testing as a func. of internal semimajor axis /output_as[:,i]

    #DC = 2*np.sqrt(3)/(1+2*np.sqrt(3)*X)
    #maximal_mhr = (output_as[:,i+1]-output_as[:,i])/DC ## see also https://arxiv.org/pdf/1703.08426 Obertas et al.
    #ax.plot(output_ti[:,0],maximal_mhr,c='k',linestyle=':')
    ax.set_xlabel("Planet "+str(planet_index_j+1)+"-Planet "+str(planet_index_i+1)+" mutual hill radius")
    ax.set_xlim(min_time,max_time)

def AMD_plot(ax,outputs,static_args,cmap=cc.m_CET_C1,norm_index=0):
    num_planets = static_args['num_planets']
    stellar_mass = static_args['stellar_mass']
    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']
    output_is = outputs['is']
    output_ms = outputs['ms']

    ax.set_xlabel("yr")

    num_colors_amd = num_planets
    offset_amd = 1/(num_colors_amd*2)
    color_indices_amd = np.linspace(offset_amd,1-offset_amd,num_colors_amd)
    colors_amd=cmap(color_indices_amd)

    labels_amd=["P1","P2","P3","P4","P5","P6","P7","P8","P9","P10","P11"]

    ## Revisit the normalization on this later.
    AMD_array = np.zeros((output_as).shape)
    for i in range(num_planets):
        #print(planet_masses[i],stellar_mass)
        AMD = lutil.AMD_2011(output_as[:,i],output_es[:,i],output_is[:,i],output_ms[:,i],stellar_mass)  ## REPLACE WITH OUTPUT_MS WHEN WE GET THERE
        AMD_array[:,i] = AMD
    AMD_total = np.nansum(AMD_array,axis=1)
    AMD_mean_total = (AMD_total[norm_index])
    output_ti_total = np.nanmean(output_ti,axis=1)
    ax.loglog(output_ti_total-output_ti_total[0],AMD_total/AMD_mean_total,color='k',label="AMD")
    for i in range(num_planets):
        ax.plot(output_ti[:,i]-output_ti[0,i],AMD_array[:,i]/AMD_mean_total,color=colors_amd[i],label=labels_amd[i])
    ax.legend(loc=3)

def draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=1,c='k'):
    E = np.linspace(-np.pi,np.pi,N)
    f = lutil.f_from_E(e,E) ## Eq. 2.46 of Murray and Dermott
    r = lutil.r_from_E(a,e,E) ## Eq. 2.42 of Murray and Dermott

    ## Eq. 2.122 of Murray and Dermott
    ellipse_X, ellipse_Y, ellipse_Z = lutil.orbit_xyz(f,r,Omega,omega,I)

    ax.plot(ellipse_X,ellipse_Y,linewidth=linewidth,c=c)

    return ellipse_X, ellipse_Y, ellipse_Z

def draw_inclined_ellipses(ax,ax_upper,ax_right,a,e,I,Omega,omega,N,linewidth=1,c='k'):
    ellipse_X, ellipse_Y, ellipse_Z = draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=linewidth,c=c)
    ax_upper.plot(ellipse_X,ellipse_Z,linewidth=linewidth,c=c)
    ax_right.plot(ellipse_Z,ellipse_Y,linewidth=linewidth,c=c)

### Generate ellipse plots
### Idea is based off of rebound's OrbitPlot. Implementation is my own, but the same underlying equations (2.41, 2.46, 2.122 of Murray and Dermott) are used [see also tools.c of the Rebound distribution]. 
def ellipse_plot(ax,outputs,static_args,index=0,N=41,colors=[],detail=False,fig=None,boundary=20):
    output_as = outputs['as']
    output_es = outputs['es']
    output_is = outputs['is']
    output_ws = outputs['ws']
    try:
        output_Os = outputs['Os']
    except:
        print("No Omega detected, plotting with Omega = 0")
        output_Os = np.zeros(shape=output_as.shape)

    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']

    if(detail):
        gs = ax.get_subplotspec()
        axi = gs.subgridspec(4, 4)
        ax.set_axis_off()
        ax_main = fig.add_subplot(axi[1:,:-1])
        ax_upper = fig.add_subplot(axi[0,:-1],sharex=ax_main)
        ax_right = fig.add_subplot(axi[1:,-1],sharey=ax_main)

    lw_plan = 1
    #print(colors)
    if(len(colors) == 0):
        colors = ['k' for i in range(num_planets)]
    else:
        lw_plan = lw_plan*2

    for i in range(num_planets):
        Omega = output_Os[index,i]
        omega = output_ws[index,i] - Omega
        a = output_as[index,i]
        e = output_es[index,i]
        I = output_is[index,i]

        if(detail):
            draw_inclined_ellipses(ax_main,ax_upper,ax_right,a,e,I,Omega,omega,N,linewidth=lw_plan,c=colors[i])
        else:
            draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=lw_plan,c=colors[i])

    ## Frame 1491 of Ellipse Plots
    #hashmap = np.linspace(0,34,35).astype(int)
    #hashmap[12] = 9
    #hashmap[16] = 5
    #hashmap[18] = 8
    #hashmap[19] = 10
    #hashmap[28] = 7

    ## Frame 1038 of Ellipse Plots
    #hashmap = np.linspace(0,34,35).astype(int)
    #hashmap[31] = 8
    #hashmap[33] = 13
    #hashmap[34] = 14
    #hashmap[27] = 15
    #hashmap[28] = 20
    #hashmap[29] = 25

    ## Frame 1730 of Ellipse Plots
    #hashmap = np.linspace(0,34,35).astype(int)
    #hashmap[12] = 7
    #hashmap[16] = 5
    #hashmap[18] = 8
    #hashmap[19] = 6

    ## Frame 1555 of Ellipse Plots
    #hashmap = np.linspace(0,34,35).astype(int)
    #hashmap[12] = 9
    #hashmap[16] = 5
    #hashmap[18] = 8
    #hashmap[19] = 10
    #hashmap[28] = 7

    ## Frame 2000 of Ellipse Plots
    #hashmap = np.linspace(0,34,35).astype(int)
    #hashmap[12] = 0
    #hashmap[19] = 5

    for i in range(num_asteroids):
        Omega = output_Os[index,i+num_planets] #hashmap[i+num_planets]]
        omega = output_ws[index,i+num_planets] - Omega
        a = output_as[index,i+num_planets]
        e = output_es[index,i+num_planets]
        I = output_is[index,i+num_planets]
        
        #print(a,e,I,Omega,omega)

        if(detail):
            draw_inclined_ellipses(ax_main,ax_upper,ax_right,a,e,I,Omega,omega,N,linewidth=0.2,c='k')
        else:
            draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=0.2,c='k')
    
    if(detail):
        ax_main.scatter(0,0,marker='*',c='k')
        ax_upper.scatter(0,0,marker='*',c='k')
        ax_right.scatter(0,0,marker='*',c='k')

        ax_main.set_ylim(-1*boundary,boundary)
        ax_main.set_xlim(-1*boundary,boundary)
        ax_main.set_aspect('equal')

        ax_upper.set_ylim(-1/4*boundary,1/4*boundary)
        ax_upper.set_xlim(-1*boundary,boundary)
        ax_upper.set_aspect('equal')

        ax_right.set_ylim(-1*boundary,boundary)
        ax_right.set_xlim(-1/4*boundary,1/4*boundary)
        ax_right.set_aspect('equal')
    else:
        ax.scatter(0,0,marker='*',c='k')

        ax.set_ylim(-1*boundary,boundary)
        ax.set_xlim(-1*boundary,boundary)
        ax.set_aspect('equal')

def simple_destabilization_plot(ax,stats_ar,key,yrs_to_planetesimals = 44000000,c='k',label="",constant=0):
    dts = []
    for stats in stats_ar:
        #planets_survived = stats['planets_survived']
        destabilization_time = stats[key]
        dts.append(destabilization_time)
    dts = np.array(dts)
    ax.scatter(dts-yrs_to_planetesimals,np.ones(len(dts))*constant,c=c,marker='+',label=label)
    ax.set_xscale('log')
    ax.set_xlabel('Destabilization Time (yrs after planetesimals added)')
    #ax.set_ylabel('# Planets Surviving 100 Myr')
    return dts

def simple_a_crossing_plot(ax,stats_ar,key,yrs_to_planetesimals = 44000000,c='k',label="",constant=0):
    dts = []
    for stats in stats_ar:
        #planets_survived = stats['planets_survived']
        destabilization_time = stats[key]
        dts.append(destabilization_time)
    dts = np.array(dts)
    ax.scatter(dts-yrs_to_planetesimals,np.ones(len(dts))*constant,c=c,marker='+',label=label)
    ax.set_xscale('log')
    ax.set_xlabel('0.1 AU Crossing Time (yrs after planetesimals added)')

def complex_destabilization_plot(ax,stats,yrs_to_planetesimals = 44000000,c='k'):
    outputs = stats['outputs']
    static_args = stats['static_args']

    gtimes = np.ones(2)*stats['gladman_destabilization_time']-yrs_to_planetesimals
    dtimes = np.ones(2)*stats['delta_destabilization_time']-yrs_to_planetesimals
    dtimes2 = np.ones(2)*stats['delta2_destabilization_time']-yrs_to_planetesimals
    dtimes05 = np.ones(2)*stats['delta05_destabilization_time']-yrs_to_planetesimals

    ax.plot(dtimes,[0.1,100],c=('k',0.7),linestyle=":")
    ax.plot(dtimes2,[0.1,100],c=('k',0.7),linestyle=":")
    ax.plot(dtimes05,[0.1,100],c=('k',0.7),linestyle=":")
    ax.plot(gtimes,[0.1,100],c=('r',0.7),linestyle=":")

    semimajor_plot(ax,outputs,static_args,offset_time=yrs_to_planetesimals)

def complex_a_crossing_plot(ax,stats,yrs_to_planetesimals = 44000000,c='k'):
    outputs = stats['outputs']
    static_args = stats['static_args']

    atimes_01 = np.ones(2)*stats['a_01_time']-yrs_to_planetesimals
    atimes_03 = np.ones(2)*stats['a_03_time']-yrs_to_planetesimals
    atimes_05 = np.ones(2)*stats['a_05_time']-yrs_to_planetesimals

    ax.plot(atimes_01,[0.1,100],c=('b',0.7),linestyle=":")
    ax.plot(atimes_03,[0.1,100],c=('b',0.7),linestyle=":")
    ax.plot(atimes_05,[0.1,100],c=('b',0.7),linestyle=":")
    ax.plot([0,1e8],[0.1,0.1],c=('r',0.7),linestyle=":")
    ax.plot([0,1e8],[0.3,0.3],c=('r',0.7),linestyle=":")
    ax.plot([0,1e8],[0.5,0.5],c=('r',0.7),linestyle=":")

    semimajor_plot(ax,outputs,static_args,offset_time=yrs_to_planetesimals)

def stats_histogram(ax,key,stats_ar,keyname="Parameter",
                    c=('steelblue',0.7),density=False,limits=[np.nan,np.nan],
                    logx=False,logy=False,N=20,label="",scalefactor=1,modulus=np.inf):
    data_for_hist = np.array([])
    for stats in stats_ar:
        planets_survived = stats['planets_survived']
        data_for_hist = np.concatenate((data_for_hist,stats[key][:planets_survived]),axis=0)
    basic_histogram(ax,data_for_hist,keyname=keyname,
                    c=c,density=density,limits=limits,
                    logx=logx,logy=logy,N=N,label=label,scalefactor=scalefactor,modulus=modulus)

def stats_histogram_compare(ax,key,*stats_ars,keyname="Parameter",
                            cs=None,density=False,limits=[np.nan,np.nan],
                            logx=False,logy=False,N=20,labels=None,scalefactor=1,modulus=np.inf):
    if(cs != None):
        if(len(cs) != len(stats_ars)):
            cs = None
    if(labels != None):
        if(len(labels) != len(stats_ars)):
            labels = None
    
    if(cs == None):
        cs = []
        for i in range(len(stats_ars)):
            cs.append(('steelblue',0.5))
    if(labels == None):
        labels = []
        for i in range(len(stats_ars)):
            labels.append("")
    
    for i in range(len(stats_ars)):
        stats_histogram(ax,key,stats_ars[i],
                            keyname=keyname,c=cs[i],logx=logx,logy=logy,N=N,
                            limits=limits,density=density,label=labels[i],
                            scalefactor=scalefactor,modulus=modulus)
        
def basic_histogram(ax,data_for_hist,keyname="Parameter",
                    c=('steelblue',0.7),density=False,limits=[np.nan,np.nan],
                    logx=False,logy=False,N=20,label="",scalefactor=1,modulus=np.inf):
    data_for_hist = np.array(data_for_hist)*scalefactor%modulus ## Scalefactor is here to convert degrees to rad, etc.

    ## Set up bins vs. set up log bins
    bins = []
    lower_limit = np.nanmin([np.min(data_for_hist),limits[0]])
    upper_limit = np.nanmax([np.max(data_for_hist),limits[1]])
    if(logx):
        bins = np.logspace(np.log10(lower_limit),np.log10(upper_limit),N+1)
    else:
        bins = np.linspace(lower_limit,upper_limit,N+1)
    #print(bins,density)
    ax.hist(data_for_hist,bins=bins,density=density,color=c,range=limits,log=logy,label=label)
    
    if(density):
        ax.set_ylabel("Density of Planets")
    else:
        ax.set_ylabel("Count")
    ax.set_xlabel(keyname)
    if(not(np.isnan(limits[0])) and not(np.isnan(limits[1]))):
        ax.set_xlim(limits)
    if(logx):
        ax.set_xscale('log')
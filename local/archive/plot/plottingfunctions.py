## Mathematics
import numpy as np
import math as m
import time as time
import rebound as rebound

## Plotting
import colorcet as cc
import matplotlib as mpl

import local.archive.sim.constants as alc
import local.archive.sim.util as alutil
import local.archive.stats.stats as alstats
import local.archive.stats.statfunctions as alstf

import astropy.constants as apc

## Alei plot, or (a(1-e) vs. i plot)
def alei_plot(ax,outputs,static_args,planet_highlight=0,cmap=mpl.colormaps['viridis']):
    num_planets = static_args['num_planets']
    output_as = outputs['as']
    output_es = outputs['es']
    output_is = outputs['is']

    labels = []
    for i in range(num_planets):
        labels.append("P"+str(i+1))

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
def eccentricity_plot(ax,outputs,static_args,cmap = mpl.colormaps['plasma'],offset_time=0):
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_es = outputs['es']

    labels = []
    for i in range(num_planets):
        labels.append("e"+str(i+1))

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    for i in range(num_planets):
        ax.loglog(output_ti-output_ti[0]-offset_time,output_es[:,i],linestyle='--',
                   label=labels[i],color=colors[i])

    ax.set_ylim(1e-4,1e1)
    ax.set_ylabel("e")
    ax.set_xlabel("yr")

## Plot of semimajor axi over time, with perihelion and aphelion
def semimajor_plot(ax,outputs,static_args,cmap=mpl.colormaps['viridis'],offset_time=0,lower_bound = 1e-1,upper_bound = 1e4,plot_ast=True,linear=False,force_bound=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']
    output_ti = outputs['ti']
    output_as = outputs['as']
    output_es = outputs['es']

    labels = []
    for i in range(num_planets):
        labels.append("a"+str(i+1))

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    initial_time = output_ti[0]

    for i in range(num_planets):

        ax.loglog(output_ti-initial_time-offset_time,output_as[:,i],color=colors[i],label=labels[i])

        ## Eccentricity Bounds
        ax.loglog(output_ti-initial_time-offset_time,output_as[:,i]*(1+output_es[:,i]),color=colors[i],alpha=0.4)
        ax.loglog(output_ti-initial_time-offset_time,output_as[:,i]*(1-output_es[:,i]),color=colors[i],alpha=0.4)

        isAlive = True
        for j,timeout in enumerate(output_as[:,i]):
            if(isAlive and np.isnan(timeout)):
                isAlive = False
                if(j > 0):
                    ax.scatter(output_ti[j-1]-initial_time-offset_time,output_as[j-1,i],color='r',marker='x',zorder=8)

    if(plot_ast):
        for i in range(num_asteroids):
            timeavgposnvalue = output_as*(1+np.power(output_es,2)/2) ## Tremaine 2023

            positive_mask = timeavgposnvalue[:,i+num_planets] > 0
            ax.loglog((output_ti-initial_time-offset_time)[positive_mask],
                      timeavgposnvalue[:,i+num_planets][positive_mask],color='k',linestyle=':',alpha=0.4)

    if(np.nanmin(output_as) < lower_bound and not force_bound):
        lower_bound = np.nanmin(output_as*(1-output_es))
    if(np.nanmax(output_as) > upper_bound and not force_bound):
        upper_bound = np.nanmax(output_as*(1+output_es))

    ax.set_ylim(lower_bound,upper_bound)
    ax.set_xlabel("yr")
    ax.set_ylabel("AU")
    if(linear):
        ax.set_xscale('linear')

## Plot of inclinations over time
def inclination_plot(ax,outputs,static_args,cmap=mpl.colormaps['cividis'],offset_time=0):    
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_is = outputs['is']

    labels = []
    for i in range(num_planets):
        labels.append("i"+str(i+1))

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    for i in range(num_planets):
        ax.semilogx(output_ti-output_ti[0]-offset_time,output_is[:,i]*180/np.pi,color=colors[i],label=labels[i])
    ax.set_xlabel("yr")
    ax.set_ylabel("i (Degrees)")

def text_output_plots(ax1,ax2,ax3,outputs,static_args,ps,limiting_mass=2*alc.earth_mass):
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

    ## Run Parameters
    parameter_string = ("Run Parameters \n"
                        + "   " + "Total Int. Time:     " + str(total_integration_time) + " yr\n"
                        + "   " + "Stellar Mass (MSun): " + str(stellar_mass) + "\n"
                        + "   " + "Current Mass (MSun): " + '{:0.4f}'.format(ps[0].m) + "\n"
                        + "   " + "Expected Resonance:  " + str(resonant_int+resonant_order) + "/" + str(resonant_int) + "\n"
                        + "   " + "Tau Factor:          " + str(tau_factor) + "\n"
                        + "   " + "Tau Exp. Factor:     " + str(tau_exp_cutoff_timescale) + "\n"
                        + "   " + "Stage Times: \n")
    for i in range(len(stage_times)):
        parameter_string = (parameter_string + "   "+"   "+"Stage "+str(i+1)+" Time: "+str(stage_times[i])+ "\n")

    parameter_string += "\n"

    parameter_string += "   " + "Filename:      " + str(static_args['filename']) + "\n"
    parameter_string += "   " + "Box Size (AU): " + str(static_args['box_size']) + "\n"
    parameter_string += "   " + "GR:            " + str(static_args['gr']) + "\n"
    parameter_string += "   " + "Spin Tides:    " + str(static_args['tcl']) + "\n"
    if(static_args['tcl']):
        parameter_string += "   " + "   " + "Stellar C:      " + str(static_args['c_star']) + "\n"
        parameter_string += "   " + "   " + "Stellar k2:     " + str(ps[0].params['k2']) + "\n"
        parameter_string += "   " + "   " + "Stellar tau:    " + '{:2.4e}'.format(ps[0].params['tau']) + "\n"
        for j in range(static_args['num_planets']):
            parameter_string += "   " + "   " + "Q_eff_"+'{:02d}'.format(j+1)+":   " + '{:2.4e}'.format(1/(2*2*np.pi/orbital_periods[j]*static_args['tau_planets'][j])) + "\n"
        parameter_string += ("   " + "   " + "Current Omega: [" + '{:>8}'.format('{:0.2f}'.format(2*np.pi*365.25/rebound.xyz_to_spherical(ps[0].params['Omega'])[0])) 
                                                                     + '{:>8}'.format('{:0.2f}'.format(np.degrees(rebound.xyz_to_spherical(ps[0].params['Omega'])[1])))
                                                                     + '{:>8}'.format('{:0.2f}'.format(np.degrees(rebound.xyz_to_spherical(ps[0].params['Omega'])[2]))) + "]\n")

    ## Initial Parameters
    initial_planet_string = ("Planet Initial Parameters \n")
    for i in range(num_planets):
        initial_planet_string = initial_planet_string + ("Planet "+str(i+1)+":" + "\n"
                        + "   " + "a:  " + '{:>8}'.format('{:0.4f}'.format(semimajor_axi[i]))
                        + "   " + "e:  " + '{:>6}'.format('{:0.4f}'.format(eccentricities[i]))
                        + "   " + "i:  " + '{:>6}'.format('{:0.2f}'.format(inclinations[i]*180/np.pi)) + "\n"
                        + "   " + "P:  " + '{:>8}'.format('{:0.4f}'.format((orbital_periods[i])))
                        + "   " + "tau_a/tau_e:  " + '{:>9}'.format('{:0.4f}'.format(tau_as[i]/tau_es[i])) + "\n"
                        + "   " + "M:  " + '{:>8}'.format('{:0.4f}'.format((planet_masses[i]/alc.earth_mass)))
                        + "   " + "tau_e/T1:     " + '{:>9}'.format('{:0.4f}'.format(tau_es[i]/stage_times[0])) + "\n"
                        + "   " + "R:  " + '{:>8}'.format('{:0.4f}'.format((alutil.mr_ref(planet_masses[i]/alc.neptune_mass)/alc.AU)))
                        + "")
        if(static_args['tcl']):
            initial_planet_string += "   " + "Q_eff:        " + '{:>9}'.format('{:0.2e}'.format(1/(2*2*np.pi/orbital_periods[i]*static_args['tau_planets'][i]))) + "\n"
            initial_planet_string += ("   " + "k2: " + '{:>8}'.format('{:0.4f}'.format(static_args['k2_planets'][i]))
                                    + "   " + "tau:" + '{:>6}'.format('{:0.2e}'.format(static_args['tau_planets'][i]))
                                    + " " + "C:  " + '{:>6}'.format('{:0.4f}'.format(static_args['c_planets'][i])) + "\n")
            initial_planet_string += ("   " + "Omega: [" + '{:>8}'.format('{:0.2f}'.format(static_args['spin_period_planets'][i])) 
                                                                         + '{:>8}'.format('{:0.2f}'.format(static_args['obliquity_planets'][i]))
                                                                         + '{:>8}'.format('{:0.2f}'.format(static_args['phase_planets'][i])) + "]\n")
        initial_planet_string += "\n"
    
    current_indices = np.full(num_planets+num_asteroids+1,np.nan) ## 0 index is the star; should not be referenced
    for i in range(min(num_planets,len(ps)-1)):
        if(ps[i+1].m > limiting_mass):
            j = int(ps[i+1].hash.value)
            current_indices[j] = i  ## Set up mapping for planet current parameters

    ## Current Parameters
    current_planet_string = ("Planet Current Parameters \n")
    for i in range(num_planets):
        j = (current_indices[i+1])
        if (not np.isnan(j)):
            j = int(j)
            current_planet_string = current_planet_string + ("Planet "+str(i+1)+":" + "\n"
                        + "   " + "a:  " + '{:>8}'.format('{:0.4f}'.format(ps[j+1].a))
                        + "   " + "e:  " + '{:>6}'.format('{:0.4f}'.format(ps[j+1].e))
                        + "   " + "i:  " + '{:>6}'.format('{:0.2f}'.format(ps[j+1].inc*180/np.pi)) + "\n"
                        + "   " + "P:  " + '{:>8}'.format('{:0.4f}'.format((ps[j+1].P)))
                        + "   " + "tau_a/tau_e:  " + '{:>9}'.format('{:0.4f}'.format(ps[j+1].params["tau_a"]/ps[j+1].params["tau_e"])) + "\n"
                        + "   " + "M:  " + '{:>8}'.format('{:0.4f}'.format((ps[j+1].m/alc.earth_mass)))
                        + "   " + "tau_e/T1:     " + '{:>9}'.format('{:0.4f}'.format(ps[j+1].params["tau_e"]/stage_times[0])) + "\n"
                        + "   " + "R:  " + '{:>8}'.format('{:0.4f}'.format((ps[j+1].r/alc.AU))))
            if(static_args['tcl']):
                hvec = ps[j+1].hvec
                rot_axis = ps[j+1].params["Omega"]
    
                rot_to_plane_of_planet_orbit = rebound.Rotation.to_new_axes(newz=hvec)
                rot_to_plane_of_star_equator = rebound.Rotation.to_new_axes(newz=ps[0].params["Omega"])
    
                Omega_planet_orbit = rot_to_plane_of_planet_orbit * rot_axis
                _, planetary_obliquity, _ = rebound.xyz_to_spherical(Omega_planet_orbit)
                hvecs_star_equator = rot_to_plane_of_star_equator * hvec
                _, stellar_obliquity, _ = rebound.xyz_to_spherical(hvecs_star_equator)
                
                current_planet_string += "   " + "Q_eff:        " + '{:>9}'.format('{:0.2e}'.format(1/(2*ps[i+1].n*ps[i+1].params['tau']))) + "\n"
                current_planet_string += ("   " + "k2: " + '{:>8}'.format('{:0.4f}'.format(ps[i+1].params['k2']))
                                               + "   " + "tau:" + '{:>6}'.format('{:0.2e}'.format(ps[i+1].params['tau']))
                                               + " " + "C:  " + '{:>6}'.format('{:0.4f}'.format(static_args['c_planets'][i])) + "\n")
                current_planet_string += ("   " + "Omega: [" + '{:>8}'.format('{:0.2f}'.format(2*np.pi*365.25/rebound.xyz_to_spherical(ps[i+1].params['Omega'])[0])) 
                                                             + '{:>8}'.format('{:0.2f}'.format(np.degrees(rebound.xyz_to_spherical(ps[i+1].params['Omega'])[1])))
                                                             + '{:>8}'.format('{:0.2f}'.format(np.degrees(rebound.xyz_to_spherical(ps[i+1].params['Omega'])[2]))) + "]\n")
                current_planet_string += ("   " + "sObliq: " + '{:>8}'.format('{:0.4f}'.format(stellar_obliquity))
                                        + "   " + "pObliq: " + '{:>8}'.format('{:0.4f}'.format(planetary_obliquity)))
            current_planet_string += "\n"

    period_table = ("Final Period Ratios Table" + "\n" +
                    "Num/Den ")
    for i in range(min(num_planets,len(ps)-1)):
        if(ps[i+1].m > alc.earth_mass):
            period_table = period_table+("      "+"P"+str(ps[i+1].hash.value))
    period_table = period_table + "\n"
    l = 0
    for i in range(min(num_planets,len(ps)-1)):
        k = 0
        if(ps[i+1].m > alc.earth_mass):
            period_table = period_table +("P"+str(ps[i+1].hash.value)+"      ")
            for j in range(i+1):
                if (ps[j+1].m > alc.earth_mass):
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

    fontsize=10
    if(static_args['tcl']):
        fontsize=8

    ax3.text(0,1,period_table + "\n" + parameter_string,family="monospace",va="top",fontsize=fontsize)
    ax3.set_axis_off()

    ax1.text(0,1,initial_planet_string,family="monospace",va="top",fontsize=fontsize)
    ax1.set_axis_off()

    ax2.text(0,1,current_planet_string,family="monospace",va="top",fontsize=fontsize)
    ax2.set_axis_off()

def two_body_res_plot(ax,outputs,static_args,cmap=cc.m_bkr,rot_constant=180,offset_time=0,log=True,plot=False):
    num_planets = static_args['num_planets']
    resonant_int = static_args['resonant_int']
    resonant_order = static_args['resonant_order']

    output_ti = outputs['ti']
    output_ls = outputs['ls']
    output_ws = outputs['ws'] ## pomega!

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
        ## See Eqn. 8.8 of Solar System Dynamics
        twobodyresonance = ((p_vals[i]+q_vals[i])*output_ls[:,i+1]
                              - p_vals[i]*output_ls[:,i] 
                              - q_vals[i]*output_ws[:,i]) * 180/np.pi
        twobodyresonance = (twobodyresonance + rot_constant ) % 360

        ax.scatter(output_ti-output_ti[0]-offset_time,twobodyresonance,
                       color=colors_2br[i],label=labels_2br[i],marker='+')
        if(plot):
            ax.plot(output_ti-output_ti[0]-offset_time,twobodyresonance,
                                   color=colors_2br[i],label=labels_2br[i])
        if(log):
            ax.set_xscale('log')
        else:
            ax.set_xscale('linear')
        ax.set_ylim(0,360)
        ax.set_ylabel("Two-Body Resonant Angle (+"+str(rot_constant)+" deg.)")
        ax.legend(loc=1)

    ax.set_xlabel("yr")

def three_body_res_plot(ax,outputs,static_args,cmap=cc.m_bkr,offset_time=0,log=True,plot=False):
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

        ax.scatter(output_ti-output_ti[0]-offset_time,threebodyresonance,
                       color=colors_3br[i],label=labels_3br[i],marker='+')
        if(plot):
            ax.plot(output_ti-output_ti[0]-offset_time,threebodyresonance,
                                    color=colors_3br[i])
        if(log):
            ax.set_xscale('log')
        else:
            ax.set_xscale('linear')
        ax.set_ylim(0,360)
        ax.set_ylabel("Three-Body Resonant Angle")
        ax.legend(loc=1)

    ax.set_xlabel("yr")

def energy_plot(ax,outputs,static_args,cmap=cc.m_cyclic_ymcgy_60_90_c67,offset_time=0):
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_Es = outputs['Es']

    ax.set_xlabel("yr")

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    labels = []
    for i in range(num_planets):
        labels.append("P"+str(i+1))

    for i in range(num_planets):
        ax.semilogx(output_ti,output_Es-offset_time,color=colors[i],label=labels[i])
    ax.legend(loc=3)

def period_ratio_plot(ax,outputs,static_args,planet_index_i=0,planet_index_j=1,offset_time=0):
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

    ax.plot(output_ti-offset_time,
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

def mutual_hill_radius_plot(ax,outputs,static_args,planet_index_i=0,planet_index_j=1,offset_time=0):
    num_planets = static_args['num_planets']
    output_ti = outputs['ti']
    output_as = outputs['as']
    output_ms = outputs['ms']

    min_time = 0
    min_time = np.nanmin(output_ti)
    max_time = np.nanmax(output_ti)

    pair_mhr, _ = alutil.MHR(output_as[:,planet_index_i],output_as[:,planet_index_j],
                          output_ms[:,planet_index_i],output_ms[:,planet_index_j],
                          static_args['stellar_mass'])

    ax.semilogx(output_ti-offset_time,pair_mhr,color='k') ## Testing as a func. of internal semimajor axis /output_as[:,i]

    ax.set_xlabel("Planet "+str(planet_index_j+1)+"-Planet "+str(planet_index_i+1)+" mutual hill radius")
    ax.set_xlim(min_time,max_time)

def AMD_plot(ax,outputs,static_args,cmap=cc.m_CET_C1,norm_index=0,offset_time=0,legend=True):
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

    labels_amd = []
    for i in range(num_planets):
        labels_amd.append("P"+str(i+1))

    ## Revisit the normalization on this later.
    AMD_array = np.zeros((output_as).shape)
    for i in range(num_planets):
        #print(planet_masses[i],stellar_mass)
        AMD = alutil.AMD_2011(output_as[:,i],output_es[:,i],output_is[:,i],output_ms[:,i],stellar_mass)
        AMD_array[:,i] = AMD
    AMD_total = np.nansum(AMD_array,axis=1)
    AMD_mean_total = (AMD_total[norm_index])
    ax.loglog(output_ti-output_ti[0]-offset_time,AMD_total/AMD_mean_total,color='k',label="AMD")
    for i in range(num_planets):
        ax.plot(output_ti-output_ti[0]-offset_time,AMD_array[:,i]/AMD_mean_total,color=colors_amd[i],label=labels_amd[i])
    if(legend):
        ax.legend(loc=3)

def draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=1,c='k',zorder=1):
    E = np.linspace(-np.pi,np.pi,N)
    f = alutil.f_from_E(e,E) ## Eq. 2.46 of Murray and Dermott
    r = alutil.r_from_E(a,e,E) ## Eq. 2.42 of Murray and Dermott

    ## Eq. 2.122 of Murray and Dermott
    ellipse_X, ellipse_Y, ellipse_Z = alutil.orbit_xyz(f,r,Omega,omega,I)

    ax.plot(ellipse_X,ellipse_Y,linewidth=linewidth,c=c,zorder=zorder)

    return ellipse_X, ellipse_Y, ellipse_Z

def draw_inclined_ellipses(ax,ax_upper,ax_right,a,e,I,Omega,omega,N,linewidth=1,c='k',right=True,upper=True):
    ellipse_X, ellipse_Y, ellipse_Z = draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=linewidth,c=c)
    if(upper):
        ax_upper.plot(ellipse_X,ellipse_Z,linewidth=linewidth,c=c)
    if(right):
        ax_right.plot(ellipse_Z,ellipse_Y,linewidth=linewidth,c=c)

### Generate ellipse plots
### Idea is based off of rebound's OrbitPlot. Implementation is my own, but the same underlying equations (2.41, 2.46, 2.122 of Murray and Dermott) are used [see also tools.c of the Rebound distribution]. 
def ellipse_plot(ax,outputs,static_args,index=0,N=41,colors=[],detail=False,fig=None,boundary=20,right=True,upper=True,ast=True,alpha_ast=1):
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
        if(right and upper):
            gs = ax.get_subplotspec()
            axi = gs.subgridspec(4, 4)
            ax.set_axis_off()
            ax_main = fig.add_subplot(axi[1:,:-1])
            ax_upper = fig.add_subplot(axi[0,:-1],sharex=ax_main)
            ax_right = fig.add_subplot(axi[1:,-1],sharey=ax_main)
        elif(upper):
            gs = ax.get_subplotspec()
            axi = gs.subgridspec(4, 4)
            ax.set_axis_off()
            ax_main = fig.add_subplot(axi[1:,:])
            ax_upper = ax_main.inset_axes([0, 1.05, 1, 0.25], sharex=ax)
            ax_right=None
        elif(right):
            print("Oops, not yet implemented!")
        else:
            print("For simplicity, simply pass 'detail=False' instead of 'upper=False', 'right=False'")
            gs = ax.get_subplotspec()
            axi = gs.subgridspec(4, 4)
            ax.set_axis_off()
            ax_main = fig.add_subplot(axi[:,:])
            ax_upper = None
            ax_right = None

    lw_plan = 1
    #print(colors)
    if(len(colors) == 0):
        colors = ['k' for i in range(num_planets)]
    else:
        lw_plan = lw_plan*2

    for i in range(num_planets):
        a = output_as[index,i]
        e = output_es[index,i]
        I = output_is[index,i]

        Omega = output_Os[index,i]
        if(np.cos(I) > 0): ## See also rebound documentation at https://github.com/hannorein/rebound/blob/main/rebound/particle.py
            omega = output_ws[index,i] - Omega
        else:
            omega = Omega - output_ws[index,i]

        if(detail):
            draw_inclined_ellipses(ax_main,ax_upper,ax_right,a,e,I,Omega,omega,N,linewidth=lw_plan,c=colors[i],right=right,upper=upper)
        else:
            draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=lw_plan,c=colors[i],zorder=1)

    if(ast):
        for i in range(num_asteroids):
            Omega = output_Os[index,i+num_planets]
            a = output_as[index,i+num_planets]
            e = output_es[index,i+num_planets]
            I = output_is[index,i+num_planets]
            if(np.cos(I) > 0):
                omega = output_ws[index,i] - Omega
            else:
                omega = Omega - output_ws[index,i]

            if(detail):
                draw_inclined_ellipses(ax_main,ax_upper,ax_right,a,e,I,Omega,omega,N,linewidth=0.2,c='k',right=right,upper=upper)
            else:
                draw_single_ellipse(ax,a,e,I,Omega,omega,N,linewidth=0.2,c=('k',alpha_ast),zorder=0)
        
    if(detail):
        ax_main.scatter(0,0,marker='*',c='k')
        if(upper):
            ax_upper.scatter(0,0,marker='*',c='k')
        if(right):
            ax_right.scatter(0,0,marker='*',c='k')

        ax_main.set_ylim(-1*boundary,boundary)
        ax_main.set_xlim(-1*boundary,boundary)
        ax_main.set_aspect('equal')

        if(upper):
            ax_upper.set_ylim(-1/4*boundary,1/4*boundary)
            ax_upper.set_xlim(-1*boundary,boundary)
            ax_upper.set_aspect('equal')

        if(right):
            ax_right.set_ylim(-1*boundary,boundary)
            ax_right.set_xlim(-1/4*boundary,1/4*boundary)
            ax_right.set_aspect('equal')

        return ax_main, ax_upper, ax_right

    else:
        ax.scatter(0,0,marker='*',c='k')

        ax.set_ylim(-1*boundary,boundary)
        ax.set_xlim(-1*boundary,boundary)
        ax.set_aspect('equal')

        return ax

def simple_destabilization_plot(ax,stats_ar,key,yrs_to_planetesimals = 44000000,c='k',label="",constant=0):
    dts = []
    for stats in stats_ar:
        destabilization_time = stats[key]
        dts.append(destabilization_time)
    dts = np.array(dts)
    ax.scatter(dts-yrs_to_planetesimals,np.ones(len(dts))*constant,c=c,marker='+',label=label)
    ax.set_xscale('log')
    ax.set_xlabel('Destabilization Time (yrs after planetesimals added)')
    return dts

def simple_a_crossing_plot(ax,stats_ar,key,yrs_to_planetesimals = 44000000,c='k',label="",constant=0):
    dts = []
    for stats in stats_ar:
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

def complex_a_crossing_plot(ax,stats,outputs,yrs_to_planetesimals = 44000000,c='k'):
    static_args = stats['static_args']

    dtimes = np.ones(2)*stats['delta_destabilization_time']-yrs_to_planetesimals

    atimes_01 = np.ones(2)*stats['a_01_time']-yrs_to_planetesimals
    atimes_03 = np.ones(2)*stats['a_03_time']-yrs_to_planetesimals
    atimes_05 = np.ones(2)*stats['a_05_time']-yrs_to_planetesimals

    ax.plot(atimes_01,[0.1,100],c=('b',0.7),linestyle=":")
    ax.plot(atimes_03,[0.1,100],c=('b',0.7),linestyle=":")
    ax.plot(atimes_05,[0.1,100],c=('b',0.7),linestyle=":")
    ax.plot([0,1e8],[0.1,0.1],c=('r',0.7),linestyle=":")
    ax.plot([0,1e8],[0.3,0.3],c=('r',0.7),linestyle=":")
    ax.plot([0,1e8],[0.5,0.5],c=('r',0.7),linestyle=":")

    ax.plot(dtimes,[0.1,100],c=('k',0.7),linestyle=":")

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
                    logx=False,logy=False,N=20,label="",scalefactor=1,modulus=np.inf,apply_modulus=True):
    data_for_hist = np.array(data_for_hist)*scalefactor ## Scalefactor is here to convert degrees to rad, etc.
    if(apply_modulus): data_for_hist % modulus

    ## Set up bins vs. set up log bins
    bins = []
    lower_limit = np.nanmin([np.min(data_for_hist),limits[0]])
    upper_limit = np.nanmax([np.max(data_for_hist),limits[1]])
    #print(lower_limit,upper_limit)
    if(logx):
        bins = np.logspace(np.log10(lower_limit),np.log10(upper_limit),N+1)
    else:
        bins = np.linspace(lower_limit,upper_limit,N+1)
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

def gen_overview_plot(fig,axs,stats_ar,color):
    """
    Make sure axs is of length 3
    """
    stats_histogram(axs[0],'as_final',stats_ar,keyname='',
        c=color,logx=True,logy=False,N=20,limits=[0.01,1000],
        density=True)
    stats_histogram(axs[1],'es_final',stats_ar,keyname='',
        c=color,logx=False,logy=False,N=20,limits=[0,1],
        density=True)
    stats_histogram(axs[2],'is_final',stats_ar,keyname='',
        c=color,logx=False,logy=False,N=20,limits=[0,180],
        density=True,scalefactor=180.0/np.pi)
    
    for i in range(3):
        axs[i].set_ylabel("")
        axs[i].set_xlabel("")
    axs[0].set_ylabel("# of Planets")

def generate_cdf_plot(ax,stats_ar,key,indices = [2000,3200,3400,3600,4000],colors=[('k'),('k'),('k'),('k'),('k')],archive=False,x_min=0.01,x_max=20,offset_time=5e6):
    if(not archive): times = np.nanmean(stats_ar[0]['ti'],axis=1) - offset_time ## first output ti's for the first planet from the beginning of the third stage onwards less the time it took to get there
    else: times = stats_ar[0]['ti']
    labels = ["T = "+'{:3.2e}'.format(times[i]) for i in indices]

    def f(array):
        f_out = np.min(array)
        return np.array([f_out])

    xs = np.logspace(np.log10(x_min),np.log10(x_max),1001)
    for i,index in enumerate(indices):
        ys = alstf.generate_cdf_at_index(xs,index,stats_ar,key,f=f)
        ax.loglog(xs,ys,c=colors[i],label=labels[i])
    ax.set_xlim(x_min,x_max)
    ax.set_xlabel("Innermost Approach (AU)")
    ax.set_ylabel("CDF")
    ax.set_ylim(0.01,1)
    ax.legend()

def planet_line_plot(fig,ax,as_to_plot,es_to_plot,ms_to_plot,offset=0,linecolor='darkgray',systemname="",
                     resonant=True,num_res=5,cmap=cc.m_bjy):
    
    resonant_ratios=np.array([3.0,2.0,1.667,1.5,1.333])
    resonant_labels=np.array(["3:1","2:1","5:3","3:2","4:3"])

    num_colors = num_res
    color_offset = 1/(num_colors*2)
    color_indices = np.linspace(color_offset,1-color_offset,num_colors)
    colors = cmap(color_indices)

    planet_size = np.power(ms_to_plot,2)*40/np.power(alc.neptune_mass,2)

    ax.semilogx([np.min(as_to_plot),np.max(as_to_plot)],[offset,offset],c='darkgrey',zorder=3)
    ax.scatter(as_to_plot,np.ones(len(as_to_plot))*offset,c=linecolor,s=planet_size,zorder=7,marker='.')
    #ax.scatter(as_to_plot*(1+es_to_plot),np.ones(len(as_to_plot))*offset,c=linecolor,s=planet_size,zorder=2,marker='$)$')
    #ax.scatter(as_to_plot*(1-es_to_plot),np.ones(len(as_to_plot))*offset,c=linecolor,s=planet_size,zorder=2,marker='$($')
    ax.yaxis.set_visible(False)

    ax.hlines(offset,1e-3,1e4,color=linecolor,alpha=0.1,zorder=3,linewidth=7)
    ax.text(1.2e-2,offset,systemname,weight='bold',c=linecolor,va='center')

    ## write separations between planets
    pairs = len(as_to_plot) - 1
    for i in range((pairs)):
        separation = as_to_plot[i+1]/as_to_plot[i]
        text_position = np.exp((np.log(as_to_plot[i+1]) + np.log(as_to_plot[i]))/2)
        ax.text(text_position*0.8,offset+0.03,'{:3.2f}'.format(separation),c='darkgrey')

def generate_collision_cdf_plot(ax,stats_ar,colors=[('green'),('forestgreen')],bounds=[1e5,1e8],scattering=True):
    labels = ["Planet-Planet","Scattering","Disruptions","Ejections"]

    x_min = bounds[0]
    x_max = bounds[1]

    xs = np.logspace(np.log10(x_min),np.log10(x_max),1001)

    def get_pp(events):
        times = []
        for e in events:
            if(e.collision_e == alstats.collision_event.C):
                times.append(e.time-4.4e7)
        return np.array(times)
    def get_scattering(events):
        times = []
        for e in events:
            if(e.collision_e != alstats.collision_event.C):
                times.append(e.time-4.4e7)
        return np.array(times)
    def get_disruptions(events):
        times = []
        for e in events:
            if(e.collision_e == alstats.collision_event.CS):
                times.append(e.time-4.4e7)
        return np.array(times)
    def get_ejections(events):
        times = []
        for e in events:
            if(e.collision_e == alstats.collision_event.E):
                times.append(e.time-4.4e7)
        return np.array(times)

    ##Planet-Planet
    ys = alstf.generate_cdf_from_key(xs,stats_ar,'events',f=get_pp)
    ax.loglog(xs,ys,c=colors[0],label=labels[0])

    if(scattering):
        ##Scattering
        ys = alstf.generate_cdf_from_key(xs,stats_ar,'events',f=get_scattering)
        ax.loglog(xs,ys,c=colors[1],label=labels[1])
    else:
        ##Disruptions
        ys = alstf.generate_cdf_from_key(xs,stats_ar,'events',f=get_disruptions)
        ax.loglog(xs,ys,c=colors[1],label=labels[2])

        ##Ejections
        ys = alstf.generate_cdf_from_key(xs,stats_ar,'events',f=get_ejections)
        ax.loglog(xs,ys,c=colors[2],label=labels[3])

    ax.set_xlim(x_min,x_max)
    ax.set_xlabel("Time After Planetesimals Introduced")
    ax.set_ylabel("CDF")
    ax.set_ylim(0.01,1)
    ax.legend()

def generate_proj_sep_cdf_plot(ax,stats_ar,colors=[('green'),('forestgreen')],bounds=[1e5,1e8]):
    x_min = bounds[0]
    x_max = bounds[1]

    xs = np.logspace(np.log10(x_min),np.log10(x_max),1001)

    for stats in stats_ar:
        stats['r_avg_final'] = stats['as_final']*(1+np.power(stats['es_final'],2)/2) * np.pi/4 ## Per hadden and wu 2025

        pl_surv = stats['planets_survived']
        if(pl_surv > 0):
            stats['r_avg_pl'] = stats['r_avg_final'][:pl_surv]
            stats['r_avg_min'] = np.array([np.min(stats['r_avg_pl'])])
            stats['r_avg_max'] = np.array([np.max(stats['r_avg_pl'])])
        else:
            stats['r_avg_min'] = np.array([])
            stats['r_avg_pl'] = np.array([])
            stats['r_avg_max'] = np.array([])

    ys = alstf.generate_cdf_from_key(xs,stats_ar,'r_avg_min')
    ax.loglog(xs,ys,c=colors[0],label="Innermost Planets")
    
    ys = alstf.generate_cdf_from_key(xs,stats_ar,'r_avg_pl')
    ax.loglog(xs,ys,c=colors[1],label="All Planets")

    ys = alstf.generate_cdf_from_key(xs,stats_ar,'r_avg_max')
    ax.loglog(xs,ys,c=colors[2],label="Outermost Planets")

    ax.set_xlim(x_min,x_max)
    ax.set_xlabel("Projected Separation (AU)")
    ax.set_ylabel("CDF")
    ax.set_ylim(0.01,1)
    ax.legend(loc=4)

def generate_system_side_plot_inc(ax,outputs,static_args,index,cmap=mpl.colormaps['viridis'],offset_time=5e6,tides=False):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    radius = alc.sun_radius
    if(not tides):
        ax.add_artist(mpl.patches.Ellipse((0,0),2*radius*alc.roche_limit_constant_density,4,facecolor=('goldenrod',0.2),edgecolor='goldenrod',linestyle=':',lw=1.5,zorder=0))

    ax.set_xlim(3e-3,3e3)
    ax.set_ylim(-1,1)
    ax.tick_params(left=False,labelleft=False)
    ax.set_xlabel('AU')
    ax.set_xscale('log')

    ax.add_artist(mpl.patches.Ellipse((0,0),2*radius,4,color='goldenrod',zorder=1))
    ax.text(5e-3,0.8,'{:0.2f}'.format(outputs['ms'][index,-1])+" $M_{\odot}$")
    ax.text(2.5e3,0.8,'{:0.3f}'.format((outputs['ti'][index]-offset_time)/1e6)+" Myr",ha='right')
    ax.set_ylabel(static_args['filename'])

    for i in range(num_planets):
        ms_i = np.power(outputs['ms'][index,i],2)*15/np.power(alc.neptune_mass,2)

        timeavgposnvalue = outputs['as'][index,i]*(1+np.power(outputs['es'][index,i],2)/2)
        inclined_amt = np.sign(np.cos(outputs['Os'][index,i]))*np.sin(outputs['is'][index,i])

        peri = outputs['as'][index,i] * (1-outputs['es'][index,i])
        apo = outputs['as'][index,i] * (1+outputs['es'][index,i])

        if(np.isnan(peri) or outputs['as'][index,i] < 0):
            continue
        else:
            ax.add_artist(mpl.patches.Rectangle((peri,-1),apo-peri,2,zorder=0,color=colors[i],alpha=0.2))
            ax.scatter(timeavgposnvalue,inclined_amt,
                   color=colors[i],zorder=3,s=ms_i)

    for i in range(num_asteroids):
        j = num_planets+i
        timeavgposnvalue = outputs['as'][index,j]*(1+np.power(outputs['es'][index,j],2)/2)
        inclined_amt = np.sign(np.cos(outputs['Os'][index,j]))*np.sin(outputs['is'][index,j])
        

        ax.scatter(timeavgposnvalue,
                           inclined_amt,
                           c='darkgrey',s=8,
                           zorder=2)

def generate_system_side_plot_ecc(ax,outputs,static_args,index,cmap=mpl.colormaps['viridis'],offset_time=5e6,tides=False,inclined_ws=True,cosw=True,color_ast_by_inc=False,cmap_ast=cc.m_kr):
    num_planets = static_args['num_planets']
    num_asteroids = static_args['num_asteroids']

    num_colors = num_planets
    offset = 1/(num_colors*2)
    color_indices = np.linspace(offset,1-offset,num_colors)
    colors = cmap(color_indices)

    radius = alc.sun_radius
    if(not tides):
        ax.add_artist(mpl.patches.Ellipse((0,0),2*radius*alc.roche_limit_constant_density,4,facecolor=('goldenrod',0.2),edgecolor='goldenrod',linestyle=':',lw=1.5,zorder=0))

    ax.set_xlim(3e-3,3e3)
    ax.set_ylim(-1,1)
    if(not inclined_ws):
        ax.set_ylim(0,1)
        ax.text(1.07,0.5,"e",transform=ax.transAxes)
    else:
        if(cosw):
            ax.text(1.07,0.5,"e cos w",transform=ax.transAxes)
        else:
            ax.text(1.07,0.5,"e sin w",transform=ax.transAxes)
    ax.tick_params(left=False,labelleft=False,right=True,labelright=True)
    ax.set_xlabel('AU')
    ax.set_xscale('log')

    ax.add_artist(mpl.patches.Ellipse((0,0),2*radius,4,color='goldenrod',zorder=1))
    ax.text(0.05,0.95,'{:0.2f}'.format(outputs['ms'][index,-1])+" $M_{\odot}$",ha='left',va="top",transform=ax.transAxes)
    ax.text(0.95,0.95,'{:0.3f}'.format((outputs['ti'][index]-offset_time)/1e6)+" Myr",ha='right',va="top",transform=ax.transAxes)
    ax.set_ylabel(static_args['filename'])

    for i in range(num_planets):
        ms_i = np.power(outputs['ms'][index,i],2)*15/np.power(alc.neptune_mass,2)

        timeavgposnvalue = outputs['as'][index,i]
        inclined_amt = (outputs['es'][index,i])
        if(inclined_ws):
            if(cosw):
                inclined_amt *= np.cos(outputs['ws'][index,i]-(outputs['Os'][index,i]))
            else:
                inclined_amt *= np.sin(outputs['ws'][index,i]-(outputs['Os'][index,i]))

        peri = outputs['as'][index,i] * (1-outputs['es'][index,i])
        apo = outputs['as'][index,i] * (1+outputs['es'][index,i])

        if(np.isnan(peri) or outputs['as'][index,i] < 0):
            continue
        else:
            planet_color = colors[i]
            if(color_ast_by_inc):
                planet_color = 'darkgrey'

            ax.add_artist(mpl.patches.Rectangle((peri,-1),apo-peri,2,zorder=0,color=planet_color,alpha=0.2))
            ax.scatter(timeavgposnvalue,inclined_amt,
                   color=planet_color,zorder=3,s=(ms_i))

    for i in range(num_asteroids):
        j = num_planets+i
        timeavgposnvalue = outputs['as'][index,j]
        inclined_amt = (outputs['es'][index,j])

        if(inclined_ws):
            if(cosw):
                inclined_amt *= np.cos(outputs['ws'][index,j]-(outputs['Os'][index,j]))
            else:
                inclined_amt *= np.sin(outputs['ws'][index,j]-(outputs['Os'][index,j]))

        asteroid_color = 'darkgrey'
        if(color_ast_by_inc):
            asteroid_color = cmap_ast(np.sin((outputs['is'][index,j])))
        ax.scatter(timeavgposnvalue,
                inclined_amt,
                c=asteroid_color,s=8,
                zorder=2)
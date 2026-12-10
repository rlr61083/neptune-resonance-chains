import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import local.archive.plot.plot as alplot
import local.archive.plot.plottingfunctions as alpf
import local.archive.stats.stats as alstats
import local.archive.stats.multiload as alml
import local.archive.sim.util as alutil
import local.archive.sim.constants as alc

def get_mean_destabilization_time(stats_ar):
    dest_ar = []
    for stats in stats_ar:
        dtime = stats['delta_destabilization_time'] - 44000000
        if(dtime < np.inf):
            dest_ar.append((dtime))
    if (len(dest_ar) == 0):
        return np.inf
    else:
        dest_ar = np.array(dest_ar)
        return np.mean(dest_ar)
    
def gen_collisions(stats_ar,ps_ar):
    solar_collisions = 0
    collisions = 0
    ejections = 0
    for i,ps in enumerate(ps_ar):
        dM = ps[0].m - 1
        neps = np.floor(dM / alc.neptune_mass)
        solar_collisions += neps
    
        stats = stats_ar[i]
        addtnl_mass = np.sum((np.floor(stats['ms_final'][:stats['planets_survived']] / alc.neptune_mass)-1))
        collisions += addtnl_mass

        survived = (stats['planets_survived'])
        ejected_here = 5 - neps - addtnl_mass - survived
        #print(neps,addtnl_mass,ejected_here,survived)
        if(ejected_here < 0):
            raise ValueError("Ejections negative, error in collision or survival detection at "+str(i))
        
        ejections += ejected_here

    return collisions, solar_collisions, ejections

## Usage: print("f50n1m: "+str(multiplicity(f50n1mstats)))
def multiplicity(stats_ar,num_pl=5,destab_req=False):
    multiplicity_ar = np.zeros(num_pl+1)
    for stats in stats_ar:
        planets_survived = stats['planets_survived']
        if(destab_req):
            if(stats['delta_destabilization_time'] == np.inf):
                continue
        multiplicity_ar[planets_survived] += 1
    return multiplicity_ar

## Scattering Events
def gen_scattering_collisions(stats_ar):
    ppcollisions = 0
    scatterings = 0
    for i, stats in enumerate(stats_ar):
        for event in stats['events']:
            if(event.collision_e == alstats.collision_event.C):
                ppcollisions += 1
            else:
                scatterings += 1
    return(ppcollisions,scatterings)

def gen_projected_collisions(stats_ar,verbose=True):
     ppcollisions = 0
     disruptions = 0
     ejections = 0
     for i, stats in enumerate(stats_ar):
          for event in stats['events']:
               if(event.collision_e == alstats.collision_event.C):
                    ppcollisions += 1
               elif(event.collision_e == alstats.collision_event.CS):
                    disruptions += 1
               else:
                    ejections += 1

     if(verbose):
          print("p-p Collisions: "+str(ppcollisions))
          print("Disruptions:    "+str(disruptions))
          print("Ejections:      "+str(ejections))

     return(ppcollisions,disruptions,ejections)

def append_to_list(list,appended_list):
    for i in appended_list:
        list.append(i)
    return list

def gen_stats_plots(filename_base,stats_ar,stats_ar2):
    if(len(stats_ar) >= 1):
        ## Simple Destabilization Plot
        fig, ax = plt.subplots(1)
        alpf.simple_destabilization_plot(ax,stats_ar,'delta_destabilization_time')
        alplot.save_plot("stats/"+filename_base+"/")

        for stats in stats_ar:
            fig, ax = plt.subplots(1)
            alpf.complex_destabilization_plot(ax,stats)
            alplot.save_plot("stats/"+filename_base+"/",filetype="ComplexDesPlot")

            fig, ax = plt.subplots(1)
            alpf.complex_a_crossing_plot(ax,stats)
            alplot.save_plot("stats/"+filename_base+"/",filetype="ComplexAcrPlot")

        ## Simple a-distribution Plot
        fig, ax = plt.subplots(1)
        alpf.stats_histogram_compare(ax,'as_final',stats_ar2,stats_ar,keyname="Semimajor Axis (AU)",
                                    cs=[('crimson',0.7),('steelblue',0.7)],
                                    logx=True,logy=False,N=20,
                                    limits=[0.01,1000],density=True,
                                    labels=["0 Myr","100 Myr"])
        plt.legend()
        alplot.save_plot("stats/"+filename_base+"/")

        ## Simple a-distribution Plot
        fig, ax = plt.subplots(1)
        alpf.stats_histogram_compare(ax,'as_final',stats_ar2,stats_ar,keyname="Semimajor Axis (AU)",
                                    cs=[('crimson',0.7),('steelblue',0.7)],
                                    logx=True,logy=False,N=20,
                                    limits=[0.01,1000],density=False,
                                    labels=["0 Myr","100 Myr"])
        plt.legend()
        alplot.save_plot("stats/"+filename_base+"/")

        ## Simple e-distribution Plot
        fig, ax = plt.subplots(1)
        alpf.stats_histogram_compare(ax,'es_final',stats_ar2,stats_ar,keyname="Eccentricity",
                                    cs=[('crimson',0.7),('steelblue',0.7)],
                                    logx=True,logy=False,N=15,
                                    limits=[0.001,1],density=False,
                                    labels=["0 Myr","100 Myr"])
        plt.legend()
        alplot.save_plot("stats/"+filename_base+"/")

        ## Simple i-distribution Plot
        fig, ax = plt.subplots(1)
        alpf.stats_histogram_compare(ax,'is_final',stats_ar2,stats_ar,keyname="Inclination (degrees)",
                                    cs=[('crimson',0.7),('steelblue',0.7)],
                                    logx=True,logy=False,N=18,
                                    limits=[0.018,180],density=False,
                                    labels=["0 Myr","100 Myr"],scalefactor=180.0/np.pi)
        plt.legend()
        alplot.save_plot("stats/"+filename_base+"/")

        ## Simple w-distribution Plot
        fig, ax = plt.subplots(1)
        alpf.stats_histogram_compare(ax,'ws_final',stats_ar2,stats_ar,keyname="Longitude of Pericenter (degrees)",
                                    cs=[('crimson',0.7),('steelblue',0.7)],
                                    logx=False,logy=False,N=18,
                                    limits=[0,360],density=False,
                                    labels=["0 Myr","100 Myr"],scalefactor=180.0/np.pi,modulus=360)
        plt.legend()
        alplot.save_plot("stats/"+filename_base+"/")

def gen_planetesimal_stats_at_approach(stats_ar,au_min=0.1,t_max=np.inf):
    num_incs = np.zeros(len(stats_ar),dtype=np.int64)
    inclinations = [] 
    for i,stats in enumerate(stats_ar):
        outputs = stats['outputs']
        static_args = stats['static_args']

        num_planets = static_args['num_planets']
        num_asteroids = static_args['num_asteroids']
        output_ti = outputs['ti']
        output_as = outputs['as']
        output_es = outputs['es']
        output_is = outputs['is']

        ti = output_ti[:,num_planets:]
        ai = output_as[:,num_planets:]
        ei = output_es[:,num_planets:]
        ii = output_is[:,num_planets:]

        peri = alutil.perihelion(ai,ei)

        inclination = np.full(num_asteroids,np.nan)

        for j in range(num_asteroids):
            a_min = au_min ## AU
            for k, a in enumerate(peri.T[j]):
                if a < a_min and ti.T[j][k] < t_max:
                    inclination[j] = ii[k][j]*180/np.pi ## CONVERT TO DEGREES
        num_incs[i] = (num_asteroids-np.sum(np.isnan(inclination)))
        inclinations.append(inclination)

    inclinations = np.array(inclinations)

    return inclinations, num_incs

def retupler(tuples,t_max=np.inf):
    retuples = []
    for tupl in tuples:
        if(len(tupl) > 3):
            tupl = (tupl[0],tupl[1],tupl[2])
        stats, color, name = tupl

        inclinations, num_incs = gen_planetesimal_stats_at_approach(stats,t_max=t_max)

        num_planetesimals = 0
        if(int(name[0]) == 3):
            num_planetesimals = 15
        elif(int(name[0]) == 6):
            num_planetesimals = 30

        mean_ejected_in = np.mean(num_incs)*100/num_planetesimals
        std_ejected_in = np.std(num_incs)*100/num_planetesimals

        ## % of planetesimals ejected inwards
        print(name + " ("+str(color)+")")
        print('{:2.1f}%'.format(max(mean_ejected_in-std_ejected_in,0)),"to",
            '{:2.1f}%'.format(min(mean_ejected_in+std_ejected_in,100)))
        #print('{:2.0f}%'.format(100*(np.mean(num_incs)/15-np.std(num_incs)/15)),"to",
        #    '{:2.0f}%'.format(100*(np.mean(num_incs)/15+np.std(num_incs)/15)))

        retuples.append((stats,color,name,num_incs,inclinations))
    return retuples

def get_true_approach_incs(i,retuples):
    inclinations_one_array = np.concatenate(retuples[i][4])
    #print(retuples[i][2])
    mask = np.isnan(inclinations_one_array)
    inclinations_true = np.ma.array(inclinations_one_array,mask=mask)
    return inclinations_true

## CDF FUNCTIONS
######################
def generate_cdf_at_time(xs,time,stats_ar,key,less=True,f=lambda x: x):
    cdf_sum = np.zeros(len(xs))
    total_num = 0
    times = np.ones(len(stats_ar))*time
    for s,stats in enumerate(stats_ar):
        times[s] = times[s] + stats['delta_destabilization_time']
        index = 0
        for i,temp_time in enumerate(stats['ti']):
            if (times[s] > temp_time):
                index = i
        #print(times[s],index,stats['ti'][index])
        array = (f(stats[key][index]))
        cdf, indiv_num = generate_cdf(xs,array,less=less)
        cdf_sum += cdf*indiv_num
        total_num += indiv_num
    return cdf_sum/total_num

def generate_cdf_at_index(xs,index,stats_ar,key,less=True,f=lambda x: x):
    cdf_sum = np.zeros(len(xs))
    total_num = 0
    for stats in stats_ar:
        array = (f(stats[key][index]))
        cdf, indiv_num = generate_cdf(xs,array,less=less)
        cdf_sum += cdf*indiv_num
        total_num += indiv_num
    return cdf_sum/total_num

## Takes a 1-D np.array as argument in array
def generate_cdf(xs,array,less=True):
    total_num = len(array)
    ys = []
    for x in xs:
        y = 0
        if(less):
            if(total_num != 0):
                y = np.sum(array <= x)/total_num
        else:
            if(total_num != 0):
                y = np.sum(array >= x)/total_num
        ys.append(y)
    return np.array(ys), total_num

def generate_cdf_from_key(xs,stats_ar,key,less=True,f=lambda x: x):
    cdf_sum = np.zeros(len(xs))
    total_num = 0
    for stats in stats_ar:
        array = (f(stats[key]))
        cdf, indiv_num = generate_cdf(xs,array,less=less)
        cdf_sum += cdf*indiv_num
        total_num += indiv_num
    return cdf_sum/total_num
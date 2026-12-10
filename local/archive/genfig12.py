# %%
import rebound as rebound

import reboundx
import local.archive.sim.sim as alsimti
import matplotlib.pyplot as plt
import local.archive.plot.plottingfunctions as lpf
import local.archive.sim.constants as alc
import numpy as np
import local.archive.stats.multiload as alml
import matplotlib as mpl
import colorcet as cc

import time as time
import matplotlib as mpl

import local.archive.plot.plot as alplot
# %%

#plt.rcParams["font.family"] = "serif"

#import os as os
#relpath = "../../rlorusso/mar2/saves/fivebody/6n2m4a/s6"
#print(os.path.exists(relpath))
#print(os.path.abspath(relpath))

## OPTIONS: 9,15,18,20,28
numberstring = "018"
locstring = "6n2m4a"
folderstring="fivebody/"+locstring+"/"
folder = "data"

verbose=True

### Select Simulation
sim, extras, outputs, static_args, control, collisions = alsimti.load_sim(numberstring+"N"+locstring,
                                                                          folder+"/saves/"+folderstring)
starttime=time.time()
for key in list(outputs.keys()):
    if(key != 'index'):
        outputs[key] = outputs[key][:outputs['index']]
endtime=time.time()
if(verbose):
    print("Trim Time: "+'{:0.3f}'.format(endtime-starttime)+" s")

def interpolate_outputs(outputs,xs):
    outputs_interp = {}
    keys = list(outputs.keys())
    keys.remove('ti')
    keys.remove('Es')
    keys.remove('index')

    for key in keys:
        particles = outputs[key].shape[1]
        interpolated_output = np.zeros((len(xs),particles))
        for particle in range((particles)):
            new_particle_out = np.interp(xs,outputs['ti'],outputs[key][:,particle])
            interpolated_output[:,particle] = new_particle_out
        outputs_interp[key] = interpolated_output
    outputs_interp['ti'] = xs
        
    return outputs_interp

interpolator = np.concatenate((np.linspace(0,5.001e6,5002),
                               np.linspace(0.005001e9,0.505e9,5001),
                               np.linspace(0.505e9,3.107e9,1000)),axis=0)

outputs_interp = interpolate_outputs(outputs,interpolator)
print(len(outputs_interp['ti']))
print(outputs_interp['as'])

print(len(outputs['ti']))

### Color Setup
cmap = mpl.colormaps['viridis']
#cmap = cc.m_kbc_r
num_colors = 5
offset = 1/(num_colors*2)
color_indices = np.linspace(offset,1-offset,num_colors)
colors = cmap(color_indices)

### Selected Ellipse Indices
indices = [0,1500,3000,3250,9000]

### Bounding Stage Indices
stage_indices = [0,1000,2000,3150,3437,10609]

### Title Indices
title_indices = ["Resonant Capture", "Disk Dissipation", "Planetesimal-Driven \n Scattering", "Instability following \n Close Encounter", "Long-Term Evolution"]

print("cats")  ## this is a message

print(outputs['as'][2000][:5])

# %%
fig, axs = plt.subplots(1,2,dpi=600)

lpf.two_body_res_plot(axs[0],outputs,static_args)
lpf.three_body_res_plot(axs[1],outputs,static_args)

for ax in axs:
    ax.set_xscale('linear')
    ax.set_xlim(4.9e6,5.1e6)
    #ax.set_ylim(160,200)
    ax.set_ylim(0,360)

    #ax.plot([4e6,4e6],[0,360],c='k',linestyle=":",linewidth=1)
    #ax.text(4.05e6,162,"disk dissipation begins",rotation=90)

    ax.yaxis.set_major_locator(mpl.ticker.MultipleLocator(5.0))
    ax.yaxis.set_minor_locator(mpl.ticker.MultipleLocator(1.0))

    ax.grid()
    

fig.tight_layout()

plt.show()
alplot.save_plot(fig,"fig_final"+"/",filetype="fig00"+"_",svg=False,dpi=300)

# %%
### Selected Ellipse Indices
indices = [0,4500,5040,5160,8000]

### Bounding Stage Indices
stage_indices = [0,4000,5000,5053,6000,8005]

### Main Plot
offset_time = 5e6

fig, axs = plt.subplots(1,5,sharey=True)
for i, ax in enumerate(axs):
    gs = ax.get_subplotspec()
    axi = gs.subgridspec(9, 1)
    ax.set_axis_off()

    ax.set_title(title_indices[i])

    ax_ellipse = fig.add_subplot(axi[4:])
    ax_line = fig.add_subplot(axi[0:4])

    ax_main, ax_upper,_ = lpf.ellipse_plot(ax_ellipse,outputs_interp,static_args,index=indices[i],N=401,colors=colors,detail=True,fig=fig,boundary=20,right=False)
    lpf.semimajor_plot(ax_line,outputs_interp,static_args,cmap=mpl.colormaps['viridis'],offset_time=offset_time,lower_bound = 1e-1,upper_bound = 1e2, plot_ast=True)

    ax_upper.xaxis.set_tick_params(labelbottom=False)
    
    for j in [ax_main,ax_upper]:
        j.xaxis.set_tick_params(labelbottom=False,bottom=False)
        j.yaxis.set_tick_params(labelleft=False,left=False)
        j.spines['top'].set_visible(False)
        j.spines['bottom'].set_visible(False)
        j.spines['left'].set_visible(False)
        j.spines['right'].set_visible(False)

    #ax_main.set_axis_off()
    #ax_upper.set_axis_off()

    #ax_main.set_xlabel("AU")
    #ax_main.set_ylabel("AU")
    #ax_upper.set_ylabel("AU")

    if(i == 0):
        ax_upper.set_ylabel("Side View")
        ax_main.set_ylabel("Top View")

    if(i == 1):
        ax_line.xaxis.set_tick_params(labelbottom=False)
    if(i != 0):
        ax_line.yaxis.set_tick_params(labelleft=False)
        ax_line.set_ylabel("")
    else:
        ax_line.set_ylabel("a(1-e), a, a(1+e) (AU)")
    ax_line.set_xscale('linear')
    ax_line.set_xlim(outputs_interp['ti'][stage_indices[i]]-offset_time,outputs_interp['ti'][stage_indices[i+1]]-offset_time)

    if(i == 1 or i == 1 or i == 2):
        ax_line.xaxis.set_major_locator(mpl.ticker.MultipleLocator(1e6))
        #ax_line.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(1e5))

    if(i == 4):
    #    ax_main.text(6,0,"+1 eccentric \n  wide-orbiting \n  planet")
        ax_line.set_ylabel("continues stably for 2.7 Gyr")
        ax_line.yaxis.set_label_position('right')

    ax_line.set_ylim(1e-1,1e3)

fig.subplots_adjust(hspace=1)
fig.subplots_adjust(wspace=0)

fig.set_size_inches(13,7)

plt.show()
alplot.save_plot(fig,"fig_final"+"/",filetype="fig01"+"_",svg=False,dpi=300)
plt.close(fig) 

# %%
### Figure 3 Revised
offset_time=5e6

fig, ax = plt.subplots(1,1)
gs = ax.get_subplotspec()
axi = gs.subgridspec(1, 5)
ax.set_axis_off()

ax_disk = fig.add_subplot(axi[0:2])
ax_amd = fig.add_subplot(axi[2:5],sharey=ax_disk)

lpf.AMD_plot(ax_disk,outputs,static_args,legend=False)
lpf.AMD_plot(ax_amd,outputs,static_args,offset_time=offset_time,legend=False)

num_planets = static_args['num_planets']
output_ti = outputs_interp['ti']
output_es = outputs_interp['es']
output_is = outputs_interp['is']

labels = ["P1","P2","P3","P4","P5"]

ax_disk.set_xscale('log')
ax_amd.set_xscale('log')

x_mind = outputs_interp['ti'][stage_indices[0]]
x_maxd = outputs_interp['ti'][stage_indices[2]]

x_min = max(outputs_interp['ti'][stage_indices[2]]-offset_time,4e4)
x_max = 3e9

x_instab = outputs_interp['ti'][stage_indices[3]-3]-offset_time

ax_disk.set_title("Disk Phase")

ax_disk.set_ylabel("AMD")
ax_disk.set_xlim(x_mind,x_maxd)   
ax_disk.set_xlabel("time since beginning of simulation (yr)")
ax_disk.set_ylim(1e-3,4e4)  

ax_amd.set_title("Planetesimal Phase")

print(x_mind,x_maxd)

#ax_amd.set_ylabel("AMD")
ax_amd.set_xlim(x_min,x_max)
ax_amd.set_xlabel("time since introduction of planetesimals (yr)")   
ax_amd.set_ylim(1e-3,5e4)  

ax_amd.yaxis.set_tick_params(labelleft=False)
ax_amd.set_ylabel("")

ts = np.logspace(5.0,6.6,100)
ts_2 = np.logspace(7.7,9,100)
ax_amd.plot(ts,np.sqrt(ts)*3e-2,c='r',linestyle="--",linewidth=2,alpha=0.8)
#ax_amd.plot(ts_2,(ts_2/ts_2)*4e3,c='g',linestyle="--",linewidth=2,alpha=0.8)
ax_amd.plot([x_instab,x_instab],[4e-3,4e3],c='b',linestyle=":",linewidth=2,alpha=0.8)
ax_amd.text(np.mean(ts),5e1,'$t^{1/2}$',c='r')
ax_amd.text(1e5,5e1,'diffusive growth',c='r',family='serif')
ax_amd.text(x_instab,2e-3,'destabilization',c='b',family='serif',ha='center')
#ax_amd.text(1.4e8,2e1,' approximate \n equipartition \n between planets',c='g',family='serif',ha='center')

ax_amd.annotate("ejection",(1.885e8,1.5e4),(3e8,2e4),arrowprops=dict(arrowstyle="->"), c='k',family='serif')
ax_amd.annotate("disruption",(2.4e7,9e3),(1e7,2e4),arrowprops=dict(arrowstyle="->"), c='k',family='serif')
ax_amd.annotate("collision",(5e6,5e3),(2e6,1.7e4),arrowprops=dict(arrowstyle="->"), c='k',family='serif')

ax_disk.text(1e5,2e4,'jumps at resonant capture',c='k',family='serif',ha='center')
ax_disk.annotate("1st capture",(1e5,3.5e0),(1e4,1e1), arrowprops=dict(arrowstyle="->"), c='k',family='serif')
ax_disk.annotate("2nd capture",(2.3e5,6.5e0),(4e4,2e1), arrowprops=dict(arrowstyle="->"), c='k',family='serif')
ax_disk.annotate("3rd capture",(4.5e5,1.2e1),(8e4,1e2), arrowprops=dict(arrowstyle="->"), c='k',family='serif')
ax_disk.annotate("4th capture",(8e5,1.5e1),(4e5,6e1), arrowprops=dict(arrowstyle="->"), c='k',family='serif')
fig.subplots_adjust(hspace=1.5)
fig.subplots_adjust(wspace=0.1)

fig.set_size_inches(13,6)

ax_amd.legend(loc=4)

#plt.show()

alplot.save_plot(fig,"fig_final"+"/",filetype="fig02"+"_",svg=False,dpi=300)
plt.close(fig) 

# %%

def get_stability_time(outputs,static_args,verbose=False):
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
        frac_diff = np.abs(ai[j_index,:]-ai[-1,:])/ai[-1,:]

        if (np.any(frac_diff > 1e-3) or np.any(peri[j_index]<0.1)):
            if verbose: print("oops at t="+str(current_time))
            stable=False

    stability_time = ti[-1] - current_time

    return stability_time

print(get_stability_time(outputs,static_args))
# %%

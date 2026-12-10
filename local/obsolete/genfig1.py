# %%
import rebound as rebound

import reboundx
import local.archive.sim.sim as alsim
import matplotlib.pyplot as plt
import local.archive.plot.plottingfunctions as lpf
import local.archive.sim.constants as alc
import numpy as np
import local.archive.stats.multiload as alml
import matplotlib as mpl
import colorcet as cc

import time as time
import matplotlib as mpl

# %%

#import os as os
#relpath = "../../rlorusso/mar2/saves/fivebody/6n2m4a/s6"
#print(os.path.exists(relpath))
#print(os.path.abspath(relpath))

### Select Simulation
_, _, _, outputs, static_args = alml.load_multi_sim("data/obsolete/6n2m4a/",["023N6n2m4a"],
                                                                 numberstring="",load_old=False,
                                                                 history=True,folder_strings=['s1','s2','s3','s4','s5'],verbose=True)

outputs = outputs[0]
static_args = static_args[0]

print(len(outputs['ti']))

### Color Setup
cmap = mpl.colormaps['viridis']
#cmap = cc.m_kbc_r
num_colors = 5
offset = 1/(num_colors*2)
color_indices = np.linspace(offset,1-offset,num_colors)
colors = cmap(color_indices)

### Selected Ellipse Indices
indices = [0,1500,3000,3100,13000]

### Bounding Stage Indices
stage_indices = [0,1000,2000,3047,3165,13999]

### Title Indices
title_indices = ["Resonant Capture", "Disk Dissipation", "Planetesimal-Driven \n Scattering", "Instability following \n Close Encounter", "Long-Term Evolution"]

print("cats")  ## this is a message

print(outputs['as'][2000][:5])
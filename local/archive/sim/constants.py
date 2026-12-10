##### Rebound
import rebound
import reboundx

##### Mathematics
import numpy as np
import math as m
import time as time

##### Astro
import astropy as ap
import astropy.constants as apc
import astropy.units as apu

## PARAMETER CONSTANTS
neptune_masskg24 = 102.44 ##Allen's Astrophysical Quantities, 4th Ed., excl. satellites 
mars_masskg24 = 0.64191   ##See above
solar_masskg24 = apc.M_sun.value/1e24
earth_masskg24 = apc.M_earth.value/1e24

neptune_mass = neptune_masskg24/solar_masskg24
mars_mass = mars_masskg24/solar_masskg24
earth_mass = earth_masskg24/solar_masskg24

AU = apc.R_earth.value/apc.au.value
neptune_radius = 3.883*AU
mars_radius = 0.5326*AU
sun_radius = 6.95508e8/apc.au.value

## See also Roche 1849, Rappaport et al. 2013 (doi:10.1088/2041-8205/773/1/L15)
roche_limit_constant = 2.44
roche_limit_constant_density = roche_limit_constant * np.power((solar_masskg24/np.power(sun_radius,3)/(neptune_masskg24/np.power(neptune_radius,3))),1/3)
#print(roche_limit_constant_density) ## approx 2.34 ~ 2.44

c_AUyr = apc.c.to('AU/yr').value

#print(c_AUyr)

tf = (np.power((apc.M_sun*apc.R_sun*apc.R_sun/apc.L_sun).decompose(),1/3).to('yr').value)
timescale_tau = 2*np.power(sun_radius,3)/(4*np.pi*np.pi*1.0*tf)

## SIM CONSTANTS
AU_bounding = 100000 ### Remark: this is a limit across 'diameter' of box!
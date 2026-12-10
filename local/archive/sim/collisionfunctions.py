import local.archive.sim.util as alutil
import local.archive.sim.constants as alc
import local.archive.stats.stats as alstats
import numpy as np

import rebound

### Example collision function
### COPIED FROM REBOUND DOCUMENTATION https://rebound.readthedocs.io/en/latest/collisions
def collision_print_only(sim_pointer, collision):
    sim = sim_pointer.contents           # get simulation object from pointer
    print(sim.t)                         # print time 
    print(sim.particles[collision.p1].x) # x position of particle 1
    print(sim.particles[collision.p2].x) # x position of particle 2
    return 0                             # Don't remove either particle
###

### Collision removes particle of lower mass; particles collide to make a new particle.
### Adapted from documentation at https://rebound.readthedocs.io/en/latest/ipython_examples/User_Defined_Collision_Resolve/
def merge_mass(sim_pointer, collision, collision_array=[], filename="", printfile=True, tcl=False):

    sim = sim_pointer.contents           # get simulation object from pointer
    ps = sim.particles

    ## INDICES
    ip1 = collision.p1
    ip2 = collision.p2

    ## Set index of more massive particle
    iM = ip1
    if(ps[ip1].m < ps[ip2].m):
        iM = ip2
    else:
        iM = ip1

    print("::: Collision at t="      +str(sim.t))
    print(":::  Particle 1: "        +str(int(ps[ip1].hash.value)))
    print(":::   Mass (MSol): "      +str((ps[ip1].m)))
    print(":::   Radius (AU): "      +str((ps[ip1].r)))

    #if(ip1 != 0):
    #    print(ps[ip1].a,ps[ip1].e,ps[ip1].inc,flush=True)

    print(":::  Particle 2: "        +str(int(ps[ip2].hash.value)))
    print(":::   Mass (MSol): "      +str((ps[ip2].m)))
    print(":::   Radius (AU): "      +str((ps[ip2].r)))

    #if(ip2 != 0):
    #    print(ps[ip2].a,ps[ip2].e,ps[ip2].inc,flush=True)

    ## Mathematics of merging from the cited documentation
    total_mass = ps[ip1].m + ps[ip2].m
    merged_planet = (ps[ip1]*ps[ip1].m + ps[ip2]*ps[ip2].m)/total_mass ## (from conservation of momentum)

    radius = alutil.mr_ref(total_mass/alc.neptune_mass,tcl=tcl)

    print(":::  Resultant Particle: "+str(int(ps[iM].hash.value)))
    print(":::   Mass (MSol): "      +str((total_mass)))
    print(":::   Radius (AU): "      +str((radius)))

    ip1_original_hash = ps[ip1].hash
    ip2_original_hash = ps[ip2].hash

    ps[ip1] = merged_planet
    ps[ip1].m = total_mass
    ps[ip1].r = radius
    if(iM != 0):
        ps[ip1].params["min_distance"] = ps[iM].params["min_distance"]
    ps[ip1].hash = ps[iM].hash

    #### Removing p2 causes a segfault in reboundx; 
    #### here we therefore instead change the inner particle's position, mass, radius, minimum distance tracker, 
    #### and hash to be that of the desired particle
    if(iM == ip1):
        print("Removing "+str(int(ip2_original_hash.value))+" from the simulation",flush=True)
        sim.remove(ip2)
        print("Particle "+str(int(ip2_original_hash.value))+" removed from the simulation",flush=True)
        return 2
    elif(iM == ip2):
        print("Removing "+str(int(ip1_original_hash.value))+" from the simulation",flush=True)
        sim.remove(ip2)
        print("Particle "+str(int(ip1_original_hash.value))+" removed from the simulation",flush=True)
        return 1
    else:
        print("Something went wrong during collision; neither object was primary collider",flush=True)
        raise ValueError("Something went wrong during collision; neither object was primary collider")
        return 0 
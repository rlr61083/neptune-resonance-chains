## Utility Functions
##### Mathematics
import numpy as np
import math as m
import time as time

##### Astro
import astropy as ap
import astropy.constants as apc
import astropy.units as apu

##### Local
import local.archive.sim.constants as alc

## Output various characteristics of modeled particles
def debug_particles(ps,heading,static_args):
    print(heading)
    header = "    "
    ## Print Initial Conditions
    for i in range(len(ps)):
        #if(static_args['debug_print_mass'] > ps[i].m):
        #    continue
        print("Particle "+str(i)+" [ID "+str(int(ps[i].hash.value))+"]")
        print(    header + "Mass:     " + str(ps[i].m))
        print(    header + "Radius:   " + str(ps[i].r))
        if(i != 0):
            print(header + "a:        " + str(ps[i].a))
            print(header + "e:        " + str(ps[i].e))
            print(header + "i:        " + str(np.degrees(ps[i].inc)))
            print(header + "Period:   " + str(ps[i].P))
            print(header + "TauA:     " + str(ps[i].params["tau_a"]))
            print(header + "TauE:     " + str(ps[i].params["tau_e"]))
            if(ps[i].m > 0):
                print(header + "Safronov Number:   " + str(safronov_number(ps[i].a,ps[i].r,ps[i].m,ps[0].m)))
        if(static_args['tcl']):
            print(header + "Tidal Parameters: ")
            try:
                print(header + header + "k2:       " + '{:0.8f}'.format(ps[i].params['k2']))
                print(header + header + "tau:      " + '{:3.8e}'.format(ps[i].params['tau']))
                if(i != 0):
                    print(header + header + "n:        " + '{:0.8f}'.format(ps[i].n))
                    print(header + header + "Q_eff:    " + '{:0.8f}'.format(1/(2*ps[i].n*ps[i].params['tau'])))
                else:
                    for j in range(static_args['num_planets']):
                        print(header + header + "Q_eff_"+'{:02d}'.format(j+1)+": " + '{:0.8f}'.format(1/(2*ps[j+1].n*ps[0].params['tau'])))
                print(header + header + "OmegaMag: " + str(np.linalg.norm(ps[i].params['Omega'])))
            except:
                print(header + header + "No tidal parameters")

def concatenate_outputs(*outputs):
    combined_outputs = {}
    try:
        keylist = ['ti','as','es','is','ps',
                'ws','ls','ms','Os','Es']

        for key in keylist:
            for i,output in enumerate(outputs):
                if i == 0:
                    output_temp = output[key]
                else:
                    output_temp = np.concatenate((output_temp,output[key][1:]),axis=0)
            combined_outputs[key] = output_temp
    except:
        print("Simulation is 2D or predates addition of energies. Recommend re-instantiation with energies")
        keylist = ['ti','as','es','is','ps',
                   'ws','ls','ms']

        for key in keylist:
            output_temp = []
            for i,output in enumerate(outputs):
                if i == 0:
                    output_temp = output[key]
                else:
                    output_temp = np.concatenate((output_temp,output[key][1:]),axis=0)
            combined_outputs[key] = output_temp

    return combined_outputs

## REQUIRES AN ARRAY OF VALUES WHICH CAN BE COMPARED W/ <, >
def propagate_min_values(array):
    array_out = array.copy()

    j = 0
    a_min = np.inf
    for i, a in enumerate(array_out):
        if a < a_min:
            a_min = a
            j = i
        else:
            array_out[i] = a_min

    return array_out, j

## REQUIRES AN ARRAY OF VALUES WHICH CAN BE COMPARED W/ <, >
def propagate_max_values(array):
    array_out = array.copy()
    
    j = 0
    a_max = -np.inf
    for i, a in enumerate(array_out):
        if a > a_max:
            a_max = a
            j = i
        else:
            array_out[i] = a_max

    return array_out, j

def perihelion(a,e):
    return a*(1-e)

def aphelion(a,e):
    return a*(1+e)

## Safronov Number
def safronov_number(a,R_p,M_p,M):
    return 2*M_p/M * a/R_p

## Angular Momentum Deficit (Wu, Malhotra & Lithwick 2024 (doi:10.3847/1538-4357/ad5a09))
def AMD_2024(a,e,i,M_p):
    u = 1 - (np.sqrt(1-np.power(e,2))) * np.cos(i)
    return M_p * np.sqrt(a) * u

## Angular Momentum Deficit (Wu & Lithwick 2011 (doi:10.1088/0004-637X/735/2/109))
def AMD_2011(a,e,i,M_p,M):
    u = 1 - (np.sqrt(1-np.power(e,2))) * np.cos(i)
    return M_p * M / (M_p+M) * np.sqrt((M+M_p)*a) * u

## Mutual Hill Radius (Marchal & Bozis 1982 doi:10.1007/BF01230725; Gladman 1993 doi:10.1006/icar.1993.1169)
## Implementeed in form given by Obertas et al. 2017 (doi:10.1016/j.icarus.2017.04.010)
## See also Tremaine's "Dynamics of Planetary Systems" (2023)
def MHR(ai,aj,M_pi,M_pj,M):
    a_bar = (M_pi*ai+M_pj*aj)/(M_pi+M_pj) 
    X = np.power(((M_pi+M_pj)/3*M),1/3)
    pair_mhr = a_bar*X
    return pair_mhr, X

## Murray and Dermott Equations
### From Solar System Dynamics

## Eq. 2.41 & 2.42
def x_from_E(a,e,E):
    x = a*(np.cos(E)-e)
    return x
def y_from_E(a,e,E):
    y = a*np.sqrt(1-np.power(e,2))*np.sin(E)
    return y
def r_from_E(a,e,E):
    r = a*(1-e*np.cos(E))
    return r

## Eq. 2.46
def f_from_E(e,E):
    E_func = np.sqrt((1+e)/(1-e))
    f = 2*np.arctan2(np.sin(E/2)*E_func,np.cos(E/2)) ## Eq. 2.46 of Murray and Dermott
    return f

## Eq. 2.52 (Kepler's Equation), 
## using the NR algorithm of Danby 1988 as reproduced in Murray and Dermott
## Eqns. 2.57-2.64
def E_from_M(e,M,epsilon=1e-9,maxN=100,verbose=False):
    k = 0.85
    M = M % (2*np.pi)
    E0s = M + np.sign(np.sin(M))*k*e

    f               = lambda E: E - e*np.sin(E) - M
    f_prime         = lambda E: 1 - e*np.cos(E)
    f_doubleprime   = lambda E: e*np.sin(E)
    f_tripleprime   = lambda E: e*np.cos(E)

    N = 0
    delta01 = -f(E0s)/(f_prime(E0s))
    delta02 = -f(E0s)/(f_prime(E0s) 
                       + 1/2*delta01*f_doubleprime(E0s))
    delta03 = -f(E0s)/(f_prime(E0s) 
                       + 1/2*delta01*f_doubleprime(E0s) 
                       + 1/6*delta02*delta02*f_tripleprime(E0s))
    E1s = E0s + delta03
    if(verbose): print("Absoulte Error at Step "+str(N)+": "+str(E1s-E0s))
    while(np.average(np.abs(E1s - E0s)) > epsilon and N < maxN):
        E0s = E1s
        delta01 = -f(E0s)/(f_prime(E0s))
        delta02 = -f(E0s)/(f_prime(E0s) 
                            + 1/2*delta01*f_doubleprime(E0s))
        delta03 = -f(E0s)/(f_prime(E0s) 
                            + 1/2*delta01*f_doubleprime(E0s) 
                            + 1/6*delta02*delta02*f_tripleprime(E0s))
        E1s = E0s + delta03
        N += 1
        if(verbose): print("Absoulte Error at Step "+str(N)+": "+str(E1s-E0s))

    if(N == maxN):
        raise ValueError("Error: modified NR scheme did not converge.")
    else:
        return E1s

## Eq. 2.122
def orbit_xyz(f,r,Omega,omega,I):
    ellipse_X = r*(np.cos(Omega)*np.cos(omega+f)-np.sin(Omega)*np.sin(omega+f)*np.cos(I))
    ellipse_Y = r*(np.sin(Omega)*np.cos(omega+f)+np.cos(Omega)*np.sin(omega+f)*np.cos(I))
    ellipse_Z = r*(np.sin(omega+f)*np.sin(I))
    return (ellipse_X,ellipse_Y,ellipse_Z)

## Eq. 2.126-2.139
def generate_orbital_elements(posn,vel,M,m,G=1):
    """
    posn = np.array(X,Y,Z)
    vel = np.array(vx,vy,vz)
    """
    X,Y,Z = posn[0],posn[1],posn[2]
    vx,vy,vz = vel[0],vel[1],vel[2]
    R2 = (np.sum(np.power(posn,2)))
    V2 = (np.sum(np.power(vel,2)))
    r = np.sqrt(R2)
    v = np.sqrt(V2)

    ## See also 2.6,2.8
    H = np.cross(posn,vel)
    hx,hy,hz = H[0],H[1],H[2]
    h2 = np.sum(np.power(H,2))
    h = np.sqrt(h2)
    Rdot = np.sign(np.dot(posn,vel))*np.sqrt(V2-h2/R2) ##2.130

    a = np.power((2/r - V2/(G*(M+m))),-1) ##2.134
    e = np.sqrt(1-h2/(G*(M+m)*a)) ##2.135
    I = np.arccos(hz/h)

    sinOmega = 0
    cosOmega = 0
    if(hz > 0):
        sinOmega =  hx/(h*np.sin(I))
        cosOmega = -hy/(h*np.sin(I))
    else:
        sinOmega = -hx/(h*np.sin(I))
        cosOmega =  hy/(h*np.sin(I))
    Omega = np.arctan2(sinOmega,cosOmega)

    sinf = a(1-np.power(e,2))/(h*e) * Rdot
    cosf = 1/e * (a*(1-np.power(e,2))/r - 1)
    f = np.arctan2(sinf,cosf)

    sinwf = Z/(r*np.sin(I))
    coswf = 1/np.cos(Omega) * (X/r + sinOmega*sinwf*np.cos(I))
    w = np.arctan2(sinwf,coswf) - f

    return(a,e,I,Omega,w,f)

### MASS-RADIUS RELATIONS
## Muller et al. 2024 (doi:10.1051/0004-6361/202348690)
def mr_muller(neptune_masses,tcl=False,star_threshold=17000):
    """
    Takes the mass in neptunes and matches it with a radius in AU based on the mass-radius relation of Muller et al.
    """
    earth_masses = neptune_masses * alc.neptune_masskg24/alc.earth_masskg24
    earth_radii = 0
    if (earth_masses < 4.37):
        earth_radii = 1.02 * np.power(earth_masses,0.27)
    elif (earth_masses < 127):
        earth_radii = 0.56 * np.power(earth_masses,0.67)
    elif (earth_masses < star_threshold):
        earth_radii = 18.6 * np.power(earth_masses,-0.06)
    else: ## if the body in question is a star, simply set to a solar radius
        earth_radii = alc.sun_radius/alc.AU
        if(not tcl):
            earth_radii = earth_radii*alc.roche_limit_constant

    radius = earth_radii*alc.AU

    return radius

## Scale with respect to a reference mass (in neptune radii) and radius (in AU)
def mr_ref(neptune_masses,reference_mass=1,reference_radius=alc.neptune_radius,mr_func=mr_muller,star_threshold=1000,tcl=False):
    model_radius = mr_func(reference_mass)
    radius = model_radius
    if(reference_mass < star_threshold):## star threshold == 1000 neptune masses
        scale_factor = reference_radius/model_radius
        radius = scale_factor*mr_func(neptune_masses,tcl=tcl)
    return radius

## Chen & Kipping 2017 (doi:10.3847/1538-4357/834/1/17)
#def mr_chen(neptune_masses):
    """
    Takes the mass in neptunes and matches it with a radius in AU based on the mass-radius relation of Chen & Kipping
    """
    #earth_masses = neptune_masses * alc.neptune_masskg24/alc.earth_masskg24
    #earth_radii = 0
    #if (earth_masses < 2.0):
    #    earth_radii = ///
    #elif (earth_masses < 0.41 * alc.jupiter_masskg24/alc.earth_masskg24):
    #    earth_radii = ///
    #elif (earth_masses < 0.08 * alc.solar_masskg24/alc.earth_masskg24):
    #    earth_radii = ///
    #else:
    #    earth_radii = ///

    #radius = earth_radii*alc.AU

    #return radius

## Adapting the description of Farhat et al. 2022 (doi:10.1093/mnras/stad316) Appendix B
def three_angle_rotation(x,y,z,theta_1,theta_i,theta_a):
    """
    theta_1: angle in the sky plane (XY) measured from positive X-axis to apparent ascending node on the sky
    theta_i: angle between normals to sky and 'disc' plane (0 as face-on)
    theta_a: angle in the 'disk' plane (xy) between ascending node on the sky to positive x-axis 
    """
    def Rz(theta):
        return np.array([[np.cos(theta),-np.sin(theta),0],
                         [np.sin(theta),np.cos(theta),0],
                         [0,0,1]])
    def Rx(theta):
        return np.array([[1,0,0],
                         [0,np.cos(theta),-np.sin(theta)],
                         [0,np.sin(theta),np.cos(theta)]])
    X,Y,Z = single_rotation(x,y,z,Rz(theta_a))
    X,Y,Z = single_rotation(X,Y,Z,Rx(theta_i))
    X,Y,Z = single_rotation(X,Y,Z,Rz(theta_1))
    return X,Y,Z

## Rotate x,y,z by a matrix A
def single_rotation(x,y,z,A):
    """
    Rotation A*x where A is the matrix [[a,b,c],
                                        [d,e,f],
                                        [g,h,i]]
                 and x is the vector   [[x],
                                        [y],
                                        [z]]
    """
    xyz_vector = np.array([x,y,z])
    X,Y,Z = np.matmul(A,xyz_vector)
    return X,Y,Z
# Read Me
The following repository contains the data and scripts associated with LoRusso et al. 2026 (Planetesimal-Driven Instabilities in Resonant Chains of Cold Neptunes and Their Dynamical Outcomes). Questions regarding their use are welcome if confusion arises.

## 1) Installation & Data Format

### Requirements
Code herein is compatible with Python 3.10.12 and 3.12. Dependencies can be installed with the following:

```
pip install numpy scipy astropy matplotlib colorcet matplotlib-label-lines "rebound<5.0.0" "reboundx<5.0.0"
```

Note the requirement of ```rebound``` < v5.0.0; changes to how particle hashes are treated render this code incompatible with more recent versions of ```rebound```.

### Installation Instructions
This repository can be downloaded from archived versions at Zenodo (10.5281/zenodo.25055960) or in limited form with current versions on GitHub here (https://github.com/rlr61083/neptune-resonance-chains.git). 

The data structure in which to place this repository should be structured as follows:
```
<project-folder>
    ⤷ data
        ⤷ exps
        ⤷ obsolete
        ⤷ output
        ⤷ params
        ⤷ saves
        ⤷ toi1136
    ⤷ exps
    ⤷ neptune-resonance-chains
        ⤷ local
            ⤷ ...
        ⤷ params
        ...
    ⤷ stats

```
If the data used in LoRusso et al. 2026 is *not* downloaded, the structure of the data folder should still be set up accordingly. 

Then, the neptune-resonance-chains folder should be added to the system variable PYTHONPATH; e.g., adding the following to ```.bashrc``` or running at the beginning of each terminal session would suffice:

```
export PYTHONPATH=$PYTHONPATH:/path-to-project-folder/neptune-resonance-chains
```

This is done so that the folder ```local```, which contains all python files necessary, can be easily navigated by scripts which reference it with ```import local.(path-to-module)```. Alternative methods which ensure that ```local``` is known to be the location of a module from any working directory suffice.

### Formatting
A brief description of each of the three main folders follows:

- ```data```: contains the raw simulation outputs and figures produced during simulation, along with simulation parameters. Generating new simulations should be done with this as the working directory.

- ```neptune-resonance-chains```: contains the python scripts and figures produced from populations of completed simulations.

- ```stats```: contains intermediate processed statistical outputs. Recommeneded that scripts not be run with this as the working directory.

The containing folder (given the placeholder name ```<project-folder>```, as it will vary by where the user saves these directories) should be the working directory for analyzing simulations and other uses of the code.

### On Nomenclature
We name simulation suites according to the following: a prefix of a letter and a number (e.g., $f5$), with the letter corresponding to the outermost planet in a hypothetical simulated system (in this example, $f$ refers to the fifth planet), and the number corresponding to the sum of the integers of the ratio of commensurability for the mean motion resonance investigated (here $5$ would be the 3:2 resonance). If necessary, suited are further distinguished by a name of form *AnBmCa(Do)*, where *A* is the number of equal-mass embryos per planet, *B* is the mass of the embryos in units of 1% of the total mass of the planets, *C* is the distance in au in which the innermost planet is anchored at the beginning of the simulations, and *D* is the mass ratio of a planet in the chain to Neptune, with *Do* appearing only when *D != 1*, and negative numbers indicating a fraction (e.g., *-3* implies a mass ratio of 1/3). 

In ```data/saves/```, simulation outputs are typically saved in folders labeled by the number of planets (e.g., "fivebody", "threebody"). Remark: as here the only investigated resonance is the 3:2 (save one suite which does not overlap with any others), each simulation is guaranteed a unique folder.

### Simulation Data Structure

Simulations save the following objects for use in resuming from where a simulation has stopped and storing the time series data for a simulation, replacing here ```<number>``` and ```<filename>``` with the appropriate three-digit number (with leading zeros if necessary) and filename:

- ```<number>N<filename>archive.bin```: A SimulationArchive object from which REBOUND's Simulation objects can be recovered if necessary. If archive data is corrupted, typically reads as of length (1), and contains only the initial simulation. Currently only in use for data recovery in event of crash.
- ```<number>N<filename>col.npz```: [NOT IN USE] A compressed numpy array theoretically to be used for listing collisions. Currently, saves an empty array.
- ```<number>N<filename>extras.bin```: A REBOUNDx Extras object corresponding to the most recent saved simulation snapshot.
- ```<number>N<filename>out.npz```: A compressed numpy array containing three dictionaries: ```outputs```, containing time-series variables for the simulation, ```control```, containing the static simulation parameters necessary for controlling the simulation, and ```static_args```, containing the static simulation parameters needed to instantiate the planets and embryos (with some overlap with ```control``` for ease of access). ```outputs``` contains the following keys:
    - ```index```: The next index in each time-series to write to. Updated after each write.
    - ```ti```: Current simulation time. 1D array.
    - ```Es```: Current simulation energy. 1D array.
    - ```ms```: Particle masses; 2D array, axis 0 is time, axis 1 is particle hash
    - ```rs```: Particle radii; 2D array, axis 0 is time, axis 1 is particle hash
    - ```as```: Particle semimajor axes from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```es```: Particle eccentricities from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```is```: Particle inclinations from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```Os```: Particle longitude of ascending node from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```ws```: Particle longitude of pericenter from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```ls```: Particle mean longitude from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```ps```: Particle periods from orbit in Jacobi coordinates; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ```mindist```: Particle minimum distance from host star (particle 0) at any point during simulation; 2D array, axis 0 is time, axis 1 is particle hash, particle 0 is ignored.
    - ...plus some additional keys not yet fully implemented for use with ```tcl``` parameter (see note in parameters above). 
- ```<number>N<filename>sim.bin```: A Simulation object corresponding to the most recent saved simulation snapshot.
- ```<number>N<filename>seedfile.txt```: A file listing the randomly selected seeds for instantiation of the simulation. Corresponds to parameters ```seed``` and  ```seed+seed_mod```.

## 2) Generating Simulation Suites

If the user is interested in analyzing the data of LoRusso et al. 2026 or reproducing the figures, they should skip ahead to Sections 3 and 4. This section deals only with the generation of new data.

### Creating a Parameter File

In order to run a simulation with the provided code, a parameter file must be provided. Those used in LoRusso et al. 2026 are provided in ```data/params``` and ```neptune-resonance-chains/params``` as examples.

A parameter file consists of a list of assignments with the equals sign; the text in front of the ```=``` is the parameter, and that after it is what the parameter is assigned to be. Lines beginning with ## are ignored as comments. Lists are parsed as space-separated values within square brackets '[]'.

**Basic Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| seed | int | initial random seed used to set random generator. If left blank, chosen randomly |
| seed_mod | int | offset from initial seed used to set random generator to get secondary generators. If left blank, chosen randomly. |
| runs | int | number of simulations to run in sequence. Recommended use is to set this to 1 and use multiple calls to ```singlesim.py``` to generate systems in parallel. |. 
| seed_mod_gen | bool | whether to generate random seed modification by simulation number. If false, use numbers listed in parameter seed_mod_list. Only considered if seed_mod_gen=False and simulations run from either ```sim.py``` or ```singlesim.py```. |
| seed_mod_list | [] of int | List of seed modifications by simulation number. Only considered if seed_mod_gen=False and simulations run from either ```sim.py``` or ```singlesim.py```. Should be of length runs. |

**I/O Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| filename | str | Filename for use in appending to saved simulation files. |
| filepath | str | Path in which to save simulation files |
| locstring | str | Folder in which to save additional files in ```exps``` and ```output``` folders. See also "Generating a New Simulation from Parameter File". |
| load_sim | bool | Whether to load simulation from a previous snapshot (True) or restart from the beginning (False). WARNING: Restarting from the beginning will overwrite existing simulation data! |
| debug | bool | Output diagnostic plots; if true, also outputs particle elements to log when diagnostic plots are created. |
| printfile | bool | Save simulation outputs |
| percentage_print | bool | Save output/log file |
| outputoutput | bool | Deprecated; no current function |
| debug_print_mass | float | Deprecated; used to output debug information only of particles above a certain defined mass threshold. No current function. |
| sim_folder | str | Deprecated; sub-folder in which to access most recent snapshot. |
| sim_number | int | Deprecated; number of snapshot to access, -1 for most recent. |

**Rebound Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| integrator | str | Integrator for REBOUND to use. Only tested with ias15, BS, and WHFast as arguments |
| eps_rel | float | BS integrator specific argument; see REBOUND documentation |
| eps_abs | float | BS integrator specific argument; see REBOUND documentation |
| max_timestep | float | BS integrator specific argument; see REBOUND documentation |
| box_size | float | Width A of AxAxA cube centered on center of mass; particles outside this box will be removed. |
| collision_type | str | Collision type for REBOUND to use. Default line. Do not change from line. |
| modf | bool | Whether to use the ```modify_orbits_direct``` (True) or ```modify_orbits_forces``` (False) module of REBOUNDx. |
| gr | bool | Whether to use the ```gr``` module of REBOUNDx |
| tcl | bool | SHOULD BE SET TO FALSE. Whether to use to ```tides_spin``` module of REBOUNDx. Not yet completely implemented; a version of this code updated to REBOUNDv5.0.0+ includes this properly. |

**Stellar Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| stellar_mass | float | Stellar mass in solar masses. Default 1. |
| stellar_radius | float | Intrinsic stellar radius in solar radius. Default 1. Remark: This is not yet fully implemented; after collision, regardless of stellar mass the stellar radius will be solar radius; future versions of this code will complete implementation of ```stellar_radius```. Actual simulation stellar radius is stellar_radius multiplied by a constant such that it is the Roche limit (see LoRusso et al. 2026 for details). |

**Planetary Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| num_planets | int | Number of planets to add to simulation. |
| a_default | float | Semimajor axis (in AU) of innermost planet |
| initial_period_ratios | [] of float | Period ratios between pairs of planets. Should be of length num_planets - 1. |
| mass_ratios | [] of float | Ratio of individual planetary mass to Neptune mass. Should be of length num_planets. |
| eccentricities | [] of float | Initial eccentricities of planets. Should be of length num_planets. |
| inclination_usage | bool | If True, inclinations will be non-zero. If False, inclinations will be zero. |
| inclinations | [] of float | Initial inclinations of planets in degrees. Used only if inclination_usage = True. If not set and inclination_usage = True, inclinations are set uniformly randomly by inclination_max_degrees. Should be of length num_planets. |
| inclination_max_degrees | float | Maximum uniformly randomly generated inclination in degrees if inclination_usage = True and inclinations is not provided. |
| pomega | [] of float | Initial longitude of pericenter of orbits. If not provided, uniformly randomly distributed over all angles. Should be of length num_planets. |
| Omega | [] of float | Initial longitude of ascending node of orbits. If not provided, uniformly randomly distributed over all angles. Should be of length num_planets. |
| tau_a_inv | [] of float | Sets initial magnitude of semimajor axis forcing. Negative values indicate damping (i.e., inward migration). Higher absolute values indicate faster migration. Actual damping timescale is 1/tau_a_inv * stage_time / tau_factor. That is to say, the timescale of forcing is 1/tau_a_inv in units of the stage time, with tau_factor acting to multiply the strength of the forcing (reducing the timescale). The quantity stage_time / tau_factor we call hereafter the damping period. |
| tau_e_inv | [] of float | Sets initial magnitude of eccentricity forcing as with tau_a_inv above. In this scheme, if abs(tau_a_inv) = 1, K = tau_e_inv/tau_a_inv (see LoRusso et al. 2026). |
| tau_factor | float | Sets daming period in units of inverse time alloted for a particular stage. |
| tau_exp_cutoff_timescale | float | Sets the timescale for the semimajor axis and eccentricity damping to fall by a factor of $e$ in units of the time allotted for a particular stage. |


**Planetesimal Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| gamma | float | Power law slope for the surface density distribution of planetesimal embryos. Defaults to -2 (corresponding to a log-uniform distribution in semimajor axis). |
| num_asteroids | int | Number of planetary embryos/planetesimals to add to the simulation. Remark: Planetesimals are only added via stage functions (see below) |
| f_planetesimal_mass | float | Total mass across all embryos in units of the fraction of the total mass of the planets |
| asteroid_inner_index | int | Particle whose orbit to set the inner edge of the planetesimal disk with reference to. Should be >=1. Default 1. |
| asteroid outer_index | int | Particle whose orbit to set the outer edge of the planetesimal disk with reference to. Should be <= num_planets. Default num_planets. |
| edge_scale | float | Multiple by which to offset the inner and outer edges of the planetesimal disk from the planets' initial orbits; a value of 2 would have the inner edge at 1/2 the innermost planet's semimajor axis and the outer edge at twice the outermost planet's. |
| edge_adjust_factor | float | Factor by which to multiply the position of the inner and outer disk edges after edge_scale is applied. Default 1. |
| max_e_planetesimal | float | Maximum planetesimal eccentricity (drawn from a uniform distribution). |
| max_i_planetesimal | float | Maximum planetesimal inclination in degrees (drawn from a uniform distribution). |

**Resonance Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| desired_resonance_int | int | For use only in debug diagnostic plots; determines the value of $q$ to use in computing the resonance angle. |
| desired_resonance_order | int | For use only in debug diagnostic plots; determines the value of $p$ to use in computing the resonance angle. |

**Staging Parameters**
| Parameter | Type | Description |
| --- | --- | --- |
| num_stages | int | Number of stages for each simulation. |
| N_stages | [] of int | Number of main simulation outputs per stage. Equally spaced across stage_time for that stage. |
| N_read | [] of int | Number of main simulation outputs required to pass before a debug/diagnostic plot is produced. |
| N_output_extra | int | Number of allowable additional outputs based on walltime elapsed during main simulation outputs. Default 0. |
| fine_timestep_control | int | Number of fine timesteps between each main simulation output. Default 1. Should not be set to less than 1. Only use when N_output_extra > 0. | 
| walltime | int | Walltime in (s) between fine timesteps in staging before an extra output can be saved. Only used if fine_timestep_control != 1 |
| stage_times | [] of float | Time (in yr) allotted to each stage of the simulation |
| staging_functions_initial | int | Function to run at the start of each stage (see Stage Functions). A value of 0 applies no additional effects. |
| staging_functions_bysteps | int | Function to run at the end of each main simulation output (see Stage Functions). A value of 0 applies no additional effects. |

There are additional tidal parameters that can be added (```k2_star```, ```tcl_ode```, etc.); as with ```tcl``` the implementation is incomplete. THESE PARAMETERS SHOULD NOT BE USED.

### Stage Functions

The following functions allow for certain behaviors to be prescribed within different timescales of the simulation called stages. Each stage has an initial function, called only at the beginning of the simulation, and a bysteps function called each step. The following is a list of possible stage funcetions. More stage functions can be implemented by adding them to ```stagefunctions.py``` and assigning a unique number to them in the Enum ```staging_functions``` and its function ```return_function```. 

| Stage Function | Number | Description |
| --- | --- | --- |
| blank_function | 0 | No effect. |
| stage_one_function | 1 | No effect. |
| stage_two_function | 2 | Exponentially remove semimajor axis damping. Should be called as a bysteps function. |
| stage_three_function | 3 | DO NOT USE. Deprecated; for current function in use in Stage 3 see instantiate_collisions. Migrate only second planet for test purposes only. |
| stage_four_function | 4 | Halts migration, centers simulation, and resets integrator control parameters. |
| instantiate_collisions | 5 | Halts migration, centers simulation, resets integrator control parameters, and adds planetesimals/planetary embryos to the simulation by calling generate_planetesimals (13). |
| safety_check | 6 | DO NOT USE. Removes planets on instantaneously generated orbits with a < 0. Code should (but does not) check particle position. |
| keep_com | 7 | Move to center of mass and re-center box. |
| add_near_polar_neptune | 8 | USE WITH CAUTION. Adds a single eccentric (0.8 < e < 0.95), inclined (40 < i < 80 degrees) Neptune within the bounds set out for the planetary embryos. For testing purposes only. |
| instantiate_collisions_tp | 9 | As (5), but generates test particles. |
| keep_com_tides | 10 | DO NOT USE. As (7); prior to movement, if there is a planet which has tidally circularized (0< a < 0.09, e < 0.05), remove it. Proper use requires adequate implementation of tcl parameter (see warning above). |
| keep_com_warn | 11 | As (7); if there is a bound planet with a>1e5 AU, logs a warning in the output file. |
| keep_com_remove_e1 | 12 | As (7); if there is a bound planet meeting the criteria of (11) it is removed. |
| generate_planetesimals | 13 | Adds planetesimals/planetary embryos to the simulation with specified parameters. |
| generate_planetesimals_tp | 14 | As (13), but generates test particles. |
| artificial_instability | 15 | Halts migration. Sets planetary eccentricities uniformly to 0.1. |

### Generating a New Simulation from Parameter File

Once a user has created a parameter file, the file should be placed in ```data/params```, and then using ```data``` as the working directory, ```neptune-resonance-chains/local/archive/singlesim.py``` should be called as follows:

```
singlesim.py N paramfile.param
```

with ```N``` the number of the simulation (0-999) and ```paramfile.param``` the path to the parameter file from within ```data/params```. On high-powered computing clusters, one may input the array number of a job scheduled with ```slurm``` as the number of the simulation for ease of scheduling. 

Simulations produce files in several locations: 

1) ```filepath```: In whatever is set as the parameter ```filepath```, simulations save their time series data and current state. Correspondingly, typical values for filepath are something like: ```./saves/fivebody/3n1m4a/```. See the list of parameters above.
2) ```exps\locstring```: In the ```exps\locstring``` folder, every so often visualizations of the simulation's progress over time will be output for inspection if ```debug``` is True.
3) ```output\locstring```: In the ```output\locstring``` folder, the simulation will write to a log after each non-time dependent data output if ```percentageprint``` is True.

## 3) Processing Simulation Suites
**Note: Analysis and figures produced from the data from LoRusso et al. 2026 can be produced simply by running ```read_outputs.py``` as is from ```<project-folder>``` as the directory,with the ```data``` and ```stats``` folders in the indicated locations. The remainder of analysis can be produced following indicated instructions under "Additional Analyses".**

Once simulation suites are located inside the ```data/saves``` folder, for simulation processing their details should be added to the ```local/archive/read_outputs.py``` file, and then those details added to the ```tuples``` object within that file (or an equivalent array). For ease of use, details for simulation suites conducted for LoRusso et al. 2026 are included in ```read_outputs.py``` to begin with.

For each simulation suite, details should consist of the following: simulation ```locstring```, followed by path to the simulation time-series, followed by folder in ```stats``` in which to save the intermediate statistical outputs, number of simulations, time at which to consider a simulation complete, a boolean indicating the option to include additional outputs, and a color for use in generating later figures. 

These details should be collated in an array, with each row of the array consisting of three values: the tuple containing the suite details, a boolean describing whether or not to generate intermediate statistics for the suite or already generated intermediate statistical data (only referenced if ```allow_regen``` is true; see below), and a boolean describing whether or not to generate descriptive plots for each individual simulation (only referenced if ```allow_plotting``` is true; see below)

Once done, ```local.archive.read_outputs.gen_stats``` should be run, accepting as arguments the ```tuples``` object or equivalent created by the user. If wanting to create new statistical data, set ```allow_regen``` as True; if loading existing statistical data created by this function, set ```allow_regen``` to False. ```allow_plotting``` permits generation of descriptive plots for each simulation, similar to those produced in the ```exps``` folder during simulation runtime; these plots are used in conjunction with the multiplicity numbers produced by ```gen_stats``` to distinguish No CE, Single CE, or Multiple CE systems. For ease of validation, intermediate statistical data for the simulation suites contained in LoRusso et al. 2026 is contained in the archive on Zenodo.

To receive a summary of the statistics for a given suite (e.g., exact C/D/E numbers of the suite, plus approximated uncertainties on the population-level, treating each simulation as drawing from the same distribution for C/D/E numbers), ```local.archive.read_outputs.print_summary``` provides a useful overview and is the source of much of the quoted analysis.

### Reading Individual Simulations
Reading the data and outputs from individual simulations can be done by passing a ```filename``` and ```filepath``` to said file to ```local.archive.sim.load_sim```. The filename should follow the same pattern as that specified in the simulation's parameters file. 

Once loaded, the outputs file needs to be trimmed to remove trailing empty array values. Lines 96-103 of ```read_outputs.py``` provide an excellent example of how this should be done. Remember to add a ```numberstring``` of form 000N before the filename if loading a simulation from a suite created with ```singlesim.py```.

Most functions in ```local.archive.plotting_functions``` require exactly the three following arguments: an Axes on which to draw, an ```outputs``` object from a simulaton, and a ```static_args``` dictionary. Correspondingly, most functions should work with any loaded simulation created by the process listed in Section 2 above. 

### Additional Analyses
Additional analyses are made available in the ```neptune-resonance-chains/local/archive``` directory in the ```fit_NM.py``` and ```status_dynactive.py``` files, both of which can be run interactively or from the terminal. 

```fit_NM.py``` includes analysis required to produce the stated fit in Section 3.3 of the paper, as well as statistics regarding the distribution of $N_{ej}$ from Section 3.4. These analyses are produced from the ```table.txt```, ```fiducial_n_ejection.txt``` (just simulation suite 6n2m4a), and ```fiducial_all_n_ejection.txt``` (all Neptune-mass *f5* simulations). The values in these .txt files are copied manualy from the outputs of ```read_outputs.py``` when lines 507-509 or 514-521 are uncommented (for Sections 3.3 and 3.4 analyses respectively).  

Angles of libration of resonance capture can be determined by examining diagnostic plots created during simulation runtime or calling functions ```two_body_res_plot``` and ```three_body_res_plot``` from ```neptune-resonance-chains/local/archive/plot/plottingfunctions.py```.

## 4) Figure Preparation
**Note: Analysis and figures produced from the data from LoRusso et al. 2026 can be produced simply by running ```read_outputs.py``` as is from ```<project-folder>``` as the directory, with the ```data``` and ```stats``` folders in the indicated locations. The remainder of figures can be produced following indicated instructions for Figures 1, 2, and 9.**

### Figures 1 & 2

Figures 1 and 2 can be easily reproduced by running the interactive python file ```neptune-resonance-chains/local/archive/genfig12.py```. 

### Figures 3-8, 10

These figures are produced by the functions ```produce_basic_figures``` and ```produce_advanced_figures``` in ```read_outputs.py```. The functions take an array of simulation suite details (aforementioned ```tuples``` object) and an array of arrays of dictionaries containing intermediate statistical products (those saved in the ```stats``` folder and produced by ```gen_stats```). 

Remark: In order to achieve proper label placement in Figures 5 and 10, which differs by sub-figure, manual adjustment of location terms in lines 1303-1309 and 1044 in ```read_outputs.py``` may be necessary.

### Figure 9
In order to reproduce Figure 9 from the paper, navigate to ```neptune-resonance-chains/local/obsolete/toi1136```. Contained within this folder are earlier versions of the code contained in ```local/archive``` which are incompatible with the most up-to-date simulations, as well as a jupyter notebook which makes reference to that code. 

Running the final three cells of the jupyter notebook will produce .svg files corresponding to the panels of the figure; those panels were then manually arranged and labeled.

Figure 9 uses simulation 009 of a set of 10; to explore other simulations in that set, replace the leading numbers in the array reading ```["009Ntoi1136"]``` with e.g., '003'. Due to the deprecated nature of the simulation time-series organization, only simulations 003, 009, and 010 will work without further modification; other simulations in the suite did not finish their fourth stage, and so an intermediate file must be loaded. Replace ```numberstring=""``` with ```numberstring="0018"```, or any number 0001-0018 to view an intermediate save. As the most up-to-date simulations save all outputs to the same continuous file, this kind of manipulation is unneccesary to process other included data. Note that in simulations 001-008, the TOI-1136 chain becomes unstable very quickly, with the inner two planets colliding.

## Additional Information

Testing as to the dynamical stability of systems over long timescales can be done both by examining the outputs of ```read_outputs.py``` (for most simulation suites), which will list the stability of planetary systems under several of the criteria presented in Petrovich 2015 (10.1088/0004-637X/808/2/120), as well as with ```status_dynactive``` (for extended suites--i.e., ```f5.6n2m4a_extend```).

**Notes:**
- Reference is made interchangeably to Murray and Dermott and Solar System Dynamics in the comments; in either case the referenced work is *Solar System Dynamics*, C.D. Murray and S.F. Dermott, Cambridge UP (1999), repr. 2008. doi:10.1017/CBO9781139174817. 
- Fig. 06 seems to have some variance in its generation depending on the system on which ```read_outputs.py`` is run; it and/or its text may need to be manually re-sized.
- Some functions are included which are not used in the present work (i.e., ```local.archive.sim.util.three_angle_rotation```) but are included for completeness with in-progress future work; other functions and files are included which are as of the most recent revisions to this work obsolete, but are included for back-compatibility with prior simulations (see e.g., ```local.archive.stats.multiload```, ```local.obsolete```, & the second and third errata below).

**Errata**
- SimulationArchives and initial random seeds are missing from the following simulations in the Zenodo data repository (all other data--and critically, simulation time series--are still present):
    - 001, 003         of 3n2m4a
    - 015              of 3n4m4a
    - 002, 003, 005    of 6n1m4a
    - 003, 004, 005    of 6n2m4a
- Code used to produce Figure 7 and the alternate Figure 7 in the accepted paper make reference to a set of planetary initial positions in semimajor axis at the beginning of Stage 3; these positions are from an archival simulation 023N6n2m (23rd simulation of the fiducial case from the *pre-peer review* suites, used in that version of the paper's Fig. 1 and Fig. 2). They are consistent within 2-3 significant figures of the positions of simulation 018N6n2m4a (used in the accepted version of the paper's Fig. 1 and Fig. 2) and correspondingly replacing them results in no observable difference to the figure. For the sake of reproducibility, the 023N simulation has been included in ```data/obsolete``` on the Zenodo repository and a script to read its values included at ```sim/obsolete/genfig1.py```.
- TOI-1136 simulations conducted when all planetary radii fixed at Neptune radii and embryos at half-Mars radii; this overestimates the observed planetary radii of planets b,c,e and g and underestimates the observed planetary radii of planets d and f (from Dai et al. 2023, doi:10.3847/1538-3881/aca327). In any case, evolution subsequent to inner chain instability should be taken with a grain of salt. See ```local/obsolete/toi1136/sim.py```.

**AI Disclosure:**
No Generative AI or Generative AI tools were used in the production, testing, or organization of this codebase. All code contained herein is written by the hand of Ryan LoRusso except where other attribution is specified (e.g., following a commented line of "Adapted from....", "Copied from....", or "Written by....").

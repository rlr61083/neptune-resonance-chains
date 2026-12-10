## Code
import os
import multiprocessing as mp
import sys
import numpy as np
import argparse ## See https://docs.python.org/3/library/argparse.html; https://docs.python.org/3/howto/argparse.html#the-basics

import local.archive.sim.readparams as alrp
import local.archive.sim.sim_args as alsimt

if __name__ == '__main__':
    parser = argparse.ArgumentParser(prog='singlesim_tides.py')
    parser.add_argument("run_id", nargs=1, help="ID Number (-1 -> no ID number)",type=int)
    parser.add_argument("filename", nargs='+', help="Filename of parameter list following standards for this module")
    args = parser.parse_args()

    output_string = "output/"
    for arg in args.filename:
        parameters = alrp.read_params(arg)
        num_runs = int(parameters["runs"])

        ### TRYING TO FIGURE OUT HOW TO QUEUE FILES
        file_array = []
        for i in range((num_runs)):
            locstring = parameters["locstring"]
            filename = parameters["filename"]
            try:
                os.makedirs(output_string+locstring+"/")
            except:
                pass
            file_array.append(open(output_string+locstring+"/"+"out"+"{:04d}".format(i+args.run_id[0])+".txt",'w'))

        seed_mod_gen = alsimt.isBool(parameters["seed_mod_gen"])
        seed_mod_list = []
        if(seed_mod_gen == False):
            seed_mod_list = np.fromstring(parameters["seed_list"].strip('[]'),dtype=int,sep=' ')

        def run_sims(num_sim,file_array=file_array):
            print(output_string+locstring)
            sys.stdout = file_array[num_sim]
            filename_mod = ""
            if(filename_mod != -1):
                filename_mod = "{:03d}".format(args.run_id[0])+"N"
            print(filename_mod)
            print("Simulation "+str(num_sim),flush=True)
            print("----")
            print("Begin Simulation",flush=True)

            if(seed_mod_gen):
                random_generator = np.random.default_rng()
                s_args,control = alsimt.generate_static_args_from_params(parameters,filename_mod=filename_mod,
                    seed_mod2=random_generator.integers(0,2147483647))
                alsimt.total_sim(s_args,control)
            else:
                s_args,control = alsimt.generate_static_args_from_params(parameters,filename_mod=filename_mod,
                    seed_mod2=seed_mod_list[num_sim])
                alsimt.total_sim(s_args,control)

            print("End Simulation",flush=True)

        for i in range((num_runs)):
            run_sims(i)
        
        for i in range((num_runs)):
            file_array[i].close()
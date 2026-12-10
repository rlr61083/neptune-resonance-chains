import local.archive.sim.sim as alsimt
import local.archive.sim.readparams as alrp

import argparse
import os
import pathlib as pl

import time

import numpy as np

import matplotlib as mpl
import matplotlib.pyplot as plt

if __name__ == '__main__':
    parser = argparse.ArgumentParser(prog='progplot.py')
    parser.add_argument('-v', '--verbose', action='store_true') 
    parser.add_argument("filename", nargs='+', help="Filename of parameter list following standards for this module")
    args = parser.parse_args()

    max_times = []
    current_times = []
    current_percents = []
    filename_mods = []
    filenames = []
    colors = []

    output_string = "output/"
    for arg in args.filename:
        max_times_param = []
        current_times_param = []
        current_percents_param = []
        filename_mods_param = []
        colors_param = []

        parameters = alrp.read_params(arg)
        locstring = parameters["locstring"]
        filename = parameters["filename"]
        filenames.append(locstring)

        output_files = list(pl.Path(os.path.abspath(output_string+locstring)).iterdir())
        #print(output_files)

        N_ar = np.empty(len(output_files),dtype='int')
        for i,file in enumerate(output_files):
            N_ar[i] = int(str(file)[-8:-4])    
        indices = np.argsort(N_ar)
        run_nums = (N_ar[indices])

        #print(run_nums)

        for j,run_id in enumerate(run_nums):
            filename_mod = "{:03d}".format(run_id)+"N"
            filename_mods_param.append(filename_mod)
            ### TRYING TO FIGURE OUT HOW TO QUEUE FILES
            s_args,control = alsimt.generate_static_args_from_params(parameters,filename_mod=filename_mod,verbose=False)

            max_times_param.append(np.sum(s_args['stage_times']))
            total_N = np.sum((control['N_stages']))

            output_file_string = output_string+locstring+"/"+"out"+"{:04d}".format(0+run_id)+".txt"
            with open(output_file_string,'r') as file:
                g = file.readlines()
                stage = 0

                if(g[-1][:-1] == "End Simulation"):
                    current_times_param.append(max_times_param[j])
                    current_percent = 1
                else:    
                    for line in g:
                        if(line[:5] == "Stage"):
                            stage = int(line[6])
                    current_time = 0
                    current_percent = 0
                    for i in range(stage-1):
                        current_time += s_args['stage_times'][i]
                        current_percent += 1/total_N * control['N_stages'][i]
                    if(stage == 1):
                        i = 0
                    perc = (g[-1][:-1][5:11]) ## warning is at end
                    if(perc == "ng: at"):
                        perc = (g[-2][:-1][5:11])
                    elif(perc[-3:] == "beg"): ## stage begin is at end
                        perc = "0.00"
                    elif(perc[:3] == "ing"): ## Collision is at end
                        perc = (g[-13][:-1][5:11])
                    if(perc[-1] == "%"): ## end % less than 10 %
                        perc = perc[:-1]
                    perc = float(perc)/100
                    current_time += (perc*s_args['stage_times'][i+1])
                    current_percent += 1/total_N*perc*control['N_stages'][i+1]
                    current_times_param.append(current_time)
                current_percent_string = '{:0.3f}'.format(100*current_percent)+"%"
                current_percents_param.append(current_percent_string)

                #print(current_times_param[run_id]/max_times_param[run_id])

            if(current_times_param[j]/max_times_param[j] == 1):
                colors_param.append("g")
            else:
                colors_param.append("r")

            print("   "+filename_mod+" : "+str(current_percents_param[j]))

        max_times.append(np.array(max_times_param))
        current_times.append(np.array(current_times_param))
        current_percents.append(np.array(current_percents_param))
        filename_mods.append(filename_mods_param) 
        colors.append(colors_param)

    fig, ax = plt.subplots(len(max_times),sharex=False)

    for param in range(len(max_times)):
        bars = ax[param].barh(filename_mods[param],current_times[param],height=0.85,color=colors[param])
        ax[param].tick_params(axis='y',labelsize=9)
        ax[param].set_xlim(1e5, max_times[param][0])
        ax[param].set_xscale('log')
        ax[param].set_ylabel(filenames[param],fontsize=20)
        if(param == len(max_times) - 1): ax[param].set_xlabel("Time Elapsed (yr)",fontsize=15)
        ax[param].bar_label(bars,current_percents[param],label_type='center',c='w',fontsize=7)

        is_complete = (current_times[param] == max_times[param])
        perc_completed = np.sum(is_complete)/len(is_complete)

        ax[param].text(1.05,0.55,'{:0.3f}'.format(perc_completed)+'%',
                       ha='left',va='center',fontsize=24,transform=ax[param].transAxes)
        ax[param].text(1.05,0.45,'completed',
                               ha='left',va='center',fontsize=14,transform=ax[param].transAxes)

    plt.subplots_adjust(hspace=0.1,top=1-0.1/len(max_times),bottom=0.1/len(max_times),right=0.8)
    #fig.suptitle("Simulation Progress")
    fig.set_size_inches(8,2+3*len(args.filename))
    fig.savefig("progplot"+str(time.time())+".png",dpi=300)
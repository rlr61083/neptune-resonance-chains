## Code
import os
import multiprocessing as mp
import sys
import numpy as np
import argparse
import pathlib as pl

if __name__ == '__main__':
    parser = argparse.ArgumentParser(prog='print_incomplete_runs.py')
    parser.add_argument('-v', '--verbose', action='store_true') 
    parser.add_argument("folder", nargs='+', help="Filename of outputs folder to read")
    args = parser.parse_args()

    for folder in args.folder:
        if(os.path.exists(folder)):
            header = "   "
            print("Incomplete Simulations ("+folder+"):")

            output_files = list(pl.Path(os.path.abspath(folder)).iterdir())

            #print(len(output_files))

            N_ar = np.empty(len(output_files),dtype='int')
            C_ar = np.empty(len(output_files),dtype=np.dtype('U25'))

            for i,file in enumerate(output_files):
                N_ar[i] = int(str(file)[-8:-4])
                with file.open() as f:
                   g =  f.readlines()
                   C_ar[i] = (g[-1][:-1])

            indices = np.argsort(N_ar)
            first_index = False
            for i in indices:
                if(C_ar[i] == "End Simulation"):
                    continue
                else:
                    if(args.verbose):
                        print('{:>5}'.format(N_ar[i])+" | "+C_ar[i])
                    else:
                        if(first_index):
                            print(","+str(N_ar[i]),end='')
                        else:
                            print(N_ar[i],end='')
                            first_index = True
            if(not args.verbose):
                print()
                
        else:
            raise ValueError("No such outputs folder exists to read")
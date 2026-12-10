## Code
import os

## Function taking a parameter file and turning it into a dictionary
def read_params(filename,leadstring="params/"):
    filename = leadstring+filename
    parameters = {}
    opened = False
    try:
        with open(filename,'r') as f:
            try:
                for i,line in enumerate(f):
                    if(line[0] != "#" and line[0] != "\n"):
                        linepair = line.split('=')
                        parameters[linepair[0].strip()] = linepair[1].strip()
            except:
                print("Line pair broken at line "+str(i+1)+"; must be split with a single '=' character. Comments must be their own lines.")
    except:
        print("Parameter file not found at "+str(filename))
    return parameters
    
if(__name__ == "__main__"):
    print(read_params("default.param"))
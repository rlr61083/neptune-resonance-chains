## FITTING ROUTINE FOR POWER LAW IN 3.3

# %%
import numpy as np
import matplotlib.pyplot as plt
import scipy.optimize as scpo
import local.archive.plot.plottingfunctions as alpf
import local.archive.read_outputs as alro
import labellines as ll

s_ar_ar = alro.gen_stats(alro.tuples, prefix_filepath="",allow_regen=False, allow_plotting=True)

data = np.loadtxt("stats/fit_NM.txt")

infmask = data[:,2] < 1e10
data = data[infmask]

remove_mask_1 = data[:,0] != 1e-2
remove_mask_2 = data[:,1] <= 30

data = data[np.logical_or(remove_mask_1,remove_mask_2)]
#data = data[remove_mask_1]

print(data[:,:2].T)

x_vals = np.log10(data[:,:2].T)
y_vals = np.log10(data[:,2].T-5e6)

# %%

## Define chi2 function
def chi2(f,y_obs=[],x_vals=[]):
    ## f(x) a function taking x and returning an estimate for r_counts
    chi2 = np.power(y_obs-f(x_vals),2)/(f(x_vals))
    return np.sum(chi2)

def fitting_function(x_vals,C=np.log10(9),alpha_M=-3,alpha_N=1/2):
    M_vals,N_vals = x_vals
    fitted = C + alpha_M*M_vals + alpha_N*N_vals
    print(fitted[0])
    return fitted

def minimized_function(x):
    cons = (x[0])
    alpha_M = (x[1])
    alpha_N = (x[2])

    new_fitting_function = lambda r: fitting_function(r, C=cons, alpha_M=alpha_M, alpha_N=alpha_N)
    chi_square = chi2(new_fitting_function,y_obs=y_vals,x_vals=x_vals)
    #print(new_fitting_function(x_vals))
    return chi_square

initial_guesses = np.array([np.log10(27),-2,1.5])
results = scpo.minimize(minimized_function,initial_guesses)
print(results)
#print(y_vals)
#print(fitting_function(x_vals))
#new_fitting_function = lambda r: fitting_function(r, C=np.exp(results.x[0]),alpha_M=results.x[1],alpha_N=results.x[2])
#print(chi2(new_fitting_function,y_obs=y_vals,x_vals=x_vals))
#print(np.abs(y_vals-new_fitting_function(x_vals)))

# %%
C = np.power(10,(results.x[0]))
alpha_M = results.x[1]
alpha_N = results.x[2]

times_destab_x = np.logspace(5,9)
predicted_N15  = np.power(10,(np.log10(C) + alpha_N*np.log10(15)-np.log10(times_destab_x))/(-alpha_M))
predicted_N30  = np.power(10,(np.log10(C) + alpha_N*np.log10(30)-np.log10(times_destab_x))/(-alpha_M))
predicted_N60  = np.power(10,(np.log10(C) + alpha_N*np.log10(60)-np.log10(times_destab_x))/(-alpha_M))

fig, ax = plt.subplots()

ax.plot(times_destab_x,predicted_N15,c='r',label="$M^{"+'{:0.3f}'.format(alpha_M)+"}N^{"+'{:0.3f}'.format(alpha_N)+"}$")
ax.plot(times_destab_x,predicted_N30,c='b')
ax.plot(times_destab_x,predicted_N60,c='g')

ax.set_ylim(0.04*(1.2),0.01/(1.2))
ax.set_xlim(1e5,1e9)

ax.set_yscale('log')
ax.set_xscale('log')

main_f5_tuples  = alro.tuples[3:12]
main_f5_s_ar_ar = s_ar_ar[3:12]

for i,stats_ar in enumerate(main_f5_s_ar_ar):
    t,_,_ = main_f5_tuples[i]
    filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

    if(filename[0] == 'C'):
        filename = '12'+filename[1:]

    ## temp plot
    fig2,ax_dest = plt.subplots(1)

    destab_offset_time = 5e6
    num_masses = 3
    ## Destabilization Times
    dts = alpf.simple_destabilization_plot(ax_dest,stats_ar,'delta_destabilization_time',label='f5.'+filename,c=color,constant=i+1,yrs_to_planetesimals=destab_offset_time)
    for j in range(len(dts)):
        if (dts[j] == np.inf):
            dts[j] = 3102e6+destab_offset_time ## max simulation runtime
    log10dts = np.log10(dts-destab_offset_time)

    row = int(i/num_masses)
    column = i%num_masses
    #if(i >= 6): column += 1

    plt.close(fig2)

    ## Markers
    marker='^'
    if (row == 1):
        marker='D'
    if(row == 2):
        marker='s'

    ## Plotting
    ax.hlines(0.01*np.power(2,column), np.power(10,np.quantile(log10dts,0.2)), np.power(10,np.quantile(log10dts,0.8)), color=(color,0.4), linestyle='-', lw=5,zorder=3)
    ax.hlines(0.01*np.power(2,column), np.power(10,np.min(log10dts)), np.power(10,np.max(log10dts)), color=(color,0.4), linestyle='-', lw=1,zorder=2)
    ax.scatter(np.power(10,np.median(log10dts)), 0.01*np.power(2,column), marker=marker, color=color, s=30, zorder=4) #,label="f5"+filename)
    ax.scatter(np.power(10,log10dts),0.01*np.power(2,column)+0.01*0.05*np.random.normal(0,1,len(log10dts)),
                            marker=marker, color=(color,0.4), s=8, zorder=8, linewidth=1, edgecolor=(color),alpha=0.3)
    #ax.scatter(0,column+row*spacing, marker=marker, color=color, s=30, zorder=4,label="f5."+filename[:-2])

    ll.labelLines(ax.get_lines(),xvals=[3e6])

ax.set_xlabel('time since introduction of planetesimals (yr)')
ax.set_ylabel('frac. mass planetesimals')
plt.show()

# %%
C = np.power(10,(results.x[0]))
alpha_M = results.x[1]
alpha_N = results.x[2]

times_destab_x = np.logspace(5,np.log10(3e9))
predicted_M001  = np.power(10,(np.log10(C) + alpha_M*np.log10(0.01)-np.log10(times_destab_x))/(-alpha_N))
predicted_M002  = np.power(10,(np.log10(C) + alpha_M*np.log10(0.02)-np.log10(times_destab_x))/(-alpha_N))
predicted_M004  = np.power(10,(np.log10(C) + alpha_M*np.log10(0.04)-np.log10(times_destab_x))/(-alpha_N))

### FIGURE 3
## Adapted from https://matplotlib.org/stable/gallery/subplots_axes_and_figures/subplots_demo.html
num_suites = 9
num_masses = 3
num_plnums = num_suites/num_masses

fig_dest_line = plt.figure(dpi=600)
gs = fig_dest_line.add_gridspec(num_masses, hspace=0)
axs_dest_line = gs.subplots(sharex=True, sharey=False)
for i,stats_ar in enumerate(main_f5_s_ar_ar):
    t,_,_ = main_f5_tuples[i]
    filename,filepath,stats_folder,num_to_load,min_t,verbose,color = t

    if(filename[0] == 'C'):
        filename = '12'+filename[1:]

    ## temp plot
    fig,ax_dest = plt.subplots(1)

    ## Destabilization Times
    dts = alpf.simple_destabilization_plot(ax_dest,stats_ar,'delta_destabilization_time',label='f5.'+filename,c=color,constant=i+1,yrs_to_planetesimals=destab_offset_time)
    for j in range(len(dts)):
        if (dts[j] == np.inf):
            dts[j] = 3102e6+destab_offset_time ## max simulation runtime
    log10dts = np.log10(dts-destab_offset_time)

    row = int(i/num_masses)
    column = i%num_masses
    #if(i >= 6): column += 1

    plt.close(fig)

    ## Markers
    marker='^'
    if (row == 1):
        marker='D'
    if(row == 2):
        marker='s'

    spacing_constant = 0.7
    spacing = spacing_constant/num_plnums

    ## Plotting
    axs_dest_line[column].hlines(column+row*spacing, np.power(10,np.quantile(log10dts,0.2)), np.power(10,np.quantile(log10dts,0.8)), color=(color,0.4), linestyle='-', lw=5,zorder=3)
    axs_dest_line[column].hlines(column+row*spacing, np.power(10,np.min(log10dts)), np.power(10,np.max(log10dts)), color=(color,0.4), linestyle='-', lw=1,zorder=2)
    axs_dest_line[column].scatter(np.power(10,np.median(log10dts)), column+row*spacing, marker=marker, color=color, s=30, zorder=4) #,label="f5"+filename)
    axs_dest_line[column].scatter(np.power(10,log10dts),np.ones(len(log10dts))*column+(row+0.5+0.05*np.random.normal(0,1,len(log10dts)))*spacing,
                            marker=marker, color=(color,0.4), s=8, zorder=8, linewidth=1, edgecolor=(color),alpha=0.3)
    axs_dest_line[0].scatter(0,column+row*spacing, marker=marker, color=color, s=30, zorder=4,label="f5."+filename[:-2])
    #axs_dest_line[column].text(1e5,column+row*spacing,str(column+row*spacing))

    ## Value Labeling
    text=False
    text_string = " Myr"
    text_string = ""
    if(text):
        axs_dest_line[column].text(np.quantile(log10dts,0.2),column+row*spacing,'{:03.1f}'.format(np.power(10,np.quantile(log10dts,0.2))/1e6)+text_string,
            ha='right',va='center',color=color)
        axs_dest_line[column].text(np.quantile(log10dts,0.8),column+row*spacing,'{:03.1f}'.format(np.power(10,np.quantile(log10dts,0.8))/1e6)+text_string,
            ha='left',va='center',color=color)

    ## Adapted from https://matplotlib.org/stable/gallery/subplots_axes_and_figures/subplots_demo.html
    for ax in axs_dest_line:
        ax.label_outer()

axs_dest_line[0].plot(times_destab_x,spacing*np.log2(predicted_M001/15)+0,c='darkgrey')
axs_dest_line[1].plot(times_destab_x,spacing*np.log2(predicted_M002/15)+1,c='dimgrey')
axs_dest_line[2].plot(times_destab_x,spacing*np.log2(predicted_M004/15)+2,c='k')

axs_dest_line[0].legend(loc='upper left', bbox_to_anchor=(1.0, 1.0))
for i,ax_dest_line in enumerate(axs_dest_line):
    ax_dest_line.set_ylim(-0.1+i,0.7+i)
    ax_dest_line.set_xlim(1e5,3e9)
    ax_dest_line.set_xscale('log')
#    ax_dest_line.xaxis.set_major_locator(mpl.ticker.MultipleLocator(1.0))
#    ax_dest_line.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.1))
    ax_dest_line.tick_params(left=False,labelleft=False)
#    ax_dest_line.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(label10))
axs_dest_line[0].set_ylabel("1%")
axs_dest_line[1].set_ylabel("2%")
axs_dest_line[2].set_ylabel("4%")
axs_dest_line[-1].set_xlabel("time from introduction of planetesimals to destabilization (yr)")
fig_dest_line.set_size_inches(8,3.5)
fig_dest_line.tight_layout()
fig_dest_line.text(0.01,0.5,"total planetesimal mass / total planet mass",ha='center',va='center',rotation=90)
plt.show()
#alplot.save_plot(fig_dest_line,"../exps/"+"fig_final"+"/",filetype="fig03_",svg=False,dpi=300)

# %%

## FIDUCIAL N_EJECTION FOR 4.4
data = np.loadtxt("stats/fiducial_n_ejection.txt")
N_ej = np.log10(data[:,1].T)
t_ej = np.log10(data[:,0].T)

print(np.median(t_ej),np.mean(t_ej),np.std(t_ej))
print(np.median(N_ej),np.mean(N_ej),np.std(N_ej))

print("   ")

data = np.loadtxt("stats/fiducial_all_n_ejection.txt")
N_ej = np.log10(data[:,1].T)
t_ej = np.log10(data[:,0].T)

print(np.median(t_ej),np.mean(t_ej),np.std(t_ej))
print(np.median(N_ej),np.mean(N_ej),np.std(N_ej))
# %%

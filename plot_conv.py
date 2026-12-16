#
#   plot_conv                      
#                               
#   Script to plot convergence history of a run executed using the 4A2 solver
#
#   Change to the directory you want to execute the script within and execute 
#   with "python path_to_script/plot_conv.py casename"

# Import modules and functions
from routines import *
import pandas as pd

def main():

    # Construct full filenames to read the guess data
    filename = 'conv_' + sys.argv[-1] + '.csv'

    # Read the history from file
    l = read_conv(filename)

    # Open figure window for all residual data
    plt.figure(figsize=[9.6,7.2]); ax = plt.axes(); cols = gen_cols();
    ax.set_xlabel('Iteration'); ax.set_ylabel('Residual');

    # Set y-axis as a log scale and turn on the gridlines
    ax.set_yscale('log'); ax.tick_params(direction='in',which='both');     
    ax.grid(linestyle='-',color=[0.6,0.6,0.6],linewidth=0.5)
    ax.grid(linestyle='-',color=[0.8,0.8,0.8],linewidth=0.5,which='minor',
        axis='y')

    # 2x4 nested list of residuals and names for legend
    fieldnames = [['dro_max'],['dro_avg']]
    # fieldnames = [['dro_max', 'droe_max', 'drovx_max', 'drovy_max'],
    #     ['dro_avg', 'droe_avg', 'drovx_avg', 'drovy_avg']]
    colnames = ['dro', 'droe', 'drovx', 'drovy']
    cols = [
    'nstep', 'n',
    'dro_avg', 'droe_avg', 'drovx_avg', 'drovy_avg',
    'dro_max', 'droe_max', 'drovx_max', 'drovy_max']
    df = pd.read_csv(filename,sep=r'\s+',names=cols)
    labels = ['dro', 'droe', 'drovx', 'drovy']
    colors = plt.cm.tab10(np.linspace(0, 1, 5))

    # # Plot the residuals changing with time
    # for m in range(len(fieldnames)):
    #     for n,name in enumerate(fieldnames[m]):
    #         ax.scatter(l['nstep'],l[name],color=cols[n,:])

    # # Add the legend for colours which are shared for max and average residuals
    # ax.legend(colnames)

    # # Show all the plots
    # plt.show()
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True)
    for n_val, group in df.groupby('n'):
        fig.suptitle('Density Residuals')

        for m, title in enumerate(['Max Residuals', 'Average Residuals']):
            ax = axes[m]
            for idx, col_name in enumerate(fieldnames[m]):
                ax.plot(
                    group['nstep'],
                    group[col_name],
                    marker='o',
                    markersize=3,
                    color=colors[n_val-1],
                    label=str(n_val)
                )
            ax.set_yscale('log')  # Residuals are typically viewed on a log scale
            # ax.set_title(title)
            ax.set_xlabel('Iteration')
            ax.set_ylabel('Residual')
            ax.grid(True, which='both', linestyle='--', alpha=0.5)
            ax.legend()

    plt.show()

    
main()



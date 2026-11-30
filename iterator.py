import subprocess as sp
import time
import numpy as np
from routines import read_case, read_conv
import matplotlib.pyplot as plt

def set_input(case, iterations, ni, nj, cfl, smoothing):
    input_file = open("input_"+case+".txt","r")
    input_text = input_file.readlines()
    input_text[2] = str(cfl)+"00 "+str(smoothing)+"00 0.000100\n"
    input_text[3] = str(iterations) + "\n"
    input_text[4] = str(ni) + " " + str(nj) + "\n"
    input_file = open("input_"+case+".txt","w")
    input_file.writelines(input_text)
    input_file.close()

def find_runtime(case):
    start_time = time.perf_counter()
    sp.run("solver.exe", input=case, text=True)
    end_time = time.perf_counter()
    return end_time-start_time

def plot_runtimes(case, prop):
    cfls = np.linspace(0.1, 0.5, 10)
    smoothings = np.linspace(0.2, 1.0, 10)
    mesh_multipliers = np.linspace(1, 3, 10)
    meshes = []
    for n in mesh_multipliers:
        meshes.append([int(53*n), int(37*n)])
    base_iterations = 10000

    dro_avg = []
    dro_max = []
    if prop == "cfl":
        cfl_runtimes = []
        nsteps = []
        for n in range(len(cfls)):
            set_input(case, base_iterations, meshes[0][0], meshes[0][1], cfls[n], smoothings[0])
            runtime = find_runtime(case)
            conv = read_conv("conv_"+case+".csv")
            dro_avg.append(conv['dro_avg'])
            dro_max.append(conv['dro_max'])
            nsteps.append(conv['nstep'])
            cfl_runtimes.append(runtime)
        for n in range(len(cfls)):
            plt.plot(nsteps[n],dro_avg[n])
        plt.legend([np.round(n,3) for n in cfls], title='CFL number')
        plt.ylabel('Average density residual')
        plt.xlabel('Iteration')
        plt.show()

    elif prop == "smoothing":
        smoothing_runtimes = []
        nsteps = []
        for n in range(len(smoothings)):
            set_input(case, base_iterations, meshes[0][0], meshes[0][1], cfls[0], smoothings[n])
            runtime = find_runtime(case)
            conv = read_conv("conv_"+case+".csv")
            dro_avg.append(conv['dro_avg'])
            dro_max.append(conv['dro_max'])
            nsteps.append(conv['nstep'])
            smoothing_runtimes.append(runtime)
        for n in range(len(smoothings)):
            plt.plot(nsteps[n],dro_avg[n])
        plt.legend([np.round(n,3) for n in smoothings], title='Smoothing factor')
        plt.ylabel('Average density residual')
        plt.xlabel('Iteration')
        plt.show()

    elif prop == "mesh":
        mesh_runtimes = []
        nsteps = []
        for n in range(len(meshes)):
            set_input(case, base_iterations, meshes[n][0], meshes[n][1], cfls[0], smoothings[0])
            runtime = find_runtime(case)
            conv = read_conv("conv_"+case+".csv")
            dro_avg.append(conv['dro_avg'])
            dro_max.append(conv['dro_max'])
            nsteps.append(conv['nstep'])
            mesh_runtimes.append(runtime)
        for n in range(len(meshes)):
            plt.plot(nsteps[n],dro_avg[n])
        plt.legend([mesh[0] for mesh in meshes], title='Number of cells in x direction')
        plt.ylabel('Average density residual')
        plt.xlabel('Iteration')
        plt.show()

# outname = 'out_final_' + case + '.bin'
# g = read_case(outname)
# # want dro to track stability and accuracy

# set_input("bump", 5000, 53, 37)

case = "bump"
# plot_runtimes(case, "smoothing")
plotable = [1,0.39,
0.9,0.36,
0.8,0.31,
0.7,0.27,
0.6,0.22,
0.5,0.18,
0.4,0.13,
0.3,0.09,
0.2,0.05,
0.1,0.02]
x=[]
y=[]
for n in range(len(plotable)//2):
    x.append(plotable[n*2])
    y.append(plotable[n*2+1])

plt.plot(x,y)
plt.xlabel("CFL number")
plt.ylabel("Smoothing factor")
plt.show()
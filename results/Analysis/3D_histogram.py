import matplotlib.pyplot as plt
import numpy as np

def mean(x):
    return np.sum(x)/len(x)


paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_3_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_4_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_5_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/"] 
lenght=['$l=10cm$', '$l=20cm$', '$l=30cm$', '$l=40cm$', '$l=50cm$', '$l=60cm$', '$l=70cm$', '$l=80cm$', '$l=90cm$', 'l=100cm']
l_float = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
fig = plt.figure(figsize=(9,7))
ax = fig.add_subplot(projection='3d')
file = "criticality_of_process"


for i in range(0, len(paths)):
    filename = paths[i]+file
    data = np.loadtxt(filename, skiprows=1)
    x = data[:,0]
    print( '%.3f' % mean(x), l_float[i])
    hist, xedges= np.histogram(x, bins=20, range=[0, 1])
    bin_centers = 0.5 * (xedges[:-1] + xedges[1:])
    z = np.full_like(x, l_float[i])
    ax.bar(bin_centers, hist,  zs=l_float[i], zdir='y', alpha=0.8, width=0.05, label=f'Length = {lenght[i]}')

ax.set_xlabel('Criticality')
ax.set_ylabel('Counts')
ax.set_zlabel('$l(cm)$')
ax.legend(loc='upper left', bbox_to_anchor=(1.05, 1.1), fontsize=8)
plt.show()


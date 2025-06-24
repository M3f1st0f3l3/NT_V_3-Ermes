import matplotlib.pyplot as plt 
import numpy as np 

directory = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/'
file = "decay_data"
counter = 5 
directory_plus_files = directory + file
data = np.loadtxt(directory_plus_files)
Th_232 = data[:, 0]
Th_233 = data[:, 1]
Pa_233 = data[:, 2]
U_233 = data[:, 3]
Time = data[:, 6]/86400

plt.plot(Time, Pa_233, c='b', label='$^{233}Pa$', lw=0.9)
plt.plot(Time, U_233, c='g', label='$^{233}U$', lw=0.9)
plt.xlabel('T(days)')
plt.ylabel('N(t)')
plt.legend()
plt.savefig(f"{counter}_printed_decays", dpi=300)
plt.show()
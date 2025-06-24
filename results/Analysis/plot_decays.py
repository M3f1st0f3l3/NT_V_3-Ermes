import matplotlib.pyplot as plt 
import numpy as np 

#directory = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/'
#files = ['run_1_040225/decay_data','run_2_040225/decay_data']
File= "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/decay_data" 

data = np.loadtxt(File)
#Th_232 = data[:, 0]
Th_233 = data[:, 1]
Pa_233 = data[:, 2]
U_233 = data[:, 3]
Time = data[:, 6]/(86400)

"""plt.plot(Time, U_233, c='g', label='$^{233}U$', lw=0.9)
plt.plot(Time, Pa_233, c='b', label='$^{233}Pa$', lw=0.9)
plt.xlabel('t(years)')
plt.ylabel('N(t)')
#plt.yscale('log')
#plt.ylim(1e21, 1e22)
plt.xlim(0, 45)
plt.legend()
plt.savefig("decay_10years_mixed_pace", dpi=300)
plt.show()"""

plt.plot(Time, Th_233, c='g', label='$^{233}Th$ $l=100cm$', lw=0.9)
plt.xlim(0,15)
plt.ylabel('N(t)')
plt.xlabel('t(days)')
plt.yscale('log')
plt.legend()
plt.savefig("233Th_printed_decays", dpi=300)
plt.show()
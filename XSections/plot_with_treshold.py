import numpy as np
import matplotlib.pyplot as plt

file = "Up_232Th_abs_X_sections.txt"
data = np.loadtxt(file, skiprows=1)
cross_sec = data[:,1]
energy = data[:,0]

cross_sec_w_tresh = []
energy_w_tresh = []

for i in range(0, len(cross_sec)-1):
    if energy[i] >= 1e5:
        cross_sec_w_tresh.append(cross_sec[i])
        energy_w_tresh.append(energy[i])


plt.plot(energy_w_tresh,cross_sec_w_tresh )
plt.xscale("log")
plt.title(r"Cross section of $n(^{232}Th,^{233}Th)\gamma$")
plt.xlabel(r"E(eV)")
plt.ylabel(r"$\sigma$")
plt.savefig("n232Th_abs")
plt.show()

file = "Up_233U_fis_X_sections.txt"
data = np.loadtxt(file, skiprows=1)
cross_sec = data[:,1]
energy = data[:,0]

cross_sec_w_tresh = []
energy_w_tresh = []

for i in range(0, len(cross_sec)-1):
    if energy[i] >= 1e5:
        cross_sec_w_tresh.append(cross_sec[i])
        energy_w_tresh.append(energy[i])

plt.plot(energy_w_tresh,cross_sec_w_tresh )
plt.xscale("log")
plt.title(r"Cross section of $n(^{233}U,fis)$")
plt.xlabel(r"E(eV)")
plt.ylabel(r"$\sigma$")
plt.savefig("n233Th_fis")
plt.show()




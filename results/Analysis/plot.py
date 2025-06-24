import matplotlib.pyplot as plt 
import numpy as np 

file = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/Analysis/file_to_analyze'

data = np.loadtxt(file, skiprows=1)

P_leak = data[:, 1]
lenght = data[:, 8]
ratio  = data[:, 13]

figure = plt.figure(layout='constrained')
ax_array = figure.subplots(1,2, squeeze=False)

ax_array[0,0].plot(lenght, P_leak, label = '$P_{leak}$ - $l$')
ax_array[0,0].set_ylabel('$P_{leak}$')
ax_array[0,0].set_xlabel('$l(cm)$')
ax_array[0,1].plot(ratio, P_leak, label = '$P_{leak}$ - $l/r$')
ax_array[0,1].set_ylabel('$P_{leak}$')
ax_array[0,1].set_xlabel('$ratio$')

plt.legend()
plt.show()

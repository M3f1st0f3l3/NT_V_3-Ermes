import matplotlib.pyplot as plt
import numpy as np


file = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/criticality_of_process"
second_file = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/Analysis/centers_histogram"
x = np.loadtxt(file, skiprows=1)
k = x[:,0]
data = np.loadtxt(second_file)
critic = data[:, 0]
counts = data[:, 1]

plt.hist(k, 20)
plt.xlabel("k")
plt.ylabel("counts")
plt.scatter(critic, counts, c='r')
plt.plot(critic, counts, c ='r')

plt.show()
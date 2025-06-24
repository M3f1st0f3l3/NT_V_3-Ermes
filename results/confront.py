import numpy as np
import matplotlib.pyplot as plt


# Define files to confront

directory = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2/results/"
file_1 = directory + "111124_N1e15_E2dot5MeV_S0dot1E_r10cm_l30cm/decay_data"
file_2 = directory + "211124_E5dot0keV_S0dot1E_r10l30cm_ThO2/decay_data"

data_1 = np.loadtxt(file_1, usecols=[2, 3, 5])
data_2 = np.loadtxt(file_2,usecols=[2, 3, 5])

Pa_233_1dot5_MeV = data_1[:, 0]
U_233_1dot5_MeV = data_1[:, 1]
Time = data_1[:, 2]/86400  # in days
Pa_233_2dot5_MeV = data_2[:, 0]
U_233_2dot5_MeV = data_2[:, 1]
# Plotting
plt.figure(figsize=(10, 6))
plt.plot(Time, Pa_233_1dot5_MeV, label="Pa-233 at 2.5 MeV pure Th")
plt.plot(Time, Pa_233_2dot5_MeV, label="Pa-233 at 2.5 MeV Th$O_2$")
plt.plot(Time, U_233_1dot5_MeV, label="U-233 at 2.5 MeV pure Th", linestyle='--')
plt.plot(Time, U_233_2dot5_MeV, label="U-233 at 2.5 MeV Th$O_2$", linestyle='--')

plt.xlabel("Time (days)")
plt.ylabel("Concentration")
plt.title("Decay of Pa-233 and Th-233 over time at different energies")
plt.legend()
plt.grid(True)

plt.show()

import matplotlib.pyplot as plt
import numpy as np


path = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/XSections/"
prefixes = ["Up_16o_", "Up_232Th_", "Up_233Th_", "Up_233Pa_", "Up_233U_"]
kind_of_reactions = ["abs_", "fis_", "el_"]
ending = "X_sections.txt"

files = []
cross_sections = []
energies = []

for i in prefixes:
    for j in kind_of_reactions:
        file_name = path + i + j + ending 
        files.append(file_name)


for i in files:
    data = np.loadtxt(i, skiprows=1)
    x = data[:, 0]
    y = data[:, 1]
    energies.append(x)
    cross_sections.append(y)


figure = plt.figure(layout='constrained')
ax_array = figure.subplots(5,3, squeeze=False)

"""ax_array[0,0].plot(energies[0], cross_sections[0])
ax_array[0,1].plot(energies[1], cross_sections[1])
ax_array[0,2].plot(energies[2], cross_sections[2])
ax_array[1,0].plot(energies[3], cross_sections[3])
ax_array[1,1].plot(energies[4], cross_sections[4])
ax_array[1,2].plot(energies[5], cross_sections[5])
ax_array[2,0].plot(energies[6], cross_sections[6])
ax_array[2,1].plot(energies[7], cross_sections[7])
ax_array[2,2].plot(energies[8], cross_sections[8])
ax_array[3,0].plot(energies[9], cross_sections[9])
ax_array[3,1].plot(energies[10], cross_sections[10])
ax_array[3,2].plot(energies[11], cross_sections[11])
ax_array[4,0].plot(energies[12], cross_sections[12])
ax_array[4,1].plot(energies[13], cross_sections[13])
ax_array[4,2].plot(energies[14], cross_sections[14])"""

# Loop over subplots to plot and set logarithmic scale
for idx, ax in enumerate(ax_array.flat):
    if idx < len(energies):  # Ensure we do not exceed available data
        ax.plot(energies[idx], cross_sections[idx])
        ax.set_xscale('log')  # Set x-axis to logarithmic scale


plt.show()








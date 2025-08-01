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


# Loop over subplots to plot and set logarithmic scale
for idx, ax in enumerate(ax_array.flat):
    if idx < len(energies):  # Ensure we do not exceed available data
        ax.plot(energies[idx], cross_sections[idx])
        ax.set_xscale('log')  # Set x-axis to logarithmic scale


plt.show()








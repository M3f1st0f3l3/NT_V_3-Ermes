import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d, CubicSpline

# Load data from the file
filename = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2/Neutron-Yield/neutron_yield_233U_formatted'
energies, neutron_yields = [], []

with open(filename, 'r') as f:
    for line in f:
        values = line.split()
        if len(values) == 2:
            energy, neutron_yield = map(float, values)
            energies.append(energy)
            neutron_yields.append(neutron_yield)

# Convert lists to numpy arrays for easier handling
energies = np.array(energies)
neutron_yields = np.array(neutron_yields)

# Sort the data by energy to ensure increasing order
sorted_indices = np.argsort(energies)
energies = energies[sorted_indices]
neutron_yields = neutron_yields[sorted_indices]

# Remove duplicate energy values
unique_energies, unique_indices = np.unique(energies, return_index=True)
unique_neutron_yields = neutron_yields[unique_indices]

print("unique_energies:", unique_energies)
print("unique_neutron_yields:", unique_neutron_yields)

# Linear interpolation
linear_interp = interp1d(unique_energies, unique_neutron_yields, kind='linear', fill_value="extrapolate")

# Cubic interpolation (spline)
cubic_interp = CubicSpline(unique_energies, unique_neutron_yields)

# Define a range of energy values for interpolation
energy_fine = np.linspace(min(unique_energies), max(unique_energies), 100)

# Perform interpolations
neutron_yield_linear = linear_interp(energy_fine)
neutron_yield_cubic = cubic_interp(energy_fine)

# Plotting
plt.figure(figsize=(10, 6))
plt.plot(unique_energies, unique_neutron_yields, 'o', label='Experimental Data', markersize=4)
plt.plot(energy_fine, neutron_yield_linear, '-', label='Linear Interpolation', linewidth=1.5)
#plt.plot(energy_fine, neutron_yield_cubic, '--', label='Cubic Spline Interpolation', linewidth=1.5)

# Add labels and legend
plt.xlabel('Energy (eV)')
plt.ylabel('Neutron Yield')
plt.title('Neutron yield of  $^{233}U$')
plt.legend()
plt.grid(True)

# Show plot
plt.show()

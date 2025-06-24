import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d, CubicSpline

# Load data from the file
filename = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2/XSections/Up_233U_el_X_sections.txt'
energies, cross_sections, errors = [], [], []

with open(filename, 'r') as f:
    next(f)  # Skip header
    for line in f:
        values = line.split()
        if len(values) == 3:
            energy, cross_section, error = map(float, values)
            energies.append(energy)
            cross_sections.append(cross_section)
            errors.append(error)

# Convert lists to numpy arrays for easier handling
energies = np.array(energies)
cross_sections = np.array(cross_sections)

# Sort the data by energy to ensure increasing order
sorted_indices = np.argsort(energies)
energies = energies[sorted_indices]
cross_sections = cross_sections[sorted_indices]

# Remove duplicate energy values
unique_energies, unique_indices = np.unique(energies, return_index=True)
unique_cross_sections = cross_sections[unique_indices]

# Linear interpolation
linear_interp = interp1d(unique_energies, unique_cross_sections, kind='linear', fill_value="extrapolate")

# Cubic interpolation (spline)
cubic_interp = CubicSpline(unique_energies, unique_cross_sections)

# Define a range of energy values for interpolation
energy_fine = np.linspace(min(unique_energies), max(unique_energies), 1000)

# Perform interpolations
cross_section_linear = linear_interp(energy_fine)
cross_section_cubic = cubic_interp(energy_fine)

# Plotting
plt.figure(figsize=(10, 6))
plt.plot(unique_energies, unique_cross_sections, 'o', label='Original Data', markersize=4)
plt.plot(energy_fine, cross_section_linear, '-', label='Linear Interpolation', linewidth=1.5)
plt.plot(energy_fine, cross_section_cubic, '--', label='Cubic Spline Interpolation', linewidth=1.5)

# Add labels and legend
plt.xlabel('Energy (eV)')
plt.ylabel('Cross Section (b)')
plt.title('Comparison of Interpolation Methods for Cross Section Data')
plt.legend()
plt.grid(True)

# Show plot
plt.show()

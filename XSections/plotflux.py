import numpy as np
import matplotlib.pyplot as plt

file_1 = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/XSections/Up_233Pa_abs_X_sections.txt'
file_2 = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/XSections/Up_233Pa_fis_X_sections.txt'

decay_time = 26.975*86400

dataset_1 = np.loadtxt(file_1, float, skiprows=1)
energies_1 = dataset_1[:,0]
sigmas_1 = dataset_1[:,1]
errors = dataset_1[:,2]

dataset_2 = np.loadtxt(file_2, float, skiprows=1)
energies_2 = dataset_2[:,0]
sigmas_2 = dataset_2[:,1]

#convert all the cross sections from barns to cm^2 

sigmas_1 = sigmas_1*(1/np.pow(10, 24))
flux_1 = 1/sigmas_1
flux_1 = flux_1*(1/decay_time)

sigmas_2 = sigmas_2*(1/np.pow(10, 24))
flux_2 = 1/sigmas_2
flux_2 = flux_2*(1/decay_time)

thermal_flux_1 = np.array
thermal_flux_2 = np.array

for i  in range(len(flux_1) ):
    if (energies_1[i] == 0.0253 ):
        thermal_flux_1 = np.append(flux_1[i], [1])
    if (energies_1[i] > 0.0253 ):
        break


for i  in range(len(flux_2)):
    if (energies_2[i] == 0.0253 ):
        thermal_flux_2 = np.append(flux_2[i], [1])
    if (energies_2[i] > 0.0253 ):
        break


print( 'Maximum fast neutron flux :', flux_1.max() + flux_2[150:].max())
print( 'Maximum thermal neutron flux: ', thermal_flux_1[0] + thermal_flux_2[0] )

plt.plot(energies_1, flux_1, label='Radiative capture flux')
plt.plot(energies_2, flux_2, label='Fission flux')
plt.yscale('log')
plt.legend()
plt.show()
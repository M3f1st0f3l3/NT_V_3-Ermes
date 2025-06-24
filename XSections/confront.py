import numpy as np
import matplotlib.pyplot as plt

x = np.loadtxt('/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/XSections/reaction_rates_233U_to_233Th')
rate = x[:, 0]
reference_energies = x[:, 1]
second_rate = x[:, 2]

# Plot results
plt.plot(reference_energies, rate, label=r"$r=\sigma_c(^{232}Th)/(\sigma_c(^{233}U) + \sigma_f(^{233}U))$")  # Adjust length to match rate
plt.plot(reference_energies, second_rate, label=r"$r_1=\sigma_c(^{233}U)/\sigma_f(^{233}U)$" )
plt.grid(True)
plt.ylabel("Rate")
plt.xlabel("Reference Energies intervals")
plt.legend()
plt.show()


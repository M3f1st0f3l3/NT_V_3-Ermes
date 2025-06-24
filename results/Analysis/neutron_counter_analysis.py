import matplotlib.pyplot as plt
import numpy as np

directory = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/'
files = ['run_1_210125/neutron_counter','run_2_210125/neutron_counter','run_1_220125/neutron_counter', 'run_1_230125/neutron_counter', 'run_2_230125/neutron_counter']
    

def mean(array):
    n = np.size(array)
    if n != 0:
        return sum(array)/n
    else:
        return 0


eV_to_J_conv = 1.60218e-19
counter = 1
for i in files:
    file_to_read = directory + i
    data = np.loadtxt(file_to_read)
    N_fis = data[:, 0]
    N_leak = data[:, 1]
    N_abs = data[:, 2]
    N_tot = data[:, 3]
    Energy = data[:, 4]

    Frac_fis = sum(N_fis)/sum(N_tot)
    Frac_leak = sum(N_leak)/sum(N_tot)
    Frac_abs = sum(N_abs)/sum(N_tot)
    E_tot = np.sum(np.array(Energy))*eV_to_J_conv
    E_mean = mean(np.array(Energy))*eV_to_J_conv

    print( Frac_fis, Frac_leak, Frac_abs, E_tot, E_mean, f"run {counter}" )
    counter += 1




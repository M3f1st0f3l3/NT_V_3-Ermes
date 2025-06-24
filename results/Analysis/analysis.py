import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def mean(x):
    sum = 0
    counter = len(x)*1.0
    for i in x:
        sum+=i
    return sum/counter


def variance(x):
    M=mean(x)
    S = sum((i-M)**2 for i in x)
    return S


def std_deviation(x):
    n = len(x)*1.0
    return np.sqrt(variance(x)/n)


def array_counter(x,y):
    counter=0
    for i in x:
        counter+=1
        y.append(counter)


def variance_binomial(x, N):
    return np.sqrt(x*(1-x)/N)


#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_3_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_4_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_5_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/"] #used and corrected
#paths =["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_130225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_140225_tesi_DiffR/" ]
#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_160225_tesi_DiffAlpha/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_170225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_180225_tesi_DiffAlpha/"]
paths = ['/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_10years/', '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_10years_2/'] 
print(len(paths))
lenghts = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
radius = [20, 25, 30, 35, 40]
paramet_float = [ 0.05, 0.35, 0.65, 0.95, 1.25 ]
#paramet_float = [0.10, 0.50]
Pabs, sigma_abs = [], []
Pleak, sigma_leak = [], []
Pfis, sigma_fis = [], []
MeV_to_MJ_converter = 1.602176634e-19

np.set_printoptions(precision=6)

#print("$P_{fis}$", "std-dev", "rel-err", "$P_{abs}$", "std-dev", "rel-err", "$P_{leak}$", "std-dev", "rel-err", "E(MJ)", "E_mean(MJ)")
for i in paths:
    file = i + 'neutron_counter'

    data = np.loadtxt(file)
    N_fis = data[:, 0]
    N_leaked = data[:, 1]
    N_abs = data[:, 2]
    N_tot = data[:, 3]
    E_MeV = data[:, 4]

    counts = []

    S = sum(N_tot)
    s_fis = sum(N_fis)
    s_abs = sum(N_abs)
    s_leak = sum(N_leaked)
    P_fis = N_fis
    P_leaked = N_leaked
    P_abs = N_abs
    E_tot_MJ = sum(E_MeV)
    E_tot_MJ = E_tot_MJ*MeV_to_MJ_converter
    E_mean_MJ = mean(E_MeV)
    E_mean_MJ = E_mean_MJ*MeV_to_MJ_converter

    mean_P_fis = sum(P_fis)/S
    #variance_P_fis = variance_binomial(mean_P_fis, S)**2
    std_deviation_P_fis = variance_binomial(mean_P_fis, S)

    Pfis.append(mean_P_fis)
    sigma_fis.append(std_deviation_P_fis)

    mean_P_leaked = sum(P_leaked)/S
    #variance_P_leaked = variance_binomial(mean_P_leaked, S)**2
    std_deviation_P_leaked = variance_binomial(mean_P_leaked, S)

    Pleak.append(mean_P_leaked)
    sigma_leak.append(std_deviation_P_leaked)

    mean_P_abs = sum(P_abs)/S
    #variance_P_abs = variance_binomial(mean_P_abs, S)**2
    std_deviation_P_abs = variance_binomial(mean_P_abs, S)

    Pabs.append(mean_P_abs)
    sigma_abs.append(std_deviation_P_abs)
 
    #print( mean_P_fis,  std_deviation_P_fis, (std_deviation_P_fis/mean_P_fis),  mean_P_abs, std_deviation_P_abs, (std_deviation_P_abs/mean_P_abs),
    #mean_P_leaked, std_deviation_P_leaked, (std_deviation_P_leaked/mean_P_leaked), E_tot_MJ, E_mean_MJ)
    #print( mean_P_fis,  mean_P_abs, mean_P_leaked, E_tot_MJ, E_mean_MJ)
    print(s_fis, s_abs, s_leak, S)


#plt.rc('xtick', labelsize=20) 
#plt.rc('ytick', labelsize=20)
font = { 'size'   : 18}

plt.rc('font', **font)
"""plt.hist(P_abs/N_tot, 30)
plt.hist(P_fis/N_tot, 30)
plt.hist(P_leaked/N_tot, 30)
#plt.hist(P_abs+P_fis+P_leaked, 100)
bins = 100
counts, bin_edges = np.histogram(P_abs, bins = bins)
centers = (bin_edges[:-1] + bin_edges[1:])/2

plt.scatter(centers, counts)
plt.hist(P_abs, bins)

plt.figure(figsize=(11,7))
plt.xlabel(r'$\alpha$', fontsize=19)
#plt.xlabel('$r(cm)$', fontsize = 19)
plt.ylabel('$P_{fis}$', fontsize=19)
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
plt.scatter(paramet_float, Pfis, s=20, c='b')
plt.errorbar(paramet_float, Pfis, sigma_fis, c='b')
plt.savefig('P_fis_vs_A', dpi=300)

plt.show()

plt.figure(figsize=(12,7))
plt.ylabel('$P_{abs}$', fontsize = 19)
#plt.xlabel('$r(cm)$', fontsize = 19)
plt.xlabel(r'$\alpha$', fontsize=19)
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
plt.scatter( paramet_float, Pabs, s=20, c = 'g')
plt.errorbar( paramet_float, Pabs, sigma_abs, c='g')
plt.savefig('P_abs_vs_A', dpi=300)

plt.show()

plt.figure(figsize=(11,7))
plt.ylabel('$P_{leak}$', fontsize=19)
plt.xlabel(r'$\alpha$', fontsize=19)
#plt.xlabel('$r(cm)$', fontsize = 19)
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
plt.scatter( paramet_float, Pleak, s=20, c = 'red')
plt.errorbar( paramet_float, Pleak, sigma_abs, c='red')
plt.savefig('P_leak_vs_A', dpi=300)

plt.show()"""


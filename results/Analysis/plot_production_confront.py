import matplotlib.pyplot as plt 
import numpy as np 

#directory = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/'
#files = ['run_1_250125/decay_data','run_2_250125/decay_data','run_3_250125/decay_data', 'run_1_260125/decay_data', 'run_2_260125/decay_data', 'run_3_260125/decay_data', 'run_1_270125/decay_data', 'run_2_270125/decay_data', 'run_3_270125/decay_data', 'run_4_270125/decay_data', 'run_5_270125/decay_data']
#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_3_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_4_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_5_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/"]
#paths =["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_130225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_140225_tesi_DiffR/" ]
#paths = [ "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/"]
#files = ['run_1_040225/decay_data', 'run_2_040225/decay_data']
paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_160225_tesi_DiffAlpha/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_170225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_180225_tesi_DiffAlpha/"]
file = "decay_data"

#lenght=['$l=10cm$', '$l=20cm$', '$l=30cm$', '$l=40cm$', '$l=50cm$', '$l=60cm$', '$l=70cm$', '$l=80cm$', '$l=90cm$', '$l=100cm$']
#lenght=['$l=60cm$','$l=70cm$', '$l=80cm$', '$l=90cm$', 'l=100cm']
#radii = ['$r=20cm$', '$r=25cm$', '$r=30cm$', '$r=35cm$', '$r=40cm$']
parameter = [r'$\alpha =0.05$', r'$\alpha =0.35$', r'$\alpha =0.65$', r'$\alpha =0.95$', r'$\alpha =1.25$']
N_at_t = [2.38761E+19, 9.28E+24]

N_Uranium = []
time = []


for i in paths:
    file_to_read = i + file
    data = np.loadtxt(file_to_read)
    y = data[:, 3]
    x = data[:, 6]
    N_Uranium.append(y)
    time.append(x)

for i in range(0, len(parameter)):
    plt.plot(time[i]/86400, N_Uranium[i], label=parameter[i])
    plt.yscale('log')
    #plt.ylim(5e20, 10e22)
    plt.legend()

plt.xlabel('t(days)')
plt.ylabel('$N(t)$')
plt.savefig('U_various_alpha', dpi=300)
plt.show()
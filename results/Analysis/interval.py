import matplotlib.pyplot as plt
import numpy as np

paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_3_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_4_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_5_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/"]
#paths =["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_130225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_140225_tesi_DiffR/" ]
#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_160225_tesi_DiffAlpha/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_170225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_180225_tesi_DiffAlpha/"]

lenght=['$l=10cm$', '$l=20cm$', '$l=30cm$', '$l=40cm$', '$l=50cm$', '$l=60cm$', '$l=70cm$', '$l=80cm$', '$l=90cm$', '$l=100cm$']

radii = ['$r=20cm$', '$r=25cm$', '$r=30cm$', '$r=35cm$', '$r=40cm$']
alpha = [r'$\alpha=0.05$', r'$\alpha=0.35$', r'$\alpha=0.65$', r'$\alpha=0.95$', r'$\alpha=1.25$']
file = "Interval_Variation"
plt.figure(figsize=(9,6))

for i in range(0, len(paths)):
    filename = paths[i] + file
    data = np.loadtxt(filename)
    I = data[:, 0]
    T = data[:, 6]*0.1
    #print((I[0]-I[len(I)-1])/I[0])
    #plt.plot(T, I, label=f'{alpha[i]}')
    
    plt.plot(T, I, label=f'{lenght[i]}')


font = { 'size'   : 15,
        }

plt.rc('font', **font)
plt.ylabel('$I_{^{232}Th}$', fontsize=19)
plt.xlabel('$t_{beam}(days)$', fontsize=19)
plt.xticks(fontsize=14)  # Change x-axis tick labels size
plt.yticks(fontsize=14)  # Change y-axis tick labels size
#plt.xlabel('$l(cm)$')
#plt.xlabel('$r(cm)$')
plt.legend()
plt.savefig('I_vs_l', dpi=300)
plt.show()
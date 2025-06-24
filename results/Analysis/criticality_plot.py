import matplotlib.pyplot as plt
import numpy as np

def mean(x):
    return np.sum(x)/len(x)


#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_3_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_4_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_5_100225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_110225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_110225_tesi_DiffL/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_120225_tesi_DiffL/"] 
#paths =["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_130225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_120225_tesi_DiffL/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_140225_tesi_DiffR/" ]
paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_160225_tesi_DiffAlpha/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_170225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_180225_tesi_DiffAlpha/"]
#lenght=['$l=10cm$', '$l=20cm$', '$l=30cm$', '$l=40cm$', '$l=50cm$', '$l=60cm$', '$l=70cm$', '$l=80cm$', '$l=90cm$', '$l=100cm$']
radii = ['$r=20cm$', '$r=25cm$', '$r=30cm$', '$r=35cm$', '$r=40cm$']
parameter = [r'$\alpha =0.05$', r'$\alpha =0.35$', r'$\alpha =0.65$', r'$\alpha =0.95$', r'$\alpha =1.25$']
l_float = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
r_float=[20, 25, 30, 35, 40]
paramet_float = [ 0.05, 0.35, 0.65, 0.95, 1.25 ]
file = "criticality_of_process"
mean_K = []
x = []
t = []
for i in range(0, len(paths)):
    filename = paths[i]+file
    data = np.loadtxt(filename, skiprows=1)
    x = data[:,0]
    t = data[:,1]*86400
    print( '%.3f' % mean(x), paramet_float[i])
    mean_K.append(mean(x))


plt.scatter(paramet_float, mean_K, s=15)
plt.plot(paramet_float, mean_K)
#plt.scatter(t,x, s=9, label=f'{lenght[9]}')
#plt.plot(t,x)
plt.ylabel('$k$')
#plt.xlabel('$t_{beam}(s)$')
plt.xlabel(r'$\alpha$')
plt.savefig('K_vs_alpha', dpi = 300)
plt.show()


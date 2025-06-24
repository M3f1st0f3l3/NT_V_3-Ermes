import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit


def unique_indexes(a,b):
    unique_value = -1
    for i in range(0, len(a)):
        if( len(b)==0 ):
            b.append(a[i])
            unique_value = a[i]
        if( len(b) != 0 and unique_value != a[i]):
            b.append(a[i])
            unique_value = a[i]


def mean(x):
    sum = 0;
    for i in range(0, len(x)):
        sum += x[i]
    
    if len(x) == 0:
        return 0
    
    return sum/len(x)


def line(x,a,b):
    np.array(x)
    return a*x+b


#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_160225_tesi_DiffAlpha/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_170225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_180225_tesi_DiffAlpha/"]
#paths = ["/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/"]
#path = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_10years/"
#file = "Interval_Variation"

#alpha = [r'$\alpha=0.05$', r'$\alpha=0.35$', r'$\alpha=0.65$', r'$\alpha=0.95$', r'$\alpha=1.25$']
alpha = r'$\alpha=0.50$'
#filename = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/Analysis/mean_points_1yr_2"
filename = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/Analysis/mean_points_1yr_2"
unique_indexes_arr = []
data = np.loadtxt(filename)
Int_Th = data[:,0]
T = data[:,1]
print(Int_Th[0])
#print(unique_indexes_arr)

"""for j in range(0, len(unique_indexes_arr)):
    array_of_values=[]
    index = 0
    for k in range(index, len(T)):
        if( T[k]==unique_indexes_arr[j]):
            array_of_values.append(Int_Th[k])
        else:
            index = k
    
    array_of_array_tomeans.append(array_of_values)

for i in range(1, len(array_of_array_tomeans)):
    mean_values_per_it.append(mean(array_of_array_tomeans[i])) """

"""for i in range(0, len(paths)):
    filename = paths[i] + file
    uniq_index_arr = []
    data = np.loadtxt(filename)
    I = data[:, 0]
    IT = data[:,6]
    T = data[:, 6]*0.1          
    print((I[0]-I[len(I)-1])/I[0])
    unique_indexes(IT, uniq_index_arr)
    print(len(uniq_index_arr))
    #plt.plot(T, I, label=f'{alpha[i]}')
    for j in range(0, len(uniq_index_arr)):
        array_of_values = []
        for k in range(0, len(IT)):
            if(IT[k]==uniq_index_arr[j]):
                array_of_values.append(I[k])

        array_of_array_tomeans.append(array_of_values)"""

#unique_indexes_arr.append(unique_indexes_arr[len(unique_indexes_arr)-1]+1)

params, cov =  curve_fit(line, T[0:800], Int_Th[0:800] )
#params, cov =  curve_fit(line, T, Int_Th )
params_sec, cov_sec = curve_fit(line, T[801:], Int_Th[801:])
print(params) 
#print(params_sec)
#numpy_arr = np.array(T[0:800])
numpy_arr = np.array(T)
sec_numpy_arr = np.array(T[801:])
fitted_array = line(numpy_arr, params[0], params[1])
sec_fitted_array = line(sec_numpy_arr, params_sec[0], params_sec[1])
"""plt.figure(figsize=(11,7))
plt.plot(T, Int_Th, label='Mean points', c = 'skyblue')
#plt.plot(T, Int_Th, label='Mean points')
#plt.plot(T, fitted_array, '--', c='r', label='linear fit')
#plt.plot(T[0:800], fitted_array, '--', c='r', label='first linear fit')
#plt.plot(T[801:], sec_fitted_array, '--', c='g', label='second linear fit')
plt.ylabel('$I_{^{232}U}$', fontsize = 22 )
plt.xlabel('$t_{beam}(days)$', fontsize = 22 )
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
#plt.xlim(300, 320)
#plt.ylim(0.33050, 0.3308)
#plt.yscale('log')
plt.legend()
plt.savefig('IU_one_year_2',  dpi=300)
plt.show() """

"""""
plt.figure(figsize=(9,7))
plt.plot(T[0:800], Int_Th[0:800], label='Mean points')
plt.plot(T[0:800], fitted_array, '--', c='r', label='first linear fit', lw=1.1)
plt.ylabel('$I_{^{232}Th}$', fontsize = 22 )
plt.xlabel('$t_{beam}(days)$', fontsize = 22 )
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
plt.legend()
plt.savefig('I_one_year_2_first',  dpi=300)
plt.show()

plt.figure(figsize=(9,7))
plt.plot(T[801:], Int_Th[801:], label='Mean points')
plt.plot(T[801:], sec_fitted_array, '--', c='g', label='second linear fit', lw=1.1)
plt.ylabel('$I_{^{232}Th}$', fontsize = 22 )
plt.xlabel('$t_{beam}(days)$', fontsize = 22 )
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
plt.legend()
plt.savefig('I_one_year_2_second',  dpi=300)
plt.show()

mean_square_distance = np.array(Int_Th[0:800]) - fitted_array
#mean_square_distance = np.array(Int_Th) - fitted_array
plt.figure(figsize=(9,7))
plt.hist(abs(mean_square_distance),histtype='step',bins=50, edgecolor='k', alpha= 0.8)
plt.xlabel(r'$d_1=|\bar{y}_{exp}-y_{fit}|$', fontsize = 22)
plt.ylabel('Counts', fontsize = 22 )
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size

plt.savefig('distance_exp_plot_1', dpi=300)
plt.show() """

mean_square_distance = np.array(Int_Th[801:]) - sec_fitted_array
plt.figure(figsize=(12,9))
plt.hist(abs(mean_square_distance),histtype='step',bins=50, edgecolor='k', alpha= 0.8)
plt.xlabel(r'$d_2=|\bar{y}_{exp}-y_{fit}|$', fontsize = 25)
plt.ylabel('Counts', fontsize = 22)
plt.xticks(fontsize=15)  # Change x-axis tick labels size
plt.yticks(fontsize=15)  # Change y-axis tick labels size
plt.savefig('distance_exp_plot_2', dpi=300)
plt.show() 
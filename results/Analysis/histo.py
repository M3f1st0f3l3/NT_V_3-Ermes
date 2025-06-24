import matplotlib.pyplot as plt
import numpy as np
import subprocess

directory = '/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/'
files = ['run_1_210125/log','run_2_210125/log','run_1_220125/log', 'run_1_230125/log', 'run_2_230125/log']
keyword = "Criticality"

counter = 0
for i in files:
    files_plus_path = directory + i
    file = directory + "Analysis/" + "test_plot.txt"
    command_1 = f"cp {files_plus_path} log"
    command_2 = "grep 'Criticality:' log | awk '{print $2}' > test_plot.txt"
    subprocess.run( command_1, shell=True )
    subprocess.run( command_2, shell=True)
    
    file_to_read = "test_plot.txt"
    x = np.loadtxt(file_to_read)
    n = 0
    sum = 0.0 
    for i in x:
        sum += i
        n +=1

    if n != 0:
        sum = sum / n 
    else:
        sum = 0

    print("The mean criticality is ", sum )

    plt.hist(x, 50)
    plt.xlabel("k")
    plt.ylabel("counts")
    plt.savefig(f"{counter}_criticality_histogram", dpi=300)
    plt.show()
    counter +=1
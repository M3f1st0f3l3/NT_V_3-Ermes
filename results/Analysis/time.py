import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

exp_arguments = np.arange(20, 41, 0.1)


parameter = [ 0.05, 0.35, 0.65, 0.95, 1.25 ]
t = [ 34358.8, 32772.8, 34081.2, 37037.2, 32797.9 ]
t_min = []
t.sort()
#parameter.sort()

for i in t:
    t_min.append(i/60.0)

def exp_model(x, a, b):
    return a * np.exp(b * x)

# Fit the exponential model to the data
#params, covariance = curve_fit(exp_model, r, t_min)
#exp_points = params[0]*np.exp(params[1]*exp_arguments)

#print("Fitted parameters (a, b):", params)
plt.scatter(parameter, t_min, label='Experimental points', s=10)
plt.plot(parameter, t_min)
#plt.plot(exp_arguments, exp_points, c='r', label='Exponential fit: $f(r)=ae^{br}$')
plt.legend()
plt.xlabel(r'$\alpha$')
plt.ylabel('t(min)')
plt.savefig('Duration_vs_alpha', dpi=300)

plt.show()
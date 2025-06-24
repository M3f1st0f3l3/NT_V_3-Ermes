import matplotlib.pyplot as plt
import numpy as np

R = [3.93E-20,
2.03E-17,
2.04E-17,
6.31E-18,
9.01E-18]

alpha = [0.05,
0.35,
0.65,
0.95,
1.25]

plt.scatter(alpha, R)
plt.xlabel(r'$\alpha$')
plt.ylabel('$R=N_{^{234}Pa}/N_{^{233}U}$')

plt.savefig('Poisoning', dpi=300)
plt.show()
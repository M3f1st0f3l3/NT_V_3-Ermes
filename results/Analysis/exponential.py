import numpy as np
import matplotlib.pyplot as plt

def exp_generator( random_Unif, const ):
    return -const*np.log(random_Unif)

points = np.random.uniform(0,1, 10000)
exponential_collection = exp_generator(points, 6)

plt.hist(exponential_collection, 20)
plt.show()
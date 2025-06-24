import numpy as np
from scipy.interpolate import griddata
import matplotlib.pyplot as plt
import os


path = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_130225_tesi_DiffR/"
path_to_save = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/Analysis/"
iteration_data = path + "Iteration_data"
positions = path + "Positions/"
it_data = np.loadtxt(iteration_data)
primary_it = it_data[:,0]
secondary_it = it_data[:,1]

x=[]
y=[]
z=[]

for i in range(0,len(primary_it)):
    first_index = primary_it[i] - 1 ;
    if (secondary_it[i]-1) > 0:
        for j in range(0, int(secondary_it[i]-1)):
            file = positions + "Position_of_fissions_" + str(int(first_index)) + "_" + str(j)
            if os.path.getsize(file):
                data = np.loadtxt(file, ndmin=2)
                x.append( data[:,0] )
                y.append( data[:,1] )
                z.append( data[:,2] )


x = np.hstack(x)
y = np.hstack(y)
z = np.hstack(z)

"""r = []
theta = []

for i in range(0, len(z)):
    r.append(np.sqrt(pow(z[i], 2) + pow(y[i],2)))
    theta.append( 180*np.atan2(y[i],z[i]))



theta_mesh, r_mesh = np.meshgrid(theta[::10], r[::10]) 
x_mesh, y_mesh = np.meshgrid(z[::10], y[::10])

# Interpolate Z values on the grid
z_grid = griddata( (z, y ), x, (x_mesh, y_mesh), method='cubic')

# Create the figure
fig, ax = plt.subplots(figsize=(8, 8))
#ax = fig.add_subplot(111, projection='polar') 
ax = fig.add_subplot(111) 

# Plot the interpolated area as a continuous heatmap
c = ax.contourf(x_mesh, y_mesh, z_grid, levels=100, cmap='plasma')

# Colorbar and Labels
plt.colorbar(c, label='Z Coordinate (Profundity)')
ax.set_title('Continuous Circular Heatmap with Polar Coordinates') """
Rad = 20
l = 90
plt.figure(figsize=(8,6))
plt.scatter( y, z,  s=0.5, label=f'Run with $l={l}cm$' )
"""x_p = [-Rad,Rad]
y_p = [0,0]
p = [l,l]
q = [-Rad, -Rad]
r = [0, l]
s = [Rad,Rad]
plt.plot(y_p, x_p, linestyle='-', c='r')
plt.plot( p, x_p, linestyle='-', c='r')
plt.plot(r, q, linestyle='-', c='r')
plt.plot(r, s, linestyle='-', c='r')"""
plt.xlabel('y(cm)', fontsize = 19)
plt.ylabel('z(cm)', fontsize = 19)
plt.xticks(fontsize = 15)
plt.yticks(fontsize = 15)
plt.legend()

#save the plot
plt.savefig(path_to_save+f'r{Rad}cm_run',dpi=300)
# Show the plot
plt.show()


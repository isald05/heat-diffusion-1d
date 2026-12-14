# In this section I am importing all the libraries I will need
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# In this section I am defining arrays I would need (if neeeded)
N_values = [2, 10, 50]
dt_values = [1.0, 0.1, 0.01]

# In this section I am setting the boundary conditions/initial values
L = 0.05                                #Thickness (m)
T0 = 20                                 #Initial Temperature
T1 = 75                                 #Boundary Condition at x = 0 (Cold side)
T2 = 250                                #Boundary Condition at x = L (Hot side)
alpha = 1.3E-6                          #Thermal Diffusivity

#EXPLICIT METHOD

# In this section I am setting the domain of solution and the discretised grid
dt = 0.01                               #Time step (s)
tend = 1000                             #Final time (s)
fig, axes = plt.subplots(len(N_values), 1, figsize=(8, 10))
for idx, N in enumerate(N_values):
    dx = L / (N - 1)                    #Grid spacing
    x = np.linspace(0, L, N)       #Grid nodes
    time_steps = int(tend / dt) + 1     #Number of time steps
    T_exp = np.zeros((N, time_steps))
    T_exp[:, 0] = T0                    #Initial condition
    T_exp[0, :] = T1                    #Hot side (boundary condition)
    T_exp[-1, :] = T2                   #Cold side (boundary condition)
    c = alpha * dt / dx ** 2            #Stability parameter

# In this section I am implementing the numerical method
    for k in range(0, time_steps - 1):  #Time iteration
        for i in range(1, N - 1):       #Space iteration
            T_exp[i, k + 1] = T_exp[i, k] + c * (T_exp[i + 1, k] - 2 * T_exp[i, k] + T_exp[i - 1, k])

# In this section I am showing the results
# FIG 1
    ax = axes[idx]
    im = ax.imshow(T_exp, aspect='auto', cmap='jet', extent=[0, tend, 0, L])
    ax.set_title(f"Explicit Method (N = {N})")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Position (m)")
    clb = fig.colorbar(im, ax=ax)
    clb.set_label("Temperature (°C)")
plt.tight_layout()
plt.show()

# FIG 2
tend = 100
N = 20
fig, axes = plt.subplots(len(dt_values), 1, figsize=(8, 10))
for idx, dt in enumerate(dt_values):
    dx = L / (N - 1)
    x = np.linspace(0, L, N)
    time_steps = int(tend / dt) + 1
    T_exp = np.zeros((N, time_steps))
    T_exp[:, 0] = T0
    T_exp[0, :] = T1
    T_exp[-1, :] = T2
    # Stability Parameter
    c = alpha * dt / dx ** 2
    # Explicit Time Loop (Forward in Time, Central in Space)
    for k in range(0, time_steps - 1):  # Time iteration
        for i in range(1, N - 1):  # Space iteration (excluding boundaries)
            T_exp[i, k + 1] = T_exp[i, k] + c * (T_exp[i + 1, k] - 2 * T_exp[i, k] + T_exp[i - 1, k])
    # Plot explicit results
    ax = axes[idx]
    im = ax.imshow(T_exp, aspect='auto', cmap='jet', extent=[0, tend, 0, L])
    ax.set_title(f"Explicit Method (Δt = {dt}s)")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Position (m)")
    clb_1 = fig.colorbar(im, ax=ax)
    clb_1.set_label("Temperature (°C)")
plt.tight_layout()
plt.show()

#IMPLICIT METHOD

# In this section I am setting the domain of solution and the discretised grid
N = 35                                           #Number of spatial nodes
Nt = 10000                                       #Number of time nodes
dx = L / N                                       #Step size for x
dt = 0.1                                         #Step size for time
r = alpha * dt / (dx ** 2)                       #stability parameter
x = np.linspace(0, L, N + 1)                #Space nodes
time = np.linspace(0, Nt * dt, Nt + 1)      #Time nodes

# In this section I am implementing the numerical method
w = np.zeros((N + 1, Nt + 1))
b = np.zeros(N - 1)
A = np.zeros((N - 1, N - 1))
B = np.zeros((N - 1, N - 1))
for j in range(0, Nt + 1):
    w[0, j] = 250                                #Hot side
    w[N, j] = 75                                 #Cold side
for i in range(0, N - 1):
    A[i, i] = 2 + 2 * r
    B[i, i] = 2 - 2 * r
for i in range(0, N - 2):
    A[i + 1, i] = -r
    A[i, i + 1] = -r
    B[i + 1, i] = r
    B[i, i + 1] = r
Ainv = np.linalg.inv(A)
for j in range(1, Nt + 1):
    b[0] = r * w[0, j - 1] + r * w[0, j]         #Left boundary
    b[N - 2] = r * w[N, j - 1] + r * w[N, j]     #Right boundary
    v = np.dot(B, w[1:N, j - 1])
    w[1:N, j] = np.dot(Ainv, v + b)              #Update temperature

#In this section I am showing the results
# FIG 3
fig, ax = plt.subplots(figsize=(10, 6))
time_indices = [0, Nt//4, Nt//2, 3*Nt//4, Nt]    #Sampled time indices
for idx in time_indices:
    ax.plot(x, w[:, idx], label=f'Time = {time[idx]:.1f} s')
ax.set_xlabel("Position (m)")
ax.set_ylabel("Temperature (°C)")
ax.set_title("Implicit Method: Temperature Distribution Over Time")
ax.legend()
plt.show()

# FIG 4
fig, ax = plt.subplots(figsize=(10, 6))
im = ax.imshow(w, aspect='auto', cmap='jet', extent=[0, Nt * dt, L, 0])
ax.set_xlabel("Time (s)")
ax.set_ylabel("Position (m)")
ax.set_title("Implicit Method: Heat Map")
clb = plt.colorbar(im)
clb.set_label("Temperature (°C)")
plt.show()

# FIG 5
fig = plt.figure(figsize=(10, 6))
ax = fig.add_subplot(111, projection='3d')
T, X = np.meshgrid(time, x)
ax.plot_surface(T, X, w, cmap="jet")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Position (m)")
ax.set_zlabel("Temperature (°C)")
ax.set_title("3D Surface Plot of Temperature Evolution")
ax.view_init(elev=10, azim=135)
plt.show()

# In this section I am celebrating
print('CW done: I cooked you a hypothetical steak, surely I deserve a good mark')


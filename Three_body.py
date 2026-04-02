import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from scipy.constants import G


# Simulation Constants
# Reference Variables:
# M = mass of Earth
# L = Distance between Earth and Sun: 1AU
# T = sqrt((L^3)/(G*M))
masses = np.array([
    1, 1, 1,
])

positions = np.array([
    [-0.5, 0.0, 0.0],     
    [0.5, 0.0, 0.0],         
    [0.0, 0.0, 1.0],         
])

velocities = np.array([
    [0.0, 0.347111, 0.0],  
    [0.0, -0.36, 0.0],      
    [0.0, 0.0, -0.1],      
])
state_vector = np.append(positions, velocities,axis=0)
DUR = 30 # this is the rescaled time with reference to T
data_per_unit_time = 100
data_point, dT = np.linspace(0, DUR, DUR*data_per_unit_time, retstep=True)

# Visualization Constants:
X = np.zeros((3, len(data_point)))
Y = np.zeros((3, len(data_point)))
Z = np.zeros((3, len(data_point)))

lin_momentum = np.zeros((3, 3, len(data_point)))
lin_momentum_system = np.zeros((3, len(data_point)))


def system_of_ODE(t, state):
    r1, r2, r3 = state[:3]
    dr1_dt, dr2_dt, dr3_dt = state[3:]
    m1, m2, m3 = masses
    ds_dt = [
        dr1_dt, dr2_dt, dr3_dt,    
        m2*(r2 - r1)/(np.linalg.norm(r2-r1)**3) + m3*(r3-r1)/(np.linalg.norm(r3-r1)**3),
        m1*(r1-r2)/(np.linalg.norm(r1-r2)**3) + m3*(r3-r2)/(np.linalg.norm(r3-r2)**3),
        m1*(r1-r3)/(np.linalg.norm(r1-r3)**3) + m2*(r2-r3)/(np.linalg.norm(r2-r3)**3),
            
    ]

    return np.array(ds_dt)

def RK4_solver(func, dt, t0, s):
    f1 = func(t0, s)
    f2 = func(t0+dt/2, s+dt*f1/2)
    f3 = func(t0+dt/2, s+dt*f2/2)
    f4 = func(t0+dt, s+dt*f3)
    return (s + dt*(f1 + 2*f2 + 2*f3 + f4)/6)

for i, t in enumerate(data_point):
    X[:, i], Y[:, i], Z[:, i] = np.transpose(state_vector[:3])
    lin_momentum[:, 0, i] = masses * state_vector[3:, 0]  # masses * vx
    lin_momentum[:, 1, i] = masses * state_vector[3:, 1]  # masses * vy
    lin_momentum[:, 2, i] = masses * state_vector[3:, 2]  # masses * vz
    
    lin_momentum_system[0][i] = np.sum(lin_momentum[:, 0, i])
    lin_momentum_system[1][i] = np.sum(lin_momentum[:, 1, i])
    lin_momentum_system[2][i] = np.sum(lin_momentum[:, 2, i])
    state_vector = RK4_solver(system_of_ODE, dT, t, state_vector)



fig = plt.figure()
fig.set_facecolor('black')
fig.tight_layout()

ax = fig.add_subplot(projection='3d')
ax.set_facecolor('black')
ax.set_axis_off()
ax.set_aspect('equal')

limit = np.percentile(np.abs(np.concatenate((X.ravel(), Y.ravel(), Z.ravel()), axis=0)), 50)
ax.set_xlim(-limit, limit)
ax.set_ylim(-limit, limit)
ax.set_zlim(-limit, limit)

heavenly_obj = [ax.plot([], [], 'o', markersize=(m*10/np.sum(masses))) for m in masses]
trail = [ax.plot([], [], '-', linewidth=0.5) for obj in heavenly_obj]
max_trail_length = 100000
trail_history = [
    [[], [], []],
    [[], [], []],
    [[], [], []],
]

def update(frame):
    ret_states = []
    for i, obj in enumerate(heavenly_obj):
        # Current position
        obj[0].set_data([X[i, frame]], [Y[i, frame]])
        obj[0].set_3d_properties([Z[i, frame]])
        ret_states.append(obj[0])
        
        # Trail history
        trail_history[i][0].append(X[i, frame])
        trail_history[i][1].append(Y[i, frame])
        trail_history[i][2].append(Z[i, frame])
        if(len(trail_history[i][0])>max_trail_length):
            trail_history[i][0].pop(0)
            trail_history[i][1].pop(0)
            trail_history[i][2].pop(0)

        trail[i][0].set_data(trail_history[i][0], trail_history[i][1])
        trail[i][0].set_3d_properties(trail_history[i][2])
        ret_states.append(trail[i][0])

    return ret_states

ani = animation.FuncAnimation(
    fig=fig,
    func=update,
    frames=len(data_point),
    interval=dT*100,
    repeat=False,
    blit=False,
)

fig_phase = plt.figure(figsize=(12, 4))
fig_phase.tight_layout()
ax1 = fig_phase.add_subplot(131)
ax1.plot(data_point, lin_momentum_system[0], linewidth=1.5)
ax1.set_xlabel('T (Dimensionless Time)', fontsize=10)
ax1.set_ylabel('Px', fontsize=10)
ax1.grid(True, alpha=0.3)

ax2 = fig_phase.add_subplot(132)
ax2.plot(data_point, lin_momentum_system[1], linewidth=1.5)
ax2.set_xlabel('T (Dimensionless Time)', fontsize=10)
ax2.set_ylabel('Py', fontsize=10)
ax2.grid(True, alpha=0.3)

ax3 = fig_phase.add_subplot(133)
ax3.plot(data_point, lin_momentum_system[2], linewidth=1.5)
ax3.set_xlabel('T (Dimensionless Time)', fontsize=10)
ax3.set_ylabel('Pz', fontsize=10)
ax3.grid(True, alpha=0.3)

fig_phase.suptitle('System Momentum Conservation', fontsize=12, fontweight='bold')
fig_phase.savefig('momentum_conservation.png', dpi=150, bbox_inches='tight')

plt.show()
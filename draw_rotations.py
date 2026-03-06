import numpy as np
import qutip


b = qutip.Bloch()
b.point_size = [10]
b.point_marker = ['d']

r1 = 0.75 + 0.05
r2 = 0.6 + 0.05
r3 = 0.45 + 0.05

theta1 = np.linspace(np.pi/2, np.pi/2 + np.pi/4, 400)
theta2 = np.linspace(np.pi/2, np.pi/2 + np.pi/2, 800)
theta3 = np.linspace(np.pi/2, 3*np.pi/2, 1600)


# XY plane -- about z (from +x to -x)

x1 = r1 * np.cos(theta1)
y1 = r1 * np.sin(theta1)
z1 = r1 * np.zeros_like(theta1)

x2 = r2 * np.cos(theta2)
y2 = r2 * np.sin(theta2)
z2 = r2 * np.zeros_like(theta2)

x3 = r3 * np.cos(theta3)
y3 = r3 * np.sin(theta3)
z3 = r3 * np.zeros_like(theta3)

x = np.concatenate((x1, x2, x3))
y = np.concatenate((y1, y2, y3))
z = np.concatenate((z1, z2, z3))

b.add_points([x, y, z])


theta1 = np.linspace(0, np.pi/4, 400)
theta2 = np.linspace(0, np.pi/2, 800)
theta3 = np.linspace(0, np.pi, 1600)


#ZY plane -- about x


x1 = r1 * np.zeros_like(theta1)
y1 = -r1 * np.sin(theta1)
z1 = r1 * np.cos(theta1)

x2 = r2 * np.zeros_like(theta2)
y2 = -r2 * np.sin(theta2)
z2 = r2 * np.cos(theta2)

x3 = r3 * np.zeros_like(theta3)
y3 = -r3 * np.sin(theta3)
z3 = r3 * np.cos(theta3)

x = np.concatenate((x1,x2,x3))
y = np.concatenate((y1,y2,y3))
z = np.concatenate((z1,z2,z3))

b.add_points([x, y, z])
b.render()


# XZ plane -- about y (from +x to -x)


x1 = r1 * np.cos(theta1)
y1 = r1 * np.zeros_like(theta1)
z1 = -r1 * np.sin(theta1)

x2 = r2 * np.cos(theta2)
y2 = r2 * np.zeros_like(theta2)
z2 = -r2 * np.sin(theta2)

x3 = r3 * np.cos(theta3)
y3 = r3 * np.zeros_like(theta3)
z3 = -r3 * np.sin(theta3)

x = np.concatenate((x1, x2, x3))
y = np.concatenate((y1, y2, y3))
z = np.concatenate((z1, z2, z3))

b.add_points([x, y, z])






b.zlabel = ['','']
b.xlabel = ['','']
b.ylabel = ['','']

b.render()

b.fig.savefig(f"draw_rotations_output.pdf")
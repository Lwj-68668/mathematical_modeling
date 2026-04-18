# Compute effective obscuration time for Problem 1

from math import sqrt

# Constants
g = 9.8  # m/s^2
vm = 300.0  # missile speed
uav_speed = 120.0  # FY1 speed
R = 10.0  # effective smoke radius
cloud_descent = 3.0  # m/s
t_release = 1.5  # s
t_det_offset = 3.6  # s
t_det = t_release + t_det_offset  # 5.1 s
cloud_active = 20.0  # s

# Points
M0 = (20000.0, 0.0, 2000.0)
F0 = (17800.0, 0.0, 1800.0)
T = (0.0, 200.0, 5.0)  # representative target point

# Utility vector ops
def sub(a,b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def add(a,b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def mul(a, s): return (a[0]*s, a[1]*s, a[2]*s)
def dot(a,b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def norm2(a): return dot(a,a)

# Missile unit direction towards origin
to_origin = (-M0[0], -M0[1], -M0[2])
dist_to_origin = sqrt(norm2(to_origin))
u_m = (to_origin[0]/dist_to_origin, to_origin[1]/dist_to_origin, to_origin[2]/dist_to_origin)
v_m = (u_m[0]*vm, u_m[1]*vm, u_m[2]*vm)

# FY1 velocity (toward decoy along -x, constant altitude)
v_f = (-uav_speed, 0.0, 0.0)

def M(t):
    return add(M0, mul(v_m, t))

def F(t):
    return (F0[0] - uav_speed*t, 0.0, F0[2])

def flare_pos(t):  # valid for t in [t_release, t_det]
    # X(t)=F(tr)+v_f*(t-tr) + 0.5*(-g)*(t-tr)^2 * e_z
    tr = t - t_release
    fx, fy, fz = F(t_release)
    x = fx + v_f[0]*tr
    y = 0.0
    z = fz - 0.5*g*tr*tr
    return (x,y,z)

# Detonation point
C0 = flare_pos(t_det)

def C(t):
    # After detonation, center descends at 3 m/s
    dz = -cloud_descent*(t - t_det)
    return (C0[0], C0[1], C0[2] + dz)

def obscures(t):
    if t < t_det or t > t_det + cloud_active:
        return False
    Mt = M(t)
    Ct = C(t)
    d = sub(T, Mt)
    w = sub(Ct, Mt)
    d2 = norm2(d)
    if d2 == 0.0:
        return False
    s = dot(w, d)/d2
    if s < 0.0 or s > 1.0:
        return False
    # squared distance from Ct to segment
    # equals ||w - s d||^2 when 0<=s<=1
    wx = w[0] - s*d[0]
    wy = w[1] - s*d[1]
    wz = w[2] - s*d[2]
    dist2 = wx*wx + wy*wy + wz*wz
    return dist2 <= R*R

# Scan with coarse step and refine transitions by bisection
t0 = t_det
t1 = t_det + cloud_active
dt = 0.01  # coarse step
times = []
t = t0
prev = obscures(t)
intervals = []
start = None
if prev:
    start = t
while t < t1 - 1e-12:
    t_next = min(t + dt, t1)
    cur = obscures(t_next)
    if cur != prev:
        # find the boundary in [t, t_next] by bisection
        a, b = t, t_next
        fa, fb = prev, cur
        for _ in range(50):
            mid = 0.5*(a+b)
            fm = obscures(mid)
            if fm == fa:
                a, fa = mid, fm
            else:
                b, fb = mid, fm
        boundary = 0.5*(a+b)
        if cur:  # entering
            start = boundary
        else:    # leaving
            intervals.append((start, boundary))
            start = None
    prev = cur
    t = t_next

if prev and start is not None:
    intervals.append((start, t1))

total = sum(b-a for a,b in intervals)

print("Detonation point C0:", C0)
print("Missile velocity v_m:", v_m)
print("Obscuration intervals (s):", intervals)
print("Total effective obscuration duration (s):", total)
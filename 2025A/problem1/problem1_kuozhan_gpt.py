from math import sqrt

# Constants
g = 9.8  # m/s^2
vm = 300.0  # missile speed (m/s)
uav_speed = 120.0  # FY1 speed (m/s)
R = 10.0  # effective smoke radius (m)
cloud_descent = 3.0  # m/s
t_release = 1.5  # s
t_det_offset = 3.6  # s
t_det = t_release + t_det_offset  # 5.1 s
cloud_active = 20.0  # s

# Points
M0 = (20000.0, 0.0, 2000.0)
F0 = (17800.0, 0.0, 1800.0)
O = (0.0, 0.0, 0.0)  # decoy at origin

# Utility vector ops
def sub(a,b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def add(a,b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def mul(a, s): return (a[0]*s, a[1]*s, a[2]*s)
def dot(a,b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def norm2(a): return dot(a,a)

# Missile unit direction towards origin
to_origin = sub(O, M0)
dist_to_origin = sqrt(norm2(to_origin))
u_m = (to_origin[0]/dist_to_origin, to_origin[1]/dist_to_origin, to_origin[2]/dist_to_origin)
v_m = mul(u_m, vm)

# FY1 velocity (toward decoy along -x, constant altitude)
v_f = (-uav_speed, 0.0, 0.0)

def M(t):
    return add(M0, mul(v_m, t))

def F(t):
    return (F0[0] - uav_speed*t, 0.0, F0[2])

def flare_pos(t):  # valid for t in [t_release, t_det]
    tr = t - t_release
    fx, fy, fz = F(t_release)
    x = fx + v_f[0]*tr
    y = 0.0
    z = fz - 0.5*g*tr*tr
    return (x,y,z)

# Detonation point
C0 = flare_pos(t_det)

def C(t):
    return (C0[0], C0[1], C0[2] - cloud_descent*(t - t_det))

def obscures_decoy(t):
    if t < t_det or t > t_det + cloud_active:
        return False
    Mt = M(t)
    Ct = C(t)
    d = sub(O, Mt)  # segment from missile to decoy
    w = sub(Ct, Mt)
    d2 = norm2(d)
    if d2 == 0.0:  # degenerate (impact); not relevant here
        return False
    s = dot(w, d)/d2
    if s < 0.0 or s > 1.0:
        return False
    # perpendicular distance from Ct to segment
    wx = w[0] - s*d[0]
    wy = w[1] - s*d[1]
    wz = w[2] - s*d[2]
    dist2 = wx*wx + wy*wy + wz*wz
    return dist2 <= R*R

# Find obscuration intervals on [t_det, t_det+20]
t0 = t_det
t1 = t_det + cloud_active
dt = 0.01
intervals = []
t = t0
prev = obscures_decoy(t)
start = t if prev else None

def refine_boundary(f, a, b):
    fa = f(a); fb = f(b)
    for _ in range(60):
        m = 0.5*(a+b)
        fm = f(m)
        if fm == fa:
            a, fa = m, fm
        else:
            b, fb = m, fm
    return 0.5*(a+b)

while t < t1 - 1e-12:
    t_next = min(t + dt, t1)
    cur = obscures_decoy(t_next)
    if cur != prev:
        boundary = refine_boundary(obscures_decoy, t, t_next)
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
print("Obscuration intervals vs decoy (s):", intervals)
print("Total effective obscuration duration w.r.t decoy (s):", total)

# Diagnostic at midpoint of the first interval, if any
if intervals:
    mid = 0.5*(intervals[0][0]+intervals[0][1])
    Mt = M(mid); Ct = C(mid); d = sub(O, Mt); w = sub(Ct, Mt)
    s_mid = dot(w,d)/norm2(d)
    # perpendicular distance at mid
    wperp = (w[0]-s_mid*d[0], w[1]-s_mid*d[1], w[2]-s_mid*d[2])
    dist_mid = sqrt(norm2(wperp))
    print(f"Mid-interval check: t={mid:.6f}s, distance={dist_mid:.6f}m, s*={s_mid:.6f}")
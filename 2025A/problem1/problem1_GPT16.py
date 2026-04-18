from math import sqrt, cos, sin, pi, asin, atan2

# -----------------------------
# Problem 1 – full cylinder model (16-point sampling)
# -----------------------------
g = 9.8
vm = 300.0
uav_speed = 120.0
R_smoke = 10.0
cloud_descent = 3.0
t_release = 1.5
t_det = t_release + 3.6  # 5.1 s
cloud_active = 20.0

# Cylinder
Rt = 7.0
z0, z1 = 0.0, 10.0
cx, cy = 0.0, 200.0

# —— 可选：安全裕度（>0 更保守；例如 0.2~0.5 m）
SAFETY_MARGIN = 0.0
Rt_eff = Rt + SAFETY_MARGIN
R_smoke_eff = max(0.0, R_smoke - SAFETY_MARGIN)

# ---- basic vector ops ----
def add(a,b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def sub(a,b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def mul(a,s): return (a[0]*s, a[1]*s, a[2]*s)
def dot(a,b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def norm(a): return sqrt(dot(a,a))

# ---- kinematics ----
M0 = (20000.0, 0.0, 2000.0)
O   = (0.0, 0.0, 0.0)
F0  = (17800.0, 0.0, 1800.0)

to_origin = sub(O, M0)
u_m = (to_origin[0]/norm(to_origin), to_origin[1]/norm(to_origin), to_origin[2]/norm(to_origin))
v_m = mul(u_m, vm)

def M(t):  # missile
    return add(M0, mul(v_m, t))

def F(t):  # UAV (straight -x, constant altitude)
    return (F0[0] - uav_speed*t, 0.0, F0[2])

def flare_pos(t):  # ballistic, from release to detonation
    tr = t - t_release
    fx, fy, fz = F(t_release)
    return (fx - uav_speed*tr, 0.0, fz - 0.5*g*tr*tr)

C0 = flare_pos(t_det)  # detonation center

def C(t):  # cloud center after detonation
    return (C0[0], C0[1], C0[2] - cloud_descent*(t - t_det))

# ---- ray ↔ finite cylinder ----
def s_front_to_cylinder(Mp, w):
    """Smallest s ≥ 0 where ray first hits the finite cylinder (side or caps)."""
    Mx, My, Mz = Mp
    wx, wy, wz = w
    mx, my = (Mx - cx), (My - cy)
    cand = []

    # Side (infinite cylinder) with z in [z0,z1]
    A = wx*wx + wy*wy
    B = 2.0*(mx*wx + my*wy)
    Cq = mx*mx + my*my - Rt_eff*Rt_eff  # 使用有效半径
    if A > 1e-15:
        D = B*B - 4*A*Cq
        if D >= 0.0:
            rD = D**0.5
            for s in ((-B - rD)/(2*A), (-B + rD)/(2*A)):
                if s >= 0.0:
                    z = Mz + s*wz
                    if z0 - 1e-9 <= z <= z1 + 1e-9:
                        cand.append(s)

    # Caps: planes z=z0 and z=z1 with in-disk check
    if abs(wz) > 1e-15:
        s0 = (z0 - Mz)/wz
        if s0 >= 0.0:
            x0, y0 = Mx + s0*wx, My + s0*wy
            if (x0 - cx)**2 + (y0 - cy)**2 <= Rt_eff*Rt_eff + 1e-9:
                cand.append(s0)
        s1 = (z1 - Mz)/wz
        if s1 >= 0.0:
            x1, y1 = Mx + s1*wx, My + s1*wy
            if (x1 - cx)**2 + (y1 - cy)**2 <= Rt_eff*Rt_eff + 1e-9:
                cand.append(s1)

    return min(cand) if cand else None

# ---- ray ↔ sphere ----
def sphere_ray_first_intersection(Mp, w, Cc, R):
    """First s ≥ 0 where ray from Mp in direction w hits sphere (Cc,R)."""
    oc = sub(Mp, Cc)
    b = 2.0 * dot(w, oc)
    c = dot(oc, oc) - R*R
    D = b*b - 4.0*c
    if D < 0.0:
        return None
    rD = D**0.5
    s1 = (-b - rD) / 2.0
    s2 = (-b + rD) / 2.0
    if s1 >= 0.0:
        return s1
    if s2 >= 0.0:
        return 0.0  # ray starts inside the sphere
    return None

# ---- 16-point sampler (8 on top rim, 8 on bottom rim), orientation-aware ----
def get_sample_points(Mp, n_per_cap=8):
    """
    根据导弹当前方位对齐采样：
    theta0 = atan2(My - cy, Mx - cx)，然后均匀加 2π/n。
    返回共 2*n 个圆周采样点（上盖 z1 & 下盖 z0）。
    """
    Mx, My, _ = Mp
    theta0 = atan2(My - cy, Mx - cx)  # 从目标看向导弹的方位
    pts = []
    for k in range(n_per_cap):
        th = theta0 + 2*pi*k/n_per_cap
        x = cx + Rt_eff*cos(th)
        y = cy + Rt_eff*sin(th)
        pts.append((x, y, z1))
    for k in range(n_per_cap):
        th = theta0 + 2*pi*k/n_per_cap
        x = cx + Rt_eff*cos(th)
        y = cy + Rt_eff*sin(th)
        pts.append((x, y, z0))
    return pts  # 共 2*n 个

# ---- predicate: "full target is obscured at time t" ----
def full_cylinder_obscured(t):
    if not (t_det <= t <= t_det + cloud_active):
        return False
    Mp = M(t)
    Cp = C(t)
    # 仅使用16个采样点
    sample_points = get_sample_points(Mp, n_per_cap=8)
    for Q in sample_points:
        w_vec = sub(Q, Mp)
        w_len = norm(w_vec)
        if w_len == 0.0:
            continue
        w = (w_vec[0]/w_len, w_vec[1]/w_len, w_vec[2]/w_len)
        s_front = s_front_to_cylinder(Mp, w)
        if s_front is None:
            s_front = w_len  # fallback
        s_hit = sphere_ray_first_intersection(Mp, w, Cp, R_smoke_eff)
        if not (s_hit is not None and s_hit <= s_front + max(1e-6, 1e-8*s_front)):
            return False
    return True

# ---- find obscuration intervals on [t_det, t_det+20] ----
def find_intervals(t0, t1, dt=0.02, refine=60):  # 采样变稀后可把 dt 调小一些
    intervals = []
    t = t0
    cur = full_cylinder_obscured(t)
    start = t if cur else None
    while t < t1 - 1e-12:
        t_next = min(t + dt, t1)
        nxt = full_cylinder_obscured(t_next)
        if nxt != cur:
            a, b = t, t_next
            fa, fb = cur, nxt
            for _ in range(refine):
                m = 0.5*(a+b)
                fm = full_cylinder_obscured(m)
                if fm == fa: a, fa = m, fm
                else:        b, fb = m, fm
            boundary = 0.5*(a+b)
            if not cur and nxt:
                start = boundary
            else:
                intervals.append((start, boundary))
                start = None
        cur = nxt
        t = t_next
    if cur and start is not None:
        intervals.append((start, t1))
    return intervals

# ---- run once (与原来一致的打印) ----
intervals = find_intervals(t_det, t_det + cloud_active, dt=0.02, refine=60)
total_time = sum(b-a for a,b in intervals)

print("Detonation point C0 =", C0)
print("Full-cylinder obscuration intervals (s):", intervals)
print("Total effective obscuration time (full-volume criterion):", total_time, "s")

if intervals:
    mid = 0.5*(intervals[0][0]+intervals[0][1])
    Mp = M(mid); Cp = C(mid)
    dCM = norm(sub(Cp, Mp))
    alpha = asin(R_smoke_eff/dCM)
    print(f"At t={mid:.6f}s: |M-C|={dCM:.3f} m, sphere angular radius ≈ {alpha*180/pi:.3f}°")
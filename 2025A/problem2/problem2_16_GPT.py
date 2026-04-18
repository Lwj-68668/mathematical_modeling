import math, random, numpy as np

# ------------------ Constants ------------------
g = 9.8
R = 10.0
SINK_V = 3.0
ACTIVE_S = 20.0
Z0 = 1800.0
D1_XY0 = np.array([17800.0, 0.0])

L1_0 = np.array([20000.0, 0.0, 2000.0])
SPEED_L = 300.0
P_TGT = np.array([0.0, 200.0, 5.0])
U_L = -L1_0 / np.linalg.norm(L1_0)


import numpy as np
from math import pi

def _rim_samples_time_series(Lpos, n_per_cap=8, rt=7.0, cx=0.0, cy=200.0, z0=0.0, z1=10.0):
    """
    输入: Lpos 形状 (N,3)，表示每个采样时刻的导弹位置。
    输出: Q 形状 (N, 2*n_per_cap, 3)，每个时刻的上/下盖圆周 16 点（随导弹方位旋转对齐）。
    """
    Lpos = np.asarray(Lpos)               # (N,3)
    theta0 = np.arctan2(Lpos[:,1]-cy, Lpos[:,0]-cx)      # (N,)
    k = np.arange(n_per_cap)[None, :]                     # (1,K)
    thetas = theta0[:, None] + 2*np.pi*k/n_per_cap        # (N,K)

    x = cx + rt*np.cos(thetas)                            # (N,K)
    y = cy + rt*np.sin(thetas)                            # (N,K)

    top = np.stack([x, y, np.full_like(x, z1)], axis=2)   # (N,K,3)
    bot = np.stack([x, y, np.full_like(x, z0)], axis=2)   # (N,K,3)
    Q = np.concatenate([top, bot], axis=1)                # (N,2K,3) -> (N,16,3)
    return Q
def _distance_point_to_segments_time_series(p, Lpos, Q):
    """
    p:   (N,3)   烟球中心(随时间)
    Lpos:(N,3)   导弹位置(随时间)
    Q:   (N,K,3) 每个时刻的 K 个目标采样点（本处 K=16）

    返回: D (N,K) —— p 到每条线段 Lpos->Q 的最短距离
    """
    p = np.asarray(p)                      # (N,3)
    Lpos = np.asarray(Lpos)                # (N,3)
    Q = np.asarray(Q)                      # (N,K,3)

    v = Q - Lpos[:, None, :]               # (N,K,3)  线段方向
    L = np.linalg.norm(v, axis=2)          # (N,K)    线段长度
    b = v / np.maximum(L[..., None], 1e-15)  # (N,K,3) 单位方向

    r = p[:, None, :] - Lpos[:, None, :]   # (N,K,3)  p-导弹
    uproj = np.sum(r * b, axis=2)          # (N,K)    投影距离
    r2 = np.sum(r*r, axis=2)               # (N,K)    |r|^2
    cross2 = r2 - uproj*uproj              # (N,K)    到直线的垂距^2

    d_to_q2 = r2
    d_to_t2 = np.sum((p[:, None, :] - Q)**2, axis=2)
    d2 = np.where(uproj < 0, d_to_q2,
         np.where(uproj > L, d_to_t2, np.maximum(0.0, cross2)))
    return np.sqrt(d2)                     # (N,K)


# ------------------ Kinematics ------------------
def L1_pos(t: np.ndarray) -> np.ndarray:
    """L1 position(s) at time t (broadcastable)."""
    t = np.asarray(t)
    return L1_0 + SPEED_L * t[..., None] * U_L

def beam_dir_and_len(Lpos: np.ndarray):
    v = P_TGT - Lpos
    L = np.linalg.norm(v, axis=-1)
    b = v / L[..., None]
    return b, L

# ------------------ Dynamic blocking time (point-to-segment) ------------------
def _distance_to_segment(p, Lpos, b, Lseg):
    """Vectorized distance from point p(t) to segment Lpos->P_TGT at the same times t."""
    r = p - Lpos                     # (...,3)
    uproj = np.sum(r * b, axis=-1)   # (...)
    r2 = np.sum(r*r, axis=-1)
    cross2 = r2 - uproj**2           # since b is unit
    d_to_q2 = r2
    d_to_t2 = np.sum((p - P_TGT)**2, axis=-1)
    d2 = np.where(uproj < 0, d_to_q2,
                  np.where(uproj > Lseg, d_to_t2, np.maximum(0.0, cross2)))
    return np.sqrt(d2)

def blocking_time_dynamic(theta, v, t_drop, t_fuse, dt=0.01):
    # --- 可行性检查（保持原样） ---
    if not (70.0 <= v <= 140.0) or t_drop < 0 or t_fuse < 0:
        return 0.0
    z_act = Z0 - 0.5 * g * t_fuse**2
    if z_act <= 0:
        return 0.0

    # --- 激活几何 ---
    u = np.array([math.cos(theta), math.sin(theta)])
    t_act = t_drop + t_fuse
    P_act_xy = D1_XY0 + v * (t_drop + t_fuse) * u
    t_stop = t_act + min(ACTIVE_S, z_act / SINK_V)
    if t_stop <= t_act:
        return 0.0

    # --- 采样时间轴 ---
    n = max(200, int(math.ceil((t_stop - t_act) / dt)))
    ts = np.linspace(t_act, t_stop, n+1)            # (N,)
    Lpos = L1_pos(ts)                                # (N,3)

    # 生成 16 个圆周采样点（随时间对齐导弹方位）
    Q = _rim_samples_time_series(Lpos, n_per_cap=8, rt=7.0, cx=0.0, cy=200.0, z0=0.0, z1=10.0)  # (N,16,3)

    # 烟云中心轨迹
    z_t = z_act - SINK_V * (ts - t_act)
    p = np.column_stack([np.full_like(ts, P_act_xy[0]),
                         np.full_like(ts, P_act_xy[1]),
                         z_t])                       # (N,3)

    # 与 16 条线段的距离
    D = _distance_point_to_segments_time_series(p, Lpos, Q)   # (N,16)
    d_max = D.max(axis=1)                                     # (N,)  —— “最危险”那条视线
    blocked = d_max <= R + 1e-12

    # --- 积分（保持你原来的线性插值思路，但用 d_max-R 作为签名函数） ---
    total = 0.0
    for i in range(n):
        if blocked[i] and blocked[i+1]:
            total += (ts[i+1] - ts[i])
        elif blocked[i] != blocked[i+1]:
            # 线性插值求边界
            s0, s1 = (d_max[i] - R), (d_max[i+1] - R)
            frac = abs(s0) / (abs(s0) + abs(s1) + 1e-15)
            tcross = ts[i] + (ts[i+1] - ts[i]) * frac
            if blocked[i]:
                total += (tcross - ts[i])
            else:
                total += (ts[i+1] - tcross)
    return float(total)

# ------------------ Optimization (Differential Evolution) ------------------
BOUNDS = [
    (-math.pi, math.pi),      # theta
    (70.0, 140.0),            # v
    (0.0, 60.0),              # t_drop
    (0.0, math.sqrt(2*Z0/g) - 1e-6),  # t_fuse < time to ground
]

def _wrap_bounds(x):
    y = np.array(x, float)
    # wrap theta
    lo, hi = BOUNDS[0]
    rng = hi - lo
    while y[0] < lo: y[0] += rng
    while y[0] > hi: y[0] -= rng
    # clamp others
    for i,(lo,hi) in enumerate(BOUNDS[1:], start=1):
        y[i] = min(max(y[i], lo), hi)
    return y

def _rand_init():
    return np.array([
        random.uniform(-math.pi, math.pi),
        random.uniform(70, 140),
        random.uniform(0, 40),
        random.uniform(0.15, 16.0)
    ], float)

def _seed_constructive():
    # Use nearly-tangent entrance to the instantaneous beam tube to seed good candidates
    best = None
    for t_act in [4, 6, 8, 10, 12, 15, 20, 25, 30]:
        for t_fuse in [0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0]:
            if t_fuse > t_act: continue
            z_act = Z0 - 0.5*g*t_fuse*t_fuse
            if z_act <= 0: continue
            Lpos = L1_pos(t_act)
            b, Lseg = beam_dir_and_len(Lpos)
            # place activation near the 'entry boundary' of R-tube at z = z_act - R/sin(alpha)
            sin_alpha = math.sqrt(max(1e-16, 1.0 - float(np.dot(np.array([0,0,-1.0]), b))**2))
            if abs(b[2]) < 1e-8: continue
            Smax = R / sin_alpha
            t_param = ( (z_act - Smax) - Lpos[2] ) / b[2]
            B = Lpos + t_param * b         # near-entry point on beam tube
            P_act_xy = B[:2]
            delta = P_act_xy - D1_XY0
            dist = float(np.linalg.norm(delta))
            v_req = dist / t_act
            if 70.0 <= v_req <= 140.0:
                theta = math.atan2(delta[1], delta[0])
                t_drop = t_act - t_fuse
                T = blocking_time_dynamic(theta, v_req, t_drop, t_fuse, dt=0.05)
                cand = np.array([theta, v_req, t_drop, t_fuse], float)
                if best is None or T > best[0]:
                    best = (T, cand)
    return best[1] if best else _rand_init()

def differential_evolution(pop_size=70, F=0.9, CR=0.85, generations=250, seed=0, dt_obj=0.05):
    random.seed(seed); np.random.seed(seed)
    pop = [_rand_init() for _ in range(pop_size - 2)]
    pop += [_seed_constructive(), _seed_constructive()]
    scores = [blocking_time_dynamic(*ind, dt=dt_obj) for ind in pop]
    best_i = int(np.argmax(scores)); best = pop[best_i].copy(); best_val = scores[best_i]
    for g in range(generations):
        for i in range(pop_size):
            a,b,c = random.sample([j for j in range(pop_size) if j!=i], 3)
            mutant = pop[a] + (F + 0.5*random.random()) * (pop[b] - pop[c])
            mutant = _wrap_bounds(mutant)
            mask = np.array([random.random() < CR for _ in range(4)], bool)
            if not np.any(mask):
                mask[random.randrange(4)] = True
            trial = np.where(mask, mutant, pop[i])
            trial[0] += random.gauss(0,0.02)    # tiny jitter on theta
            trial[2] += random.gauss(0,0.05)    # tiny jitter on t_drop
            trial = _wrap_bounds(trial)
            f_trial = blocking_time_dynamic(*trial, dt=dt_obj)
            if f_trial >= scores[i]:
                pop[i], scores[i] = trial, f_trial
                if f_trial > best_val:
                    best, best_val = trial.copy(), f_trial
        F *= 0.999; CR *= 0.999
    return best, best_val

def refine_local(sol):
    """Local random search + fine integration to polish the answer."""
    best = sol.copy()
    best_val = blocking_time_dynamic(*best, dt=0.01)
    for _ in range(120):
        cand = best + np.array([
            np.random.normal(0, 0.002),  # theta
            np.random.normal(0, 0.3),    # v
            np.random.normal(0, 0.05),   # t_drop
            np.random.normal(0, 0.05),   # t_fuse
        ])
        cand = _wrap_bounds(cand)
        val = blocking_time_dynamic(*cand, dt=0.01)
        if val > best_val:
            best, best_val = cand, val
    final_val = blocking_time_dynamic(*best, dt=0.001)
    return best, final_val

def solve_problem2_dynamic():
    N_RESTARTS = 6
    best_over, val_over = None, -1.0
    for k in range(N_RESTARTS):
        sol, val = differential_evolution(seed=321+k, dt_obj=0.05)
        if val > val_over:
            best_over, val_over = sol, val
    sol_ref, val_ref = refine_local(best_over)

    theta, v, t_drop, t_fuse = sol_ref
    # derive geometry
    u = np.array([math.cos(theta), math.sin(theta)])
    t_act = t_drop + t_fuse
    z_act = Z0 - 0.5 * g * t_fuse**2
    P_drop = np.array([D1_XY0[0] + v*t_drop*u[0], D1_XY0[1] + v*t_drop*u[1], Z0])
    P_act  = np.array([D1_XY0[0] + v*(t_drop+t_fuse)*u[0],
                       D1_XY0[1] + v*(t_drop+t_fuse)*u[1], z_act])

    # compute final blocked intervals at 1 ms step (deterministic, reproducible)
    # compute final blocked intervals at 1 ms step (deterministic, reproducible)
    ts = np.arange(t_act, t_act + min(ACTIVE_S, z_act / SINK_V) + 1e-12, 0.001)
    Lpos = L1_pos(ts)  # (N,3)
    Q = _rim_samples_time_series(Lpos, n_per_cap=8, rt=7.0, cx=0.0, cy=200.0, z0=0.0, z1=10.0)  # (N,16,3)

    p = np.column_stack([np.full_like(ts, P_act[0]),
                        np.full_like(ts, P_act[1]),
                        z_act - SINK_V * (ts - t_act)])  # (N,3)

    D = _distance_point_to_segments_time_series(p, Lpos, Q)  # (N,16)
    d_max = D.max(axis=1)
    mask = d_max <= R + 1e-12

    intervals = []
    start = None
    for i, t in enumerate(ts):
        if mask[i] and start is None:
            start = t
        if (not mask[i] or i == len(ts) - 1) and start is not None:
            end = t if not mask[i] else t
            intervals.append((start, end))
            start = None
    total = sum(e - s for s, e in intervals)


    print("=== Optimal plan (Dynamic beam, D1 -> L1, single smoke) ===")
    print(f"Heading theta : {theta:.9f} rad  ({theta*180/math.pi:.6f} deg)")
    print(f"Drone speed v : {v:.6f} m/s")
    print(f"Drop delay    : {t_drop:.9f} s")
    print(f"Fuse (activate) delay : {t_fuse:.9f} s")
    print(f"Activation at : t = {t_act:.9f} s")
    print(f"Drop  point   : ({P_drop[0]:.6f}, {P_drop[1]:.6f}, {P_drop[2]:.6f}) m")
    print(f"Active point  : ({P_act[0]:.6f}, {P_act[1]:.6f}, {P_act[2]:.6f}) m")
    print("Blocked intervals (s):")
    for s,e in intervals:
        print(f"  [{s:.6f}, {e:.6f}]  (duration {e-s:.6f})")
    print(f"TOTAL blocking time  : {total:.6f} s")

if __name__ == "__main__":
    solve_problem2_dynamic()

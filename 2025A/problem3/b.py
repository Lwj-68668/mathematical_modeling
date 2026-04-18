# -*- coding: utf-8 -*-
"""
D1 → L1：三弹协同最优 + 题面格式导出（含并行）。
修改：将遮挡判定改为“体积遮挡近似”——在圆柱体上下面分别采样 8 个点（共 16 点），
要求烟雾在同一时刻对所有采样点的光路均实现遮挡（即 P 到 L→S_k 线段的最短距离 ≤ R）。

修复点（保留原有增强）：
- 放宽投放间隔上限到 80 s（题面只要求 ≥1 s）
- 构造性种子覆盖激活到 70 s
- 增加 (t3,f3) 专项抛光，避免“第三弹0贡献”
- Excel 导出强制 float，修正 z_act_3 写0的问题
- 新增“表格”sheet：题面要求列
- 并行：多重重启可多进程；进化内评估可并行

用法：直接运行本文件；可调 N_WORKERS 控制并行度
"""

import math
import numpy as np
import pandas as pd
from typing import List, Tuple, Union, Optional
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

# ================== 场景与常量 ==================
g = 9.8
R = 10.0                  # 有效遮挡半径（距光束线段 ≤ R 判为遮挡）
SINK_V = 3.0              # 烟雾球下沉速度
ACTIVE_S = 20.0           # 激活后最多 20 s
Z0 = 1800.0               # 无人机固定高度
D1_XY0 = np.array([17800.0, 0.0])  # D1 初始水平位置

L1_0 = np.array([20000.0, 0.0, 2000.0])  # L1 初始位置
SPEED_L = 300.0
U_L = -L1_0 / np.linalg.norm(L1_0)       # L1 指向原点的单位方向

# 冰雕：半径 7 m、高 10 m 的圆柱体（底面圆心 (0,200,0)）
CYL_R = 7.0
CYL_Z_MIN = 0.0
CYL_Z_MAX = 10.0
CYL_CENTER_XY = np.array([0.0, 200.0])

# 引信物理上界
T_FUSE_MAX = math.sqrt(2*Z0/g) - 1e-6    # ≈ 19.17 s
FUSE_UB    = T_FUSE_MAX - 1e-4

# 评估步长（优化用 20ms，精评/导出用 1ms）
DT_EVAL   = 0.02
DT_EXPORT = 0.001

# 三弹参数边界：theta, v, t1, d12, d23, f1, f2, f3
# 修复：把 d12, d23 上界放宽到 80 s（题面只要求 ≥1 s）
BOUNDS3 = [
    (-math.pi, math.pi),   # theta
    (70.0, 140.0),         # v
    (0.0, 65.0),           # t1  （允许更晚投放第一弹）
    (1.0, 80.0),           # d12
    (1.0, 80.0),           # d23
    (0.05, FUSE_UB),       # f1
    (0.05, FUSE_UB),       # f2
    (0.05, FUSE_UB),       # f3
]

# 优化规模（可按机器性能调整）
OPT_RESTARTS = 4
OPT_GENS     = 220
OPT_POP      = 120

# 并行配置
N_WORKERS_RESTART = max(1, min(OPT_RESTARTS, 4))  # 多重重启并行进程数
N_WORKERS_INNER   = 0   # =0 关闭进化内并行；>0 则使用该并行度评估候选


# ================== 几何/运动学 ==================
def L1_pos(t: Union[float, np.ndarray]) -> np.ndarray:
    t = np.asarray(t, dtype=float)
    return L1_0 + SPEED_L * t[..., None] * U_L

def closest_point_on_cylinder(P: np.ndarray) -> np.ndarray:
    """有限圆柱（侧面+上下底）上距 P 最近点 S*。"""
    x, y, z = float(P[0]), float(P[1]), float(P[2])
    wx, wy = x - CYL_CENTER_XY[0], y - CYL_CENTER_XY[1]
    r_xy = math.hypot(wx, wy)
    if r_xy < 1e-12:
        lat_x = CYL_CENTER_XY[0] + CYL_R
        lat_y = CYL_CENTER_XY[1]
    else:
        lat_x = CYL_CENTER_XY[0] + (wx / r_xy) * CYL_R
        lat_y = CYL_CENTER_XY[1] + (wy / r_xy) * CYL_R
    lat_z = min(CYL_Z_MAX, max(CYL_Z_MIN, z))
    P_lat = np.array([lat_x, lat_y, lat_z], float)

    if r_xy <= CYL_R:
        top_x, top_y = x, y
    else:
        top_x = CYL_CENTER_XY[0] + (wx / r_xy) * CYL_R
        top_y = CYL_CENTER_XY[1] + (wy / r_xy) * CYL_R
    P_top = np.array([top_x, top_y, CYL_Z_MAX], float)
    P_bot = np.array([top_x, top_y, CYL_Z_MIN], float)

    d_lat = np.linalg.norm(P - P_lat)
    d_top = np.linalg.norm(P - P_top)
    d_bot = np.linalg.norm(P - P_bot)
    if d_lat <= d_top and d_lat <= d_bot: return P_lat
    if d_top <= d_bot: return P_top
    return P_bot

def distance_point_to_segment(P: np.ndarray, A: np.ndarray, B: np.ndarray) -> float:
    """点 P 到线段 AB 的最小距离"""
    AP = P - A
    AB = B - A
    ab2 = float(np.dot(AB, AB))
    if ab2 < 1e-16: return float(np.linalg.norm(AP))
    t = max(0.0, min(1.0, float(np.dot(AP, AB) / ab2)))
    closest = A + t * AB
    return float(np.linalg.norm(P - closest))

# ===== 体积遮挡采样：上/下面各8点，总计16点 =====
def cylinder_face_samples(n: int = 8) -> np.ndarray:
    """在上、下底面各取 n 个圆周等分点（默认 n=8），总计 2n 个采样点。"""
    angs = np.linspace(0.0, 2.0*math.pi, n, endpoint=False)
    pts = []
    for z in (CYL_Z_MIN, CYL_Z_MAX):
        for a in angs:
            x = CYL_CENTER_XY[0] + CYL_R * math.cos(a)
            y = CYL_CENTER_XY[1] + CYL_R * math.sin(a)
            pts.append(np.array([x, y, z], float))
    return np.array(pts, float)

# 预生成 16 个体积遮挡采样点
CYL_FACE_PTS = cylinder_face_samples(8)


# ================== 单弹遮挡：事件驱动 + 二分（体积遮挡判定版） ==================
def single_smoke_intervals(theta: float, v: float, t_drop: float, t_fuse: float,
                           dt: float = DT_EVAL) -> List[Tuple[float, float]]:
    """
    给定单枚烟雾弹的飞行方向/速度/投放时刻/引信，返回在“体积遮挡近似”（16采样点）下的遮挡时间区间列表。
    区间定义：同一时刻 t 若对 16 个采样点的所有光路均满足 距离≤R，则视为“完全遮挡”，记为 inside。
    """
    # 基本可行
    if not (70.0 <= v <= 140.0) or t_drop < 0.0 or not (0.0 <= t_fuse <= T_FUSE_MAX):
        return []
    t_act = t_drop + t_fuse
    z_act = Z0 - 0.5 * g * (t_fuse ** 2)
    if z_act <= 1e-9:   # 触地/负高，忽略
        return []

    # 无人机等高匀速直线：激活点（烟雾球初始中心）
    u = np.array([math.cos(theta), math.sin(theta)], float)
    P_act_xy = D1_XY0 + v * t_act * u

    # 烟雾球的有效时间（受下沉高度与20s上限限制）
    t_end = t_act + min(ACTIVE_S, z_act / SINK_V)
    if t_end <= t_act: return []

    # 定义“体积遮挡误差函数”：f(t) = max_k distance(P(t), L(t)→S_k) - R
    # 若 f(t) ≤ 0 则为“完全遮挡”
    def occlusion_margin(t: float) -> float:
        L = L1_pos(t)
        P = np.array([P_act_xy[0], P_act_xy[1], z_act - SINK_V * (t - t_act)], float)
        # 对 16 个采样点的线段距离取最大值
        dmax = -1e18
        for S in CYL_FACE_PTS:
            d = distance_point_to_segment(P, L, S)
            if d > dmax: dmax = d
        return float(dmax - R)

    # 事件驱动扫描 + 二分精化
    ts = np.arange(t_act, t_end + 1e-12, dt, float)
    vals = np.array([occlusion_margin(float(t)) for t in ts], float)

    intervals, inside = [], (vals[0] <= 0.0)
    start = ts[0] if inside else None

    def refine_zero(t0, t1, f0, f1):
        a, b = t0, t1
        fa, fb = f0, f1
        for _ in range(25):
            m = 0.5 * (a + b)
            fm = occlusion_margin(float(m))
            if fa * fm <= 0.0:
                b, fb = m, fm
            else:
                a, fa = m, fm
            if (b - a) <= 0.001: break
        return 0.5 * (a + b)

    for i in range(len(ts) - 1):
        f0, f1 = vals[i], vals[i+1]
        t0, t1 = ts[i], ts[i+1]
        if (f0 <= 0.0) and (f1 <= 0.0):
            if not inside:
                start = t0; inside = True
        elif (f0 > 0.0) and (f1 > 0.0):
            if inside:
                intervals.append((start, t1)); start = None; inside = False
        else:
            tc = refine_zero(t0, t1, f0, f1)
            if f0 > 0.0 and f1 <= 0.0:
                if not inside: start = tc; inside = True
            elif f0 <= 0.0 and f1 > 0.0:
                if inside: intervals.append((start, tc)); start = None; inside = False

    if inside and start is not None: intervals.append((start, ts[-1]))
    return [(float(s), float(e)) for (s, e) in intervals if (e - s) >= 0.001]

def merge_intervals(intervals_list: List[List[Tuple[float, float]]]) -> List[Tuple[float, float]]:
    arr = [iv for lst in intervals_list for iv in lst]
    if not arr: return []
    arr.sort(key=lambda x: x[0])
    merged = [arr[0]]
    for s, e in arr[1:]:
        ms, me = merged[-1]
        if s <= me + 1e-9:
            merged[-1] = (ms, max(me, e))
        else:
            merged.append((s, e))
    return merged

def blocking_time_single(theta, v, t_drop, t_fuse, dt=DT_EVAL) -> Tuple[float, List[Tuple[float, float]]]:
    ivs = single_smoke_intervals(theta, v, t_drop, t_fuse, dt=dt)
    return (sum(e - s for s, e in ivs), ivs)

def blocking_time_three(theta, v, t1, d12, d23, f1, f2, f3, dt=DT_EVAL) -> float:
    if not (70.0 <= v <= 140.0) or (t1 < 0.0) or (d12 < 1.0) or (d23 < 1.0): return 0.0
    for f in (f1, f2, f3):
        if f < 0.0 or f > T_FUSE_MAX: return 0.0
        if (Z0 - 0.5*g*f*f) <= 0.0: return 0.0
    t2, t3 = t1 + d12, t1 + d12 + d23
    iv1 = single_smoke_intervals(theta, v, t1, f1, dt=dt)
    iv2 = single_smoke_intervals(theta, v, t2, f2, dt=dt)
    iv3 = single_smoke_intervals(theta, v, t3, f3, dt=dt)
    return float(sum(e - s for s, e in merge_intervals([iv1, iv2, iv3])))

# ================== 构造性种子（激活尽量“贴束”） ==================
def seed_single_constructive_improved():
    best = None
    # 修复：t_act 扫描到 70 s
    for t_act in np.linspace(6.0, 70.0, 64):
        L = L1_pos(t_act); S_star = closest_point_on_cylinder(L)
        A, B = L, S_star
        dz = B[2] - A[2]
        for t_fuse in [0.3, 0.5, 0.8, 1.2, 1.8, 2.5, 3.5, 5.0, 7.0, 10.0, 14.0, 16.0, 18.0]:
            if t_fuse > T_FUSE_MAX: continue
            z_act = Z0 - 0.5*g*(t_fuse**2)
            if z_act <= 0: continue
            if abs(dz) < 1e-9: continue
            s = (z_act - A[2]) / dz
            if s < 0.0 or s > 1.0: continue
            Q = A + s*(B - A)
            P_xy = Q[:2]
            delta = P_xy - D1_XY0
            dist = float(np.linalg.norm(delta))
            if t_act <= 0: continue
            v_req = dist / t_act
            if 70.0 <= v_req <= 140.0:
                theta = math.atan2(delta[1], delta[0])
                t_drop = t_act - t_fuse
                total, _ = blocking_time_single(theta, v_req, t_drop, t_fuse, dt=0.02)
                cand = (total, theta, v_req, t_drop, t_fuse)
                if (best is None) or (cand[0] > best[0]): best = cand
    if best is None:
        theta = math.atan2(0.0 - D1_XY0[1], 0.0 - D1_XY0[0])
        return theta, 120.0, 2.0, min(1.0, FUSE_UB)
    _, th, v, td, fu = best
    return th, v, td, fu

# ================== 局部抛光 ==================
def local_refine_three(x0, iters=360, sigma=None, seed=2025):
    """全八维退火式抛光"""
    rng = np.random.default_rng(seed)
    if sigma is None:
        sigma = np.array([0.01, 0.8, 0.3, 0.6, 0.6, 0.15, 0.15, 0.15], float)
    def wrap(x):
        y = np.array(x, float)
        lo, hi = BOUNDS3[0]; rng_ang = hi - lo
        while y[0] < lo: y[0] += rng_ang
        while y[0] > hi: y[0] -= rng_ang
        for i,(l,h) in enumerate(BOUNDS3[1:], start=1):
            if y[i] < l: y[i] = l
            if y[i] > h: y[i] = h
        return y
    x_best = wrap(x0)
    f_best = blocking_time_three(*x_best, dt=DT_EVAL)
    T = 0.25
    for _ in range(iters):
        cand = wrap(x_best + rng.normal(0.0, 1.0, size=8)*sigma)
        f_cand = blocking_time_three(*cand, dt=DT_EVAL)
        if (f_cand > f_best) or (rng.random() < math.exp((f_cand - f_best)/max(1e-9, T))):
            x_best, f_best = cand, f_cand
        T *= 0.996; sigma *= 0.997
    return x_best, f_best

def local_refine_t3f3(theta, v, t1, d12, f1, f2, t3, f3,
                      iters=400, sigma_d23=1.0, sigma_f3=0.25, seed=7):
    """专门拉动第三弹：只抖动 d23 与 f3"""
    rng = np.random.default_rng(seed)
    x_best = np.array([theta, v, t1, d12, t3-(t1+d12), f1, f2, f3], float)
    f_best = blocking_time_three(*x_best, dt=DT_EVAL)
    d23 = x_best[4]
    for _ in range(iters):
        d23_c = max(1.0, d23 + rng.normal(0, sigma_d23))
        f3_c  = min(FUSE_UB, max(0.05, f3 + rng.normal(0, sigma_f3)))
        x_c = np.array([theta, v, t1, d12, d23_c, f1, f2, f3_c], float)
        f_c = blocking_time_three(*x_c, dt=DT_EVAL)
        if f_c > f_best:
            d23, f3, x_best, f_best = d23_c, f3_c, x_c, f_c
    return x_best, f_best

# ================== JADE（支持可选并行评估） ==================
class JADE:
    def __init__(self, bounds, obj_fun, pop_size=100, p=0.2, c=0.1, seed=0):
        self.bounds = bounds
        self.dim = len(bounds)
        self.obj = lambda x: float(obj_fun(x))
        self.NP = pop_size
        self.p   = p
        self.c   = c
        self.rng = np.random.default_rng(seed)
        self.mu_F = 0.7; self.mu_CR = 0.6
        self.archive = []
        self.pop = self._lhs_init()
        self.f   = np.array([self.obj(self._wrap(self.pop[i])) for i in range(self.NP)], float)

    def _wrap(self, x):
        y = np.array(x, float)
        lo, hi = self.bounds[0]; rng_ang = hi - lo
        while y[0] < lo: y[0] += rng_ang
        while y[0] > hi: y[0] -= rng_ang
        for i,(l,h) in enumerate(self.bounds[1:], start=1):
            if y[i] < l: y[i] = l
            if y[i] > h: y[i] = h
        return y

    def _lhs_init(self):
        H = np.zeros((self.NP, self.dim), float)
        for j in range(self.dim):
            lo, hi = self.bounds[j]
            cut = np.linspace(0.0, 1.0, self.NP+1)
            u = self.rng.random(self.NP)
            pts = cut[:self.NP] + u*(cut[1:]-cut[:self.NP])
            self.rng.shuffle(pts)
            H[:, j] = lo + pts*(hi-lo)
        for i in range(self.NP): H[i] = self._wrap(H[i])
        return H

    def _sample_F(self):
        while True:
            Fi = self.rng.standard_cauchy()*0.1 + self.mu_F
            if Fi > 0: break
        return float(min(Fi, 1.0))

    def _sample_CR(self):
        CR = self.rng.normal(self.mu_CR, 0.1)
        return float(min(1.0, max(0.0, CR)))

    def _rand_except(self, n, exclude):
        c = self.rng.integers(0, n)
        while c in exclude: c = self.rng.integers(0, n)
        return int(c)

    def ask(self, n_workers: int = 0):
        """n_workers>0 时并行评估试探解"""
        idx = np.argsort(-self.f)
        pbest_cut = max(2, int(math.ceil(self.p*self.NP)))
        new_pop = self.pop.copy(); new_f = self.f.copy()
        A = np.array(self.archive) if self.archive else None
        F_list, CR_list = [], []

        # 先生成所有 trial 个体（便于并行）
        trials = []
        meta   = []  # (i, xi, Fi, CRi, jrand)
        for i in range(self.NP):
            xi = self.pop[i]
            Fi = self._sample_F(); CRi = self._sample_CR()
            p_idx = idx[self._rand_except(pbest_cut, set())]; xp = self.pop[p_idx]
            r1 = self._rand_except(self.NP, {i, p_idx}); xr1 = self.pop[r1]
            if (A is not None) and (len(A) > 0) and (self.rng.random() < 0.5):
                xr2 = A[self.rng.integers(0, len(A))]
            else:
                r2 = self._rand_except(self.NP, {i, p_idx, r1}); xr2 = self.pop[r2]
            vi = xi + Fi*(xp - xi) + Fi*(xr1 - xr2)
            ui = xi.copy(); jrand = self.rng.integers(0, self.dim)
            for j in range(self.dim):
                if (self.rng.random() < CRi) or (j == jrand): ui[j] = vi[j]
            ui = self._wrap(ui)
            trials.append(ui); meta.append((i, xi, Fi, CRi, jrand))

        # 评估
        if n_workers and n_workers > 0:
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                futs = [ex.submit(self.obj, tr) for tr in trials]
                vals = [f.result() for f in futs]
        else:
            vals = [self.obj(tr) for tr in trials]

        # 选择
        for k, ui in enumerate(trials):
            i, xi, Fi, CRi, _ = meta[k]
            fu = float(vals[k])
            if fu >= self.f[i]:
                new_pop[i] = ui; new_f[i] = fu
                self.archive.append(xi.copy()); F_list.append(Fi); CR_list.append(CRi)

        self.pop = new_pop; self.f = new_f
        if len(self.archive) > self.NP:
            self.archive = list(np.random.default_rng().choice(np.array(self.archive), size=self.NP, replace=False))
        if len(F_list) > 0:
            F_arr = np.array(F_list, float); CR_arr = np.array(CR_list, float)
            muF_new = (F_arr*F_arr).sum() / (F_arr.sum() + 1e-15)
            muCR_new = CR_arr.mean()
            self.mu_F = (1 - 0.1)*self.mu_F + 0.1*muF_new
            self.mu_CR = (1 - 0.1)*self.mu_CR + 0.1*muCR_new

    def best(self):
        i = int(np.argmax(self.f))
        return self.pop[i].copy(), float(self.f[i])

# ================== 日志工具 ==================
def _print_best(tag: str, x: np.ndarray, f_approx: float):
    th, v, t1, d12, d23, f1, f2, f3 = [float(z) for z in x]
    t2, t3 = t1 + d12, t1 + d12 + d23
    z1 = max(0.0, Z0 - 0.5*g*f1*f1)
    z2 = max(0.0, Z0 - 0.5*g*f2*f2)
    z3 = max(0.0, Z0 - 0.5*g*f3*f3)
    print(f"{tag} best ≈ {f_approx:.3f} s | "
          f"theta={th*180/math.pi:.6f}deg, v={v:.6f}, "
          f"t1={t1:.6f}, d12={d12:.6f}, d23={d23:.6f}, "
          f"f1={f1:.6f} (z1={z1:.3f}), f2={f2:.6f} (z2={z2:.3f}), f3={f3:.6f} (z3={z3:.3f})")

# ================== 求解器：多重重启（可并行） ==================
def _run_one_restart(seed_base: int) -> Tuple[np.ndarray, float]:
    def obj_vec(x):
        th, v, t1, d12, d23, f1, f2, f3 = x
        return blocking_time_three(th, v, t1, d12, d23, f1, f2, f3, dt=DT_EVAL)

    # 构造性种子
    th, v, t_drop, f = seed_single_constructive_improved()
    seed = np.array([th, v, t_drop, 19.0, 19.0, min(f, FUSE_UB), min(f, FUSE_UB), min(f, FUSE_UB)], float)

    jade = JADE(BOUNDS3, obj_vec, pop_size=OPT_POP, seed=321+seed_base)
    jade.pop[0, :] = seed; jade.f[0] = obj_vec(seed)

    last_best, stagn = np.max(jade.f), 0
    for g in range(OPT_GENS):
        jade.ask(n_workers=N_WORKERS_INNER)
        cur_best_idx = int(np.argmax(jade.f))
        cur_best_val = float(jade.f[cur_best_idx])
        cur_best_x   = jade.pop[cur_best_idx].copy()
        if (g+1) % 40 == 0:
            _print_best(f"[Restart {seed_base}] Gen {g+1}/{OPT_GENS}", cur_best_x, cur_best_val)
        if cur_best_val <= last_best + 1e-6: stagn += 1
        else: stagn = 0
        last_best = cur_best_val
        if stagn >= 60 and g > 100: break

    x_r, f_r = jade.best()
    _print_best(f"[Restart {seed_base}] EA result", x_r, f_r)

    # 先做全量抛光
    x_ref, f_ref = local_refine_three(x_r, iters=280, seed=1000+seed_base)
    _print_best(f"[Restart {seed_base}] Refined-8D", x_ref, f_ref)

    # 再做 (t3,f3) 专项抛光
    th, v, t1, d12, d23, f1, f2, f3 = x_ref
    t3 = t1 + d12 + d23
    x_ref2, f_ref2 = local_refine_t3f3(th, v, t1, d12, f1, f2, t3, f3,
                                       iters=480, sigma_d23=1.0, sigma_f3=0.20,
                                       seed=2000+seed_base)
    _print_best(f"[Restart {seed_base}] Refined-(t3,f3)", x_ref2, f_ref2)
    if f_ref2 > f_ref:
        return x_ref2, f_ref2
    return x_ref, f_ref

def solve_problem3_with_export():
    # 多重重启并行
    if N_WORKERS_RESTART > 1:
        with ProcessPoolExecutor(max_workers=N_WORKERS_RESTART) as ex:
            futs = [ex.submit(_run_one_restart, r+1) for r in range(OPT_RESTARTS)]
            results = [f.result() for f in futs]
    else:
        results = [_run_one_restart(r+1) for r in range(OPT_RESTARTS)]

    BEST_X, BEST_F = max(results, key=lambda kv: kv[1])
    theta, v, t1, d12, d23, f1, f2, f3 = [float(z) for z in BEST_X]
    t2, t3 = t1 + d12, t1 + d12 + d23
    acts = np.array([t1+f1, t2+f2, t3+f3], float)
    zacts = np.maximum(np.array([Z0 - 0.5*g*(f1**2),
                                 Z0 - 0.5*g*(f2**2),
                                 Z0 - 0.5*g*(f3**2)], float), 0.0)

    iv1 = single_smoke_intervals(theta, v, t1, f1, dt=DT_EXPORT)
    iv2 = single_smoke_intervals(theta, v, t2, f2, dt=DT_EXPORT)
    iv3 = single_smoke_intervals(theta, v, t3, f3, dt=DT_EXPORT)
    union = merge_intervals([iv1, iv2, iv3])
    total_union = sum(e - s for s, e in union)

    u = np.array([math.cos(theta), math.sin(theta)], float)
    P_drop = np.vstack([
        np.array([D1_XY0[0] + v*t1*u[0], D1_XY0[1] + v*t1*u[1], Z0]),
        np.array([D1_XY0[0] + v*t2*u[0], D1_XY0[1] + v*t2*u[1], Z0]),
        np.array([D1_XY0[0] + v*t3*u[0], D1_XY0[1] + v*t3*u[1], Z0]),
    ])
    P_act = np.vstack([
        np.array([D1_XY0[0] + v*(t1+f1)*u[0], D1_XY0[1] + v*(t1+f1)*u[1], zacts[0]]),
        np.array([D1_XY0[0] + v*(t2+f2)*u[0], D1_XY0[1] + v*(t2+f2)*u[1], zacts[1]]),
        np.array([D1_XY0[0] + v*(t3+f3)*u[0], D1_XY0[1] + v*(t3+f3)*u[1], zacts[2]]),
    ])

    # ====== 题面格式表格 ======
    # 方向角：以 x 轴为正、逆时针为正、0~360°
    theta_deg_360 = float((theta*180.0/math.pi) % 360.0)
    per_grenade_duration = [
        sum(e - s for s, e in iv1),
        sum(e - s for s, e in iv2),
        sum(e - s for s, e in iv3),
    ]
    tbl = pd.DataFrame({
        "无人机运动方向(°)": [theta_deg_360, theta_deg_360, theta_deg_360],
        "无人机运动速度(m/s)": [v, v, v],
        "烟幕干扰弹编号": [1, 2, 3],
        "烟幕干扰弹投放点的x坐标(m)": [P_drop[0,0], P_drop[1,0], P_drop[2,0]],
        "烟幕干扰弹投放点的y坐标(m)": [P_drop[0,1], P_drop[1,1], P_drop[2,1]],
        "烟幕干扰弹投放点的z坐标(m)": [P_drop[0,2], P_drop[1,2], P_drop[2,2]],
        "烟幕干扰弹起爆点的x坐标(m)": [P_act[0,0], P_act[1,0], P_act[2,0]],
        "烟幕干扰弹起爆点的y坐标(m)": [P_act[0,1], P_act[1,1], P_act[2,1]],
        "烟幕干扰弹起爆点的z坐标(m)": [P_act[0,2], P_act[1,2], P_act[2,2]],
        "有效干扰时长(s)": per_grenade_duration,
    }).astype({
        "无人机运动方向(°)": float,
        "无人机运动速度(m/s)": float,
        "烟幕干扰弹编号": int,
        "烟幕干扰弹投放点的x坐标(m)": float,
        "烟幕干扰弹投放点的y坐标(m)": float,
        "烟幕干扰弹投放点的z坐标(m)": float,
        "烟幕干扰弹起爆点的x坐标(m)": float,
        "烟幕干扰弹起爆点的y坐标(m)": float,
        "烟幕干扰弹起爆点的z坐标(m)": float,
        "有效干扰时长(s)": float,
    })

    # ====== 其他工作表（分析用） ======
    def _df_intervals(ivs: List[Tuple[float,float]]):
        if not ivs: return pd.DataFrame(columns=["start_s","end_s","duration_s"])
        return pd.DataFrame([(s,e,e-s) for s,e in ivs], columns=["start_s","end_s","duration_s"])

    plan_df = pd.DataFrame({
        "theta_rad":[theta], "theta_deg":[theta*180/math.pi], "theta_deg_360":[theta_deg_360],
        "v_mps":[v],
        "t_drop_1":[t1], "t_drop_2":[t2], "t_drop_3":[t3],
        "fuse_1":[f1], "fuse_2":[f2], "fuse_3":[f3],
        "t_act_1":[acts[0]], "t_act_2":[acts[1]], "t_act_3":[acts[2]],
        "t_stop_1":[acts[0] + min(ACTIVE_S, zacts[0]/SINK_V)],
        "t_stop_2":[acts[1] + min(ACTIVE_S, zacts[1]/SINK_V)],
        "t_stop_3":[acts[2] + min(ACTIVE_S, zacts[2]/SINK_V)],
        "z_act_1":[zacts[0]], "z_act_2":[zacts[1]], "z_act_3":[zacts[2]],
        "G1_duration":[per_grenade_duration[0]],
        "G2_duration":[per_grenade_duration[1]],
        "G3_duration":[per_grenade_duration[2]],
        "total_union_s":[total_union],
    }).astype(float)

    # ====== 写 Excel（优先 openpyxl → 次之 xlsxwriter） ======
    saved = False
    try:
        with pd.ExcelWriter("result1.xlsx", engine="openpyxl") as writer:
            tbl.to_excel(writer, index=False, sheet_name="表格")
            plan_df.to_excel(writer, index=False, sheet_name="Plan")
            pd.DataFrame({"drop_x":P_drop[:,0], "drop_y":P_drop[:,1], "drop_z":P_drop[:,2],
                          "act_x":P_act[:,0],   "act_y":P_act[:,1],   "act_z":P_act[:,2]}).astype(float)\
                .to_excel(writer, index=False, sheet_name="Grenade 1~3")
            _df_intervals(iv1).to_excel(writer, index=False, sheet_name="G1_intervals")
            _df_intervals(iv2).to_excel(writer, index=False, sheet_name="G2_intervals")
            _df_intervals(iv3).to_excel(writer, index=False, sheet_name="G3_intervals")
            _df_intervals(union).to_excel(writer, index=False, sheet_name="Union")
        saved = True
    except Exception:
        try:
            with pd.ExcelWriter("result1.xlsx", engine="xlsxwriter") as writer:
                tbl.to_excel(writer, index=False, sheet_name="表格")
                plan_df.to_excel(writer, index=False, sheet_name="Plan")
                pd.DataFrame({"drop_x":P_drop[:,0], "drop_y":P_drop[:,1], "drop_z":P_drop[:,2],
                              "act_x":P_act[:,0],   "act_y":P_act[:,1],   "act_z":P_act[:,2]}).astype(float)\
                    .to_excel(writer, index=False, sheet_name="Grenade 1~3")
                _df_intervals(iv1).to_excel(writer, index=False, sheet_name="G1_intervals")
                _df_intervals(iv2).to_excel(writer, index=False, sheet_name="G2_intervals")
                _df_intervals(iv3).to_excel(writer, index=False, sheet_name="G3_intervals")
                _df_intervals(union).to_excel(writer, index=False, sheet_name="Union")
            saved = True
        except Exception:
            print("无法写入 Excel，请安装 openpyxl 或 xlsxwriter。")
    print("\n=== Final plan (D1 → L1, 1ms 精评 | 体积遮挡判定) ===")
    _print_best("[Final]", BEST_X, total_union)
    if saved:
        print("结果已保存：result1.xlsx")

# ================== Problem 1（核对） ==================
def solve_problem1_given():
    v = 120.0
    theta_to_origin = math.atan2(0.0 - D1_XY0[1], 0.0 - D1_XY0[0])
    t_drop = 1.5
    t_fuse = 3.6
    total, _ = blocking_time_single(theta_to_origin, v, t_drop, t_fuse, dt=DT_EXPORT)
    return total

if __name__ == "__main__":
    # 问题1（题面固定参数复算）
    total1 = solve_problem1_given()
    print(f"[Problem 1] total (体积遮挡) = {total1:.3f} s")

    # 问题3（三弹最优 + 导出；体积遮挡）
    solve_problem3_with_export()

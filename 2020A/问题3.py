import pandas as pd
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, interp1d
from scipy.optimize import minimize, differential_evolution # 导入差分进化
import matplotlib.pyplot as plt
import os

# --- Matplotlib 中文显示配置 ---
plt.rcParams['font.sans-serif'] = ['SimHei']
plt.rcParams['axes.unicode_minus'] = False

# --- 0. 全局常量 ---
PRE_FURNACE_LEN = 25.0; SMALL_ZONE_LEN = 30.5; GAP_LEN = 5.0
POST_FURNACE_LEN = 25.0; NUM_ZONES = 11; AMBIENT_TEMP = 25.0
FIXED_ALPHA = 1.0

# --- 1. 环境温度模型 (已升级) ---
def get_env_temp_func_by_pos(zone_temps, alpha):
    positions = [0]; temps = [AMBIENT_TEMP]
    positions.append(PRE_FURNACE_LEN); temps.append(zone_temps.get(1, AMBIENT_TEMP))
    current_pos = PRE_FURNACE_LEN
    for i in range(1, NUM_ZONES + 1):
        positions.extend([current_pos, current_pos + SMALL_ZONE_LEN / 2, current_pos + SMALL_ZONE_LEN])
        temps.extend([zone_temps[i], zone_temps[i], zone_temps[i]])
        current_pos += SMALL_ZONE_LEN
        if i < NUM_ZONES:
            gap_temp = (zone_temps[i] + zone_temps.get(i + 1, zone_temps[i])) / 2 * alpha
            positions.append(current_pos + GAP_LEN)
            temps.append(gap_temp)
            current_pos += GAP_LEN
    positions.append(current_pos + POST_FURNACE_LEN); temps.append(AMBIENT_TEMP)
    unique_positions, unique_indices = np.unique(positions, return_index=True)
    unique_temps = np.array(temps)[unique_indices]
    return CubicSpline(unique_positions, unique_temps, extrapolate=True)

# ★★★ 核心修改 1: 使用差分进化进行更精确的标定 ★★★
def calibrate_model():
    """使用差分进化算法进行全局最优标定"""
    print(f"--- 步骤1: 开始模型标定 (使用【差分进化】全局标定, alpha = {FIXED_ALPHA}) ---")
    try:
        df_exp = pd.read_excel("附件.xlsx")
        t_exp, T_exp = df_exp['时间(s)'].values, df_exp['温度(ºC)'].values
    except FileNotFoundError:
        print("错误：'附件.xlsx' 未找到。"); return None, None
    
    exp_temps = {**{i: 175 for i in range(1, 6)}, 6: 195, 7: 235, **{i: 255 for i in range(8, 10)}, **{i: 25 for i in range(10, 12)}}
    env_temp_exp_func = get_env_temp_func_by_pos(exp_temps, alpha=FIXED_ALPHA)
    v_exp_cmps = 70.0 / 60.0

    def objective_func(k_params):
        k_heat, k_cool = k_params
        sol = solve_ivp(
            lambda t, T: (k_heat if env_temp_exp_func(v_exp_cmps * t) > T else k_cool) * (env_temp_exp_func(v_exp_cmps * t) - T),
            [t_exp[0], t_exp[-1]], [T_exp[0]], t_eval=t_exp)
        if sol.status != 0: return np.inf
        return np.sum((sol.y[0] - T_exp)**2)
    
    # 使用差分进化进行全局搜索
    bounds = [(0.001, 0.1), (0.001, 0.1)]
    result = differential_evolution(objective_func, bounds, maxiter=100, popsize=15, tol=0.01)
    
    if result.success:
        k_heat_opt, k_cool_opt = result.x
        print(f"标定成功: k_heat = {k_heat_opt:.6f}, k_cool = {k_cool_opt:.6f}, 误差: {result.fun:.2f}\n")
        return k_heat_opt, k_cool_opt
    else:
        print("标定失败。"); return None, None

# --- 2. 评估函数 (已改进) ---
def solve_and_evaluate(params, k_heat, k_cool, alpha):
    T_1_5, T_6, T_7, T_8_9, v_cmpm = params
    zone_temps = {**{i: T_1_5 for i in range(1, 6)}, 6: T_6, 7: T_7, **{i: T_8_9 for i in range(8, 10)}, **{i: 25 for i in range(10, 12)}}
    T_env_func = get_env_temp_func_by_pos(zone_temps, alpha=alpha)
    v_cmps = v_cmpm / 60.0
    total_length = PRE_FURNACE_LEN + NUM_ZONES * SMALL_ZONE_LEN + (NUM_ZONES - 1) * GAP_LEN + POST_FURNACE_LEN
    t_end = total_length / v_cmps + 120
    t_eval = np.linspace(0, t_end, int(t_end * 6) + 2)
    sol = solve_ivp(
        lambda t, T: (k_heat if T_env_func(v_cmps * t) > T else k_cool) * (T_env_func(v_cmps * t) - T),
        [0, t_end], [AMBIENT_TEMP], dense_output=True, t_eval=t_eval)
    t, T = sol.t, sol.y[0]
    metrics = {}
    slopes = np.gradient(T, t)
    peak_idx = np.argmax(T)
    metrics['peak_temp'] = T[peak_idx]
    rise_indices = np.where((t <= t[peak_idx]) & (T >= 100))[0]
    fall_indices = np.where((t >= t[peak_idx]) & (T >= 100))[0]
    metrics['max_rise_slope'] = np.max(slopes[rise_indices]) if len(rise_indices) > 0 else 0
    metrics['max_fall_slope'] = np.min(slopes[fall_indices]) if len(fall_indices) > 0 else 0
    try:
        rising_T = T[t <= t[peak_idx]]; rising_t = t[t <= t[peak_idx]]
        if rising_T.size > 1 and T[peak_idx] > 190:
            t_150_rise = np.interp(150, rising_T, rising_t)
            t_190_rise = np.interp(190, rising_T, rising_t)
            metrics['time_150_190'] = t_190_rise - t_150_rise
        else: metrics['time_150_190'] = -1
    except Exception: metrics['time_150_190'] = -1
    indices_above_217 = np.where(T > 217)[0]
    if len(indices_above_217) > 1:
        try:
            interp_func_T_t = interp1d(T, t, bounds_error=False, fill_value="extrapolate")
            t_start_217 = interp_func_T_t(217)
            interp_func_T_t_falling = interp1d(T[peak_idx:], t[peak_idx:], bounds_error=False, fill_value="extrapolate")
            t_end_217 = interp_func_T_t_falling(217)
            if t_end_217 > t_start_217:
                metrics['time_above_217'] = t_end_217 - t_start_217
                t_area_eval = np.linspace(t_start_217, t_end_217, 200)
                T_area_eval = np.interp(t_area_eval, t, T)
                metrics['area_217'] = np.trapezoid(T_area_eval - 217, t_area_eval)
            else: metrics['time_above_217'] = 0; metrics['area_217'] = 0
        except ValueError: metrics['time_above_217'] = 0; metrics['area_217'] = 0
    else: metrics['time_above_217'] = 0; metrics['area_217'] = 0
    return metrics, t, T

# --- 3. 目标函数 (已加强惩罚) ---
def objective_for_optimizer(params, k_heat, k_cool, alpha):
    metrics, _, _ = solve_and_evaluate(params, k_heat, k_cool, alpha)
    cost = metrics.get('area_217', 1e9)
    penalty = 0
    penalty += max(0, metrics['peak_temp'] - 250)**2
    penalty += max(0, 240 - metrics['peak_temp'])**2
    penalty += max(0, metrics['max_rise_slope'] - 3)**2
    penalty += max(0, -3 - metrics['max_fall_slope'])**2
    if metrics['time_150_190'] != -1 and metrics['time_150_190'] > 0:
        penalty += max(0, metrics['time_150_190'] - 120)**2
        penalty += max(0, 60 - metrics['time_150_190'])**2
    else:
        penalty += 20000 
    penalty += max(0, metrics['time_above_217'] - 90)**2
    penalty += max(0, 40 - metrics['time_above_217'])**2
    return cost + 5000 * penalty

# --- 4. 优化求解主函数 ---
def solve_question_3(k_heat, k_cool, alpha):
    print(f"\n--- 步骤2: 开始解决问题三 (最终策略：PSO + 局部精调) ---")
    
    lower_bounds = [155, 175, 215, 235, 65]
    upper_bounds = [195, 215, 255, 275, 100]
    bounds = (np.array(lower_bounds), np.array(upper_bounds))
    
    # 封装目标函数以适应不同优化器
    objective_with_params = lambda p: objective_for_optimizer(p, k_heat, k_cool, alpha)

    # 阶段一：PSO全局搜索
    try:
        import pyswarms as ps
        from pyswarms.single import LocalBestPSO
        print("PSO全局搜索开始...")
        options = {'c1': 1.5, 'c2': 1.5, 'w': 0.8, 'k': 5, 'p': 2}
        optimizer = LocalBestPSO(n_particles=150, dimensions=5, options=options, bounds=bounds)
        # 为pyswarms封装目标函数
        pso_objective = lambda p_array: np.array([objective_with_params(p) for p in p_array])
        cost_pso, pos_pso = optimizer.optimize(pso_objective, iters=300, verbose=True)
        print(f"PSO搜索完成，找到的最优位置成本: {cost_pso:.2f}")
    except ImportError:
        print("错误：pyswarms库未安装。跳过PSO阶段。")
        pos_pso = np.mean(bounds, axis=0) # 如果没有pso，从中间点开始

    # ★★★ 核心修改 2: 阶段二：局部优化器进行精细调整 ★★★
    print("\n局部优化器(L-BFGS-B)开始精细搜索...")
    local_bounds = list(zip(lower_bounds, upper_bounds))
    result_local = minimize(objective_with_params, 
                              x0=pos_pso, # 从PSO找到的最佳点开始
                              method='L-BFGS-B', 
                              bounds=local_bounds, 
                              options={'maxiter': 200, 'ftol': 1e-9})
    
    pos = result_local.x
    print("局部精调完成。")

    print("\n--- 最终优化结果 ---")
    final_metrics, t_opt, T_opt = solve_and_evaluate(pos, k_heat, k_cool, alpha)
    print(f"最小目标面积 (Area > 217°C): {final_metrics['area_217']:.2f} °C·s")
    print("\n最优参数设定:")
    print(f"  - 小温区1-5温度: {pos[0]:.2f} °C")
    print(f"  - 小温区6温度:   {pos[1]:.2f} °C")
    print(f"  - 小温区7温度:   {pos[2]:.2f} °C")
    print(f"  - 小温区8-9温度: {pos[3]:.2f} °C")
    print(f"  - 传送带速度:    {pos[4]:.2f} cm/min")
    print("\n最优参数下的制程指标 (验证):")
    print(f"  - 峰值温度: {final_metrics['peak_temp']:.2f} °C (约束: 240-250)")
    print(f"  - 大于217°C 时间: {final_metrics['time_above_217']:.2f} s (约束: 40-90)")
    print(f"  - 150-190°C 上升时间: {final_metrics['time_150_190']:.2f} s (约束: 60-120)")
    print(f"  - 最大上升斜率: {final_metrics['max_rise_slope']:.2f} °C/s (约束: 0-3)")
    print(f"  - 最大下降斜率: {final_metrics['max_fall_slope']:.2f} °C/s (约束: -3-0)")
    
    # ★★★ 核心修改 3: 修正绘图部分的变量名错误 ★★★
    plt.figure(figsize=(14, 8))
    plt.plot(t_opt, T_opt, label='最优炉温曲线', color='r', linewidth=2)
    plt.axhline(y=217, color='g', linestyle='--', label='液相线温度 (217°C)')
    peak_idx_plot = np.argmax(T_opt) # 使用T_opt重新计算
    if len(np.where(T_opt > 217)[0]) > 1 and final_metrics['time_above_217'] > 0:
        t_start_fill = np.interp(217, T_opt[:peak_idx_plot], t_opt[:peak_idx_plot])
        t_end_fill = np.interp(217, T_opt[peak_idx_plot:][::-1], t_opt[peak_idx_plot:][::-1]) # 反转数组以正确插值下降段
        if t_end_fill > t_start_fill:
            t_fill = np.linspace(t_start_fill, t_end_fill, 200)
            T_fill = np.interp(t_fill, t_opt, T_opt)
            plt.fill_between(t_fill, 217, T_fill, color='skyblue', alpha=0.6, label=f'最小化面积 = {final_metrics["area_217"]:.2f} °C·s')
    plt.title(f'问题三：最优炉温曲线')
    plt.xlabel('时间 (s)'); plt.ylabel('温度 (°C)'); plt.grid(True); plt.legend()
    plt.show()

if __name__ == "__main__":
    k_heat_calibrated, k_cool_calibrated = calibrate_model()
    if k_heat_calibrated is not None:
        solve_question_3(k_heat_calibrated, k_cool_calibrated, FIXED_ALPHA)
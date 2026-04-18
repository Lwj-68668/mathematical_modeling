import pandas as pd
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, differential_evolution
import matplotlib.pyplot as plt
import os
import time
import multiprocessing
from functools import partial

# --- Matplotlib 中文显示配置 ---
plt.rcParams['font.sans-serif'] = ['SimHei']
plt.rcParams['axes.unicode_minus'] = False

# --- 0. 全局常量 (不变) ---
PRE_FURNACE_LEN = 25.0
SMALL_ZONE_LEN = 30.5
GAP_LEN = 5.0
POST_FURNACE_LEN = 25.0
NUM_ZONES = 11
AMBIENT_TEMP = 25.0

# --- 1. 模型标定 (不变) ---
def calibrate_model():
    print("--- 步骤1: 开始模型标定 ---")
    try:
        df_exp = pd.read_excel("附件.xlsx")
        t_exp, T_exp = df_exp['时间(s)'].values, df_exp['温度(ºC)'].values
    except FileNotFoundError:
        print("错误：'附件.xlsx' 未找到。")
        return None, None
    exp_temps = {**{i: 175 for i in range(1, 6)}, 6: 195, 7: 235, **{i: 255 for i in range(8, 10)}, **{i: 25 for i in range(10, 12)}}
    env_temp_exp_func = get_env_temp_func_by_pos(exp_temps)
    v_exp_cmps = 70.0 / 60.0
    def objective_func(k_params):
        sol = solve_ivp(
            lambda t, T: (k_params[0] if env_temp_exp_func(v_exp_cmps * t) > T else k_params[1]) * (env_temp_exp_func(v_exp_cmps * t) - T),
            [t_exp[0], t_exp[-1]], [T_exp[0]], t_eval=t_exp
        )
        return np.sum((sol.y[0] - T_exp)**2)
    result = minimize(objective_func, [0.01, 0.01], method='Nelder-Mead', options={'fatol': 1e-8})
    if result.success:
        k_heat_opt, k_cool_opt = result.x
        print(f"标定成功: k_heat = {k_heat_opt:.6f}, k_cool = {k_cool_opt:.6f}\n")
        return k_heat_opt, k_cool_opt
    else:
        print("标定失败。")
        return None, None

# --- 2. 核心建模与评估函数 (不变) ---
def get_env_temp_func_by_pos(zone_temps):
    positions = [0]; temps = [AMBIENT_TEMP]
    positions.append(PRE_FURNACE_LEN / 2); temps.append(AMBIENT_TEMP + (zone_temps.get(1, AMBIENT_TEMP) - AMBIENT_TEMP) * 0.5)
    current_pos = PRE_FURNACE_LEN
    for i in range(1, NUM_ZONES + 1):
        positions.append(current_pos + SMALL_ZONE_LEN / 2); temps.append(zone_temps[i])
        current_pos += SMALL_ZONE_LEN
        if i < NUM_ZONES:
            gap_center_pos = current_pos + GAP_LEN / 2
            gap_temp = (zone_temps[i] + zone_temps.get(i + 1, zone_temps[i])) / 2
            positions.append(gap_center_pos); temps.append(gap_temp)
            current_pos += GAP_LEN
    positions.append(current_pos + POST_FURNACE_LEN / 2); temps.append(AMBIENT_TEMP + (zone_temps.get(NUM_ZONES, AMBIENT_TEMP) - AMBIENT_TEMP) * 0.5)
    furnace_total_len = current_pos + POST_FURNACE_LEN
    positions.append(furnace_total_len); temps.append(AMBIENT_TEMP)
    unique_positions, unique_indices = np.unique(positions, return_index=True)
    unique_temps = np.array(temps)[unique_indices]
    return CubicSpline(unique_positions, unique_temps, extrapolate=True)

def solve_and_evaluate(params, k_heat, k_cool):
    T_1_5, T_6, T_7, T_8_9, v_cmpm = params
    zone_temps = {**{i: T_1_5 for i in range(1, 6)}, 6: T_6, 7: T_7, **{i: T_8_9 for i in range(8, 10)}, **{i: AMBIENT_TEMP for i in range(10, 12)}}
    T_env_func = get_env_temp_func_by_pos(zone_temps)
    v_cmps = v_cmpm / 60.0
    total_length = PRE_FURNACE_LEN + NUM_ZONES * SMALL_ZONE_LEN + (NUM_ZONES - 1) * GAP_LEN + POST_FURNACE_LEN
    t_end = total_length / v_cmps + 100
    t_eval = np.linspace(0, t_end, int(t_end * 5) + 2)
    sol = solve_ivp(
        lambda t, T: (k_heat if T_env_func(v_cmps * t) > T else k_cool) * (T_env_func(v_cmps * t) - T),
        [0, t_end], [AMBIENT_TEMP], dense_output=True, t_eval=t_eval
    )
    t, T = sol.t, sol.y[0]
    metrics = {}
    slopes = np.gradient(T, t)
    peak_idx = np.argmax(T)
    metrics['peak_temp'] = T[peak_idx]
    t_peak = t[peak_idx]
    rise_indices = np.where((t <= t_peak) & (T > 100))[0]
    fall_indices = np.where((t >= t_peak) & (T > 100))[0]
    metrics['max_rise_slope'] = np.max(slopes[rise_indices]) if len(rise_indices) > 0 else 0
    metrics['max_fall_slope'] = np.min(slopes[fall_indices]) if len(fall_indices) > 0 else 0
    t_150_rise_indices = np.where((T[:-1] < 150) & (T[1:] >= 150) & (t[1:] < t_peak))[0]
    t_190_rise_indices = np.where((T[:-1] < 190) & (T[1:] >= 190) & (t[1:] < t_peak))[0]
    if len(t_150_rise_indices) > 0 and len(t_190_rise_indices) > 0:
        t_150 = t[t_150_rise_indices[0]] + (150 - T[t_150_rise_indices[0]]) / (T[t_150_rise_indices[0]+1] - T[t_150_rise_indices[0]]) * (t[t_150_rise_indices[0]+1] - t[t_150_rise_indices[0]])
        t_190 = t[t_190_rise_indices[0]] + (190 - T[t_190_rise_indices[0]]) / (T[t_190_rise_indices[0]+1] - T[t_190_rise_indices[0]]) * (t[t_190_rise_indices[0]+1] - t[t_190_rise_indices[0]])
        metrics['time_150_190'] = t_190 - t_150
    else:
        metrics['time_150_190'] = -1
    indices_above_217 = np.where(T > 217)[0]
    if len(indices_above_217) > 1:
        t_start_217_idx, t_end_217_idx = indices_above_217[0], indices_above_217[-1]
        t_start_217 = t[t_start_217_idx-1] + (217 - T[t_start_217_idx-1]) / (T[t_start_217_idx] - T[t_start_217_idx-1]) * (t[t_start_217_idx] - t[t_start_217_idx-1])
        t_end_217 = t[t_end_217_idx] + (217 - T[t_end_217_idx]) / (T[t_end_217_idx+1] - T[t_end_217_idx]) * (t[t_end_217_idx+1] - t[t_end_217_idx])
        metrics['time_above_217'] = t_end_217 - t_start_217
        valid_indices = np.where((t >= t_start_217) & (t <= t_end_217))[0]
        metrics['area_total'] = np.trapz(T[valid_indices] - 217, t[valid_indices])
        rise_mask, fall_mask = (t >= t_start_217) & (t <= t_peak), (t >= t_peak) & (t <= t_end_217)
        area_rise, area_fall = np.trapz(T[rise_mask] - 217, t[rise_mask]), np.trapz(T[fall_mask] - 217, t[fall_mask])
        metrics['symmetry_indicator'] = abs(area_rise - area_fall)
    else:
        metrics['time_above_217'], metrics['area_total'], metrics['symmetry_indicator'] = 0, 0, 0
    return metrics

# --- 3. 通用目标函数 (不变) ---
def objective_function_q4(params, k_heat, k_cool, A_norm, S_norm, weight):
    metrics = solve_and_evaluate(params, k_heat, k_cool)
    area_norm = metrics.get('area_total', 1e9) / A_norm
    sym_norm = metrics.get('symmetry_indicator', 1e9) / S_norm
    cost = weight * area_norm + (1 - weight) * sym_norm
    penalty = 0
    PENALTY_WEIGHT = 1000
    penalty += max(0, metrics['peak_temp'] - 250) + max(0, 240 - metrics['peak_temp'])
    penalty += max(0, metrics['max_rise_slope'] - 3)
    penalty += max(0, -3 - metrics['max_fall_slope'])
    if metrics['time_150_190'] != -1:
        penalty += max(0, metrics['time_150_190'] - 120) + max(0, 60 - metrics['time_150_190'])
    else:
        penalty += 100
    penalty += max(0, metrics['time_above_217'] - 90) + max(0, 40 - metrics['time_above_217'])
    return cost + PENALTY_WEIGHT * penalty

# --- 4. [竞赛级] 核心求解器 ---
class ParetoArchive:
    """一个用于存储和管理帕累托最优解的档案库"""
    def __init__(self):
        self.solutions = []

    def add(self, new_solution):
        """
        向档案库中添加一个新解。
        如果新解被现有解支配，则不添加。
        如果新解支配了现有解，则移除被支配的解。
        """
        new_metrics = new_solution['metrics']
        # 检查新解是否被任何现有解支配
        for sol in self.solutions:
            sol_metrics = sol['metrics']
            # 如果现有解在两个目标上都不劣于新解，则新解被支配
            if sol_metrics['area_total'] <= new_metrics['area_total'] and \
               sol_metrics['symmetry_indicator'] <= new_metrics['symmetry_indicator']:
                return False # 不添加

        # 移除被新解支配的现有解
        self.solutions = [sol for sol in self.solutions 
                          if not (new_metrics['area_total'] <= sol['metrics']['area_total'] and 
                                  new_metrics['symmetry_indicator'] <= sol['metrics']['symmetry_indicator'])]
        
        # 添加新解
        self.solutions.append(new_solution)
        return True

    def get_solutions(self):
        # 按面积排序后返回
        return sorted(self.solutions, key=lambda x: x['metrics']['area_total'])

def solve_for_competition(k_heat, k_cool, A_norm, S_norm, num_workers):
    print("\n" + "="*60)
    print(f" 竞赛级求解器启动 (使用 {num_workers} 个CPU核心)")
    print("="*60)

    bounds = [(165, 185), (185, 205), (225, 245), (245, 265), (65, 100)]
    archive = ParetoArchive()

    # 策略1: 更激进的参数
    DE_MAX_ITER = 200
    DE_POPSIZE = 20

    # 策略2: 探索多个权重
    # 我们使用更密集的权重来更好地描绘帕累托前沿
    weights_to_test = np.linspace(0, 1, 11) # 测试11个权重，包括0和1

    total_start_time = time.time()

    for i, weight in enumerate(weights_to_test):
        print(f"\n--- 探索权重 w = {weight:.2f} ({i+1}/{len(weights_to_test)}) ---")
        
        # 策略3: 混合策略 - DE进行全局搜索
        result = differential_evolution(
            func=objective_function_q4,
            bounds=bounds,
            args=(k_heat, k_cool, A_norm, S_norm, weight),
            strategy='best1bin',
            maxiter=DE_MAX_ITER,
            popsize=DE_POPSIZE,
            tol=0.01,
            mutation=(0.5, 1),
            recombination=0.7,
            disp=False, # 竞赛时关闭详细输出以保持整洁
            workers=num_workers
        )
        
        if result.success or result.fun < 1.0: # 即使未正式收敛，只要成本合理就接受
            # 评估找到的最优解
            metrics = solve_and_evaluate(result.x, k_heat, k_cool)
            
            # 检查解是否有效（所有指标都计算成功）
            if all(k in metrics for k in ['area_total', 'symmetry_indicator']):
                solution_candidate = {
                    'weight': weight,
                    'params': result.x,
                    'metrics': metrics
                }
                # 添加到帕累托档案库
                was_added = archive.add(solution_candidate)
                if was_added:
                    print(f"  找到新的帕累托最优解! Area={metrics['area_total']:.2f}, Symmetry={metrics['symmetry_indicator']:.2f}")
                else:
                    print("  找到的解被现有解支配，已忽略。")
            else:
                print("  找到的解无效（指标计算失败）。")
        else:
            print(f"  权重 w={weight:.2f} 的优化未找到有效解。")

    total_duration = time.time() - total_start_time
    print(f"\n--- 竞赛求解完成，总耗时: {total_duration / 60:.2f} 分钟 ---")

    # 获取最终的帕累托最优解集
    final_solutions = archive.get_solutions()

    # 绘制最终的帕累托前沿
    if final_solutions:
        areas = [s['metrics']['area_total'] for s in final_solutions]
        symmetries = [s['metrics']['symmetry_indicator'] for s in final_solutions]
        
        plt.figure(figsize=(12, 8))
        plt.plot(areas, symmetries, 'o-', color='r', markersize=8, label='最终帕累托最优前沿')
        for s in final_solutions:
            plt.text(s['metrics']['area_total'], s['metrics']['symmetry_indicator']+0.5, f"w={s['weight']:.2f}", ha='center', fontsize=9)
        
        plt.title('最终帕累托前沿：面积 vs. 对称性', fontsize=16)
        plt.xlabel('总面积 (> 217°C) [°C·s]', fontsize=12)
        plt.ylabel('对称性指标 [°C·s]', fontsize=12)
        plt.grid(True, linestyle='--')
        plt.gca().invert_xaxis()
        plt.gca().invert_yaxis()
        plt.legend()
        plt.show()
    else:
        print("未找到任何帕累托最优解。")

    return final_solutions

# --- 主程序入口 ---
if __name__ == "__main__":
    cpu_cores = os.cpu_count() or 4
    print(f"检测到 {cpu_cores} 个CPU核心，将用于并行计算。")

    # 步骤1: 标定
    k_heat_calibrated, k_cool_calibrated = calibrate_model()
    
    if k_heat_calibrated is not None:
        # 步骤2: 计算基准值
        print("\n--- 计算归一化基准值 ---")
        params_q3 = [175.71, 197.10, 230.89, 264.37, 74.35]
        metrics_q3 = solve_and_evaluate(params_q3, k_heat_calibrated, k_cool_calibrated)
        A_norm_val = metrics_q3['area_total']
        S_norm_val = metrics_q3['symmetry_indicator']
        print(f"基准值: Area_norm = {A_norm_val:.2f}, Symmetry_norm = {S_norm_val:.2f}")

        # 步骤3: 运行竞赛级求解器
        final_pareto_solutions = solve_for_competition(k_heat_calibrated, k_cool_calibrated, A_norm_val, S_norm_val, num_workers=cpu_cores)

        # 步骤4: 结果展示与选择
        print("\n" + "="*60)
        print(" 最终帕累托最优解集")
        print("="*60)
        print(f"{'权重(w)':<10} {'面积':<15} {'对称性':<15} {'参数 (T1-5, T6, T7, T8-9, v)':<50}")
        print("-"*100)
        for sol in final_pareto_solutions:
            params_str = ", ".join([f"{p:.2f}" for p in sol['params']])
            print(f"{sol['weight']:<10.2f} {sol['metrics']['area_total']:<15.2f} {sol['metrics']['symmetry_indicator']:<15.2f} {params_str}")
        
        # 竞赛提交选择：通常选择一个平衡点，或者根据题目侧重点选择
        if final_pareto_solutions:
            # 选择一个“拐点”作为推荐解，这里简单选择中间的解
            recommended_solution = final_pareto_solutions[len(final_pareto_solutions) // 2]
            print("\n" + "*"*60)
            print(" 推荐最优解 (平衡点):")
            print("*"*60)
            rec_metrics = recommended_solution['metrics']
            rec_params = recommended_solution['params']
            print(f"  - 权重: {recommended_solution['weight']:.2f}")
            print(f"  - 总面积: {rec_metrics['area_total']:.2f} °C·s")
            print(f"  - 对称性指标: {rec_metrics['symmetry_indicator']:.2f} °C·s")
            print("\n  最优工艺参数:")
            print(f"    - 小温区1-5温度: {rec_params[0]:.2f} °C")
            print(f"    - 小温区6温度:   {rec_params[1]:.2f} °C")
            print(f"    - 小温区7温度:   {rec_params[2]:.2f} °C")
            print(f"    - 小温区8-9温度: {rec_params[3]:.2f} °C")
            print(f"    - 传送带速度:    {rec_params[4]:.2f} cm/min")
            print("\n  在该参数下的制程指标:")
            print(f"    - 峰值温度: {rec_metrics['peak_temp']:.2f} °C")
            print(f"    - 大于217°C 时间: {rec_metrics['time_above_217']:.2f} s")
            print(f"    - 150-190°C 上升时间: {rec_metrics['time_150_190']:.2f} s")
            print(f"    - 最大上升斜率: {rec_metrics['max_rise_slope']:.2f} °C/s")
            print(f"    - 最大下降斜率: {rec_metrics['max_fall_slope']:.2f} °C/s")
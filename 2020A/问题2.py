import pandas as pd
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
import matplotlib.pyplot as plt
import os

# --- Matplotlib 中文显示配置 ---
plt.rcParams['font.sans-serif'] = ['SimHei']  # 指定默认字体为黑体
plt.rcParams['axes.unicode_minus'] = False    # 解决保存图像时负号'-'显示为方块的问题
# 如果SimHei字体找不到，可以尝试其他常见字体，如 'Microsoft YaHei', 'FangSong' 等
# 或者确保系统安装了SimHei字体

# --- 0. 全局常量 ---
# 炉子几何尺寸 (cm)
PRE_FURNACE_LEN = 25.0
SMALL_ZONE_LEN = 30.5
GAP_LEN = 5.0
POST_FURNACE_LEN = 25.0
NUM_ZONES = 11
AMBIENT_TEMP = 25.0 # 车间温度

# --- 1. 核心建模函数 ---

def get_env_temp_func_by_pos(zone_temps):
    """
    根据各温区设定温度，构建一个基于位置x的平滑环境温度函数 T_env(x)。
    使用三次样条插值来模拟温区边界的平滑过渡。
    """
    positions = [0]  # 炉子入口位置
    temps = [AMBIENT_TEMP]

    # 炉前区域中点温度的近似处理
    # 考虑炉前区域从车间温度平滑过渡到第一个小温区
    positions.append(PRE_FURNACE_LEN / 2)
    # 炉前区域的温度可以近似为环境温度和第一个温区设定温度的加权平均，或者直接设定一个过渡值
    # 这里我们简单地让它趋向于第一个温区设定的温度，或者使用一个更平滑的起点
    # 为了简化，我们让炉前区域的起点是环境温度，炉前区域中点作为第一个采样点，它的温度接近第一个温区的设定
    temps.append(AMBIENT_TEMP + (zone_temps.get(1, AMBIENT_TEMP) - AMBIENT_TEMP) * 0.5) # 简单取个中间值

    current_pos = PRE_FURNACE_LEN
    for i in range(1, NUM_ZONES + 1):
        # 温区中点
        positions.append(current_pos + SMALL_ZONE_LEN / 2)
        temps.append(zone_temps[i])
        current_pos += SMALL_ZONE_LEN

        # 间隙区中点 (如果不是最后一个温区)
        if i < NUM_ZONES:
            gap_center_pos = current_pos + GAP_LEN / 2
            # 间隙温度设为相邻温区温度的平均值
            gap_temp = (zone_temps[i] + zone_temps[i+1]) / 2
            positions.append(gap_center_pos)
            temps.append(gap_temp)
            current_pos += GAP_LEN

    # 炉后区域中点温度的近似处理
    # 炉后区域从最后一个温区设定温度平滑过渡回车间温度
    positions.append(current_pos + POST_FURNACE_LEN / 2)
    temps.append(AMBIENT_TEMP + (zone_temps.get(NUM_ZONES, AMBIENT_TEMP) - AMBIENT_TEMP) * 0.5) # 简单取个中间值
    
    # 炉子出口
    furnace_total_len = current_pos + POST_FURNACE_LEN
    positions.append(furnace_total_len)
    temps.append(AMBIENT_TEMP) # 最终回到环境温度

    # 确保positions是严格单调递增的
    # 有时候由于浮点数误差或逻辑问题，可能会有重复或非单调点
    # 这里通过转换成数组并排序，然后去除重复点来确保
    unique_positions, unique_indices = np.unique(positions, return_index=True)
    unique_temps = np.array(temps)[unique_indices]

    return CubicSpline(unique_positions, unique_temps, extrapolate=True) # extrapolate=True 允许在定义域外进行插值

def solve_temp_curve_for_ode(t_span, t_eval, v_cm_per_min, T_env_func, k_heat, k_cool):
    """
    通用ODE求解器，用于根据给定的参数和环境温度函数计算炉温曲线。
    
    参数:
    t_span (tuple): (t_start, t_end) 积分时间范围。
    t_eval (array): 需要计算温度的时间点数组。
    v_cm_per_min (float): 传送带速度 (cm/min)。
    T_env_func (CubicSpline): 基于位置x的环境温度函数。
    k_heat (float): 加热系数。
    k_cool (float): 冷却系数。
    
    返回:
    tuple: (时间点数组, 温度数组)
    """
    v_cm_per_s = v_cm_per_min / 60.0
    
    def ode_func(t, T):
        pos = v_cm_per_s * t
        env_temp = T_env_func(pos)
        
        # 根据加热或冷却选择不同的热交换系数
        k = k_heat if env_temp > T else k_cool
        return k * (env_temp - T)

    # 求解微分方程
    sol = solve_ivp(
        fun=ode_func,
        t_span=t_span,
        y0=[AMBIENT_TEMP], # 初始温度为车间环境温度
        dense_output=True,
        t_eval=t_eval
    )
    return sol.t, sol.y[0]

# --- 2. 第一步：模型标定 ---

def calibrate_model():
    """
    使用附件数据标定热交换系数 k_heat 和 k_cool。
    """
    print("--- 开始第一步：模型标定 ---")
    
    # 2.1 加载实验数据
    try:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        excel_path = os.path.join(script_dir, '附件.xlsx')
        df_exp = pd.read_excel(excel_path)
        # 注意：这里假设附件中的时间是从0开始的，并且温度传感器在30ºC时开始工作
        # 但竞赛题目说的是“电路板进入回焊炉开始计时”，所以我们认为0时刻对应炉子入口
        # 而附件数据中第一个温度是30ºC，所以理论上来说，时间0s可能并不是实际的开始
        # 但为了模型简化和与附件数据对齐，我们直接使用附件中的时间点
        t_exp_raw = df_exp['时间(s)'].values
        T_exp_raw = df_exp['温度(ºC)'].values

        # 筛选出温度在30度及以上的数据点，并根据题目“温度传感器在焊接区域中心的温度达到30ºC时开始工作”来处理
        # 认为附件数据已经是从30C开始的，所以直接用
        # 如果需要更严格，可以找到第一个 >=30C 的点作为起始
        # current_idx = np.where(T_exp_raw >= 30)[0][0]
        # t_exp = t_exp_raw[current_idx:] - t_exp_raw[current_idx] # 时间归零
        # T_exp = T_exp_raw[current_idx:]
        t_exp = t_exp_raw
        T_exp = T_exp_raw

        print(f"成功从 '{excel_path}' 加载 {len(df_exp)} 条实验数据。")
        print(f"实验数据时间范围: {t_exp[0]:.2f}s - {t_exp[-1]:.2f}s")
    except FileNotFoundError:
        print(f"错误：未找到 '附件.xlsx'。请确保文件在脚本所在目录。")
        return None, None
    except KeyError:
        print("错误：Excel文件中列名不正确，应为 '时间(s)' 和 '温度(ºC)'。")
        return None, None

    # 2.2 定义实验条件 (来自题目描述)
    v_exp = 70.0  # cm/min
    zone_temps_exp = {
        1: 175, 2: 175, 3: 175, 4: 175, 5: 175,
        6: 195,
        7: 235,
        8: 255, 9: 255,
        10: 25, 11: 25
    }
    T_env_func_exp = get_env_temp_func_by_pos(zone_temps_exp)

    # 2.3 定义目标函数 (残差平方和)
    def objective_function(k_params):
        k_heat, k_cool = k_params
        # 约束k_heat和k_cool必须是正数
        if k_heat <= 0 or k_cool <= 0:
            return np.inf # 返回无穷大，表示这是一个无效的参数组合

        # 使用模型预测温度
        # 这里需要注意，t_exp可能不是等间隔的，但solve_ivp的t_eval可以接受任意数组
        _, T_model = solve_temp_curve_for_ode(
            t_span=[t_exp[0], t_exp[-1]], # 积分范围为实验数据的时间范围
            t_eval=t_exp,                  # 在实验数据的时间点进行评估
            v_cm_per_min=v_exp,
            T_env_func=T_env_func_exp,
            k_heat=k_heat,
            k_cool=k_cool
        )
        
        # 确保预测的T_model和T_exp长度一致
        if len(T_model) != len(T_exp):
            # 这通常不应该发生，除非t_eval和t_exp长度不一致
            # 或者solve_ivp在某些极端情况下没有返回所有requested t_eval points
            print(f"警告: 模型预测点数 {len(T_model)} 与实验数据点数 {len(T_exp)} 不匹配。")
            return np.inf

        # 计算并返回误差 (残差平方和)
        error = np.sum((T_model - T_exp)**2)
        # print(f"  测试参数 k_heat={k_heat:.5f}, k_cool={k_cool:.5f} -> 误差(SSR)={error:.2f}") # 打印信息方便调试
        return error

    # 2.4 使用优化器寻找最优k值
    print("\n开始使用优化算法寻找最佳 k_heat 和 k_cool...")
    initial_guess = [0.01, 0.01]  # 初始猜测值，根据经验或文献
    bounds = ((1e-5, 0.1), (1e-5, 0.1)) # 为k值设置合理的正数范围 (避免除以零或负数)

    # L-BFGS-B 是一种支持边界约束的优化算法，适用于非线性最小二乘问题
    result = minimize(
        fun=objective_function,
        x0=initial_guess,
        method='L-BFGS-B',
        bounds=bounds,
        options={'disp': True, 'ftol': 1e-10, 'maxiter': 1000} # 提高精度和最大迭代次数
    )

    if result.success:
        k_heat_opt, k_cool_opt = result.x
        print("\n--- 标定完成 ---")
        print(f"最优加热系数 k_heat: {k_heat_opt:.6f} s⁻¹")
        print(f"最优冷却系数 k_cool: {k_cool_opt:.6f} s⁻¹")
        print(f"最小残差平方和 (SSR): {result.fun:.2f}")
    else:
        print("\n--- 标定失败 ---")
        print(f"优化器未成功收敛: {result.message}")
        k_heat_opt, k_cool_opt = None, None

    # 2.5 可视化验证标定结果
    if k_heat_opt is not None and k_cool_opt is not None:
        _, T_model_fitted = solve_temp_curve_for_ode(
            t_span=[t_exp[0], t_exp[-1]],
            t_eval=t_exp,
            v_cm_per_min=v_exp,
            T_env_func=T_env_func_exp,
            k_heat=k_heat_opt,
            k_cool=k_cool_opt
        )
        
        plt.figure(figsize=(12, 7))
        plt.plot(t_exp, T_exp, 'o', label='实验数据', markersize=3, alpha=0.7)
        plt.plot(t_exp, T_model_fitted, 'r-', label='模型拟合曲线', linewidth=2)
        plt.title('模型标定结果验证：实验数据与模型拟合')
        plt.xlabel('时间 (s)')
        plt.ylabel('温度 (°C)')
        plt.legend()
        plt.grid(True)
        plt.show()

    return k_heat_opt, k_cool_opt

# --- 3. 制程界限检查函数 ---
def check_process_limits(t, T):
    """
    检查给定的炉温曲线是否满足所有制程界限。
    返回 (是否满足, 各项指标详情)
    """
    results = {}
    is_valid = True

    # 1. 斜率 (导数)
    # np.gradient 默认使用中心差分，对于边缘点使用单边差分
    # 为了避免采样间隔过大导致斜率计算不准确，确保t_eval的间隔足够小
    slopes = np.gradient(T, t)
    
    # 排除初始和结束阶段的异常斜率
    # 比如刚进入炉子时，温度从25度骤升，斜率会非常大，这不是我们关心的“过程”斜率
    # 我们可以设定一个温度门槛，例如在温度高于50C或100C后才计算斜率
    
    # 定义一个温度范围，在其中计算斜率，例如100C到峰值温度下降到100C
    # 找到峰值温度点
    peak_idx = np.argmax(T)
    
    # 上升斜率：在峰值点之前且温度高于100C的区间
    rise_indices = np.where((t <= t[peak_idx]) & (T > 100))[0]
    if len(rise_indices) > 0:
        results['max_rise_slope'] = np.max(slopes[rise_indices])
    else:
        results['max_rise_slope'] = 0 # 没有明显上升段或温度过低
    
    # 下降斜率：在峰值点之后且温度高于100C的区间
    fall_indices = np.where((t >= t[peak_idx]) & (T > 100))[0]
    if len(fall_indices) > 0:
        results['max_fall_slope'] = np.min(slopes[fall_indices])
    else:
        results['max_fall_slope'] = 0 # 没有明显下降段或温度过低

    # 检查斜率界限
    if not (0 <= results['max_rise_slope'] <= 3):
        is_valid = False
    if not (-3 <= results['max_fall_slope'] <= 0):
        is_valid = False

    # 2. 峰值温度
    results['peak_temp'] = np.max(T)
    if not (240 <= results['peak_temp'] <= 250):
        is_valid = False

    # 3. 温度上升过程中在150ºC~190ºC的时间
    # 需要找到上升段，即斜率 > 0 的部分
    # 找到第一次T达到150C和190C的时间点 (只在上升阶段考虑)
    t_150_rise = None
    t_190_rise = None
    for i in range(1, len(t)):
        if slopes[i] > 0: # 确保在上升段
            if T[i-1] < 150 and T[i] >= 150:
                # 线性插值找到精确时间点
                t_150_rise = t[i-1] + (t[i] - t[i-1]) * (150 - T[i-1]) / (T[i] - T[i-1])
            if T[i-1] < 190 and T[i] >= 190:
                t_190_rise = t[i-1] + (t[i] - t[i-1]) * (190 - T[i-1]) / (T[i] - T[i-1])
                
            if t_150_rise is not None and t_190_rise is not None:
                break # 找到了就退出
                
    if t_150_rise is not None and t_190_rise is not None and t_190_rise > t_150_rise:
        results['time_150_190'] = t_190_rise - t_150_rise
    else:
        results['time_150_190'] = 0 # 未达到条件或无法计算
        is_valid = False # 认为不满足要求
    
    if not (60 <= results['time_150_190'] <= 120):
        is_valid = False

    # 4. 温度大于217ºC的时间
    # 找到所有温度大于217C的时间点
    indices_above_217 = np.where(T > 217)[0]
    
    if len(indices_above_217) > 0:
        # 获取第一个和最后一个满足条件的时间点
        t_start_217 = t[indices_above_217[0]]
        t_end_217 = t[indices_above_217[-1]]
        results['time_above_217'] = t_end_217 - t_start_217
    else:
        results['time_above_217'] = 0 # 没有达到217度
        is_valid = False # 认为不满足要求

    if not (40 <= results['time_above_217'] <= 90):
        is_valid = False
        
    return is_valid, results

# --- 4. 第二步：求解问题二 ---

def solve_question_2(k_heat, k_cool):
    """
    使用标定好的k值，通过二分法寻找问题二的最大允许速度。
    """
    if k_heat is None or k_cool is None:
        print("无法解决问题二，因为模型标定失败。")
        return

    print("\n--- 开始第二步：求解问题二 ---")
    
    # 4.1 问题二的温区设定 (来自题目描述)
    zone_temps_q2 = {
        1: 182, 2: 182, 3: 182, 4: 182, 5: 182,
        6: 203,
        7: 237,
        8: 254, 9: 254,
        10: 25, 11: 25
    }
    T_env_func_q2 = get_env_temp_func_by_pos(zone_temps_q2)
    
    # 4.2 二分搜索
    v_low, v_high = 65.0, 100.0 # 传送带速度调节范围为65-100 cm/min
    max_valid_v = -1.0 # 初始化为无效值
    best_results = {}
    
    print(f"开始在速度范围 [{v_low}, {v_high}] cm/min 内进行二分搜索...")
    
    # 迭代次数，20次迭代可以达到相当高的精度 (例如对100的范围，2^20大概是10^6，精度可达100/10^6 = 1e-4)
    # 为了避免浮点数精度问题导致的死循环，设定一个小的误差阈值
    epsilon = 0.01 # 精度要求达到0.01 cm/min
    
    iteration_count = 0
    while (v_high - v_low) > epsilon and iteration_count < 100: # 增加迭代次数上限
        iteration_count += 1
        v_mid = (v_low + v_high) / 2
        
        # 计算总行程和总时间，用于solve_ivp的t_span
        total_length = PRE_FURNACE_LEN + NUM_ZONES * SMALL_ZONE_LEN + \
                       (NUM_ZONES - 1) * GAP_LEN + POST_FURNACE_LEN
        total_time = total_length / (v_mid / 60.0) # 将cm/min转换为cm/s

        # 生成密集的时间点，用于更精确地计算炉温曲线和制程界限
        t_eval = np.linspace(0, total_time, int(total_time * 10) + 2) # 每0.1秒一个点
        
        t, T = solve_temp_curve_for_ode(
            t_span=[0, total_time],
            t_eval=t_eval,
            v_cm_per_min=v_mid,
            T_env_func=T_env_func_q2,
            k_heat=k_heat,
            k_cool=k_cool
        )
        
        is_valid, current_results = check_process_limits(t, T)
        
        print(f"  迭代 {iteration_count}: 测试速度 v = {v_mid:.3f} cm/min -> {'✅ 合格' if is_valid else '❌ 不合格'}")
        
        if is_valid:
            max_valid_v = v_mid
            best_results = current_results # 保存合格结果
            v_low = v_mid # 尝试更快
        else:
            v_high = v_mid # 太快了，减速

    print("\n--- 搜索完成 ---")
    if max_valid_v > 0: # 确保找到了有效速度
        print(f"问题二结果：允许的最大传送带过炉速度为: {max_valid_v:.2f} cm/min")
        
        print("\n在该最大速度下的制程指标:")
        print(f"  - 峰值温度: {best_results['peak_temp']:.2f} °C (范围: 240-250)")
        print(f"  - 大于217°C 时间: {best_results['time_above_217']:.2f} s (范围: 40-90)")
        print(f"  - 150-190°C 上升时间: {best_results['time_150_190']:.2f} s (范围: 60-120)")
        print(f"  - 最大上升斜率: {best_results['max_rise_slope']:.2f} °C/s (范围: 0-3)")
        print(f"  - 最大下降斜率: {best_results['max_fall_slope']:.2f} °C/s (范围: -3-0)")
        
        # 绘制最终结果的炉温曲线
        total_length_final = PRE_FURNACE_LEN + NUM_ZONES * SMALL_ZONE_LEN + \
                             (NUM_ZONES - 1) * GAP_LEN + POST_FURNACE_LEN
        total_time_final = total_length_final / (max_valid_v / 60.0)
        t_eval_final = np.linspace(0, total_time_final, int(total_time_final * 10) + 2)
        t_final_curve, T_final_curve = solve_temp_curve_for_ode(
            [0, total_time_final], t_eval_final, max_valid_v, T_env_func_q2, k_heat, k_cool
        )

        plt.figure(figsize=(12, 7))
        plt.plot(t_final_curve, T_final_curve, label=f'炉温曲线 @ $v_{{max}}$={max_valid_v:.2f} cm/min')
        plt.axhline(y=240, color='r', linestyle='--', label='峰值温度下限 (240°C)')
        plt.axhline(y=250, color='r', linestyle='--', label='峰值温度上限 (250°C)')
        plt.axhline(y=217, color='g', linestyle=':', label='液相线温度 (217°C)')
        plt.axhline(y=150, color='orange', linestyle=':', label='预热下限 (150°C)')
        plt.axhline(y=190, color='orange', linestyle=':', label='预热上限 (190°C)')
        plt.title('问题二：最大允许速度下的炉温曲线')
        plt.xlabel('时间 (s)')
        plt.ylabel('温度 (°C)')
        plt.grid(True)
        plt.legend()
        plt.show()
    else:
        print("在指定速度范围内未找到任何满足条件的有效速度。")
        print("可能原因：模型参数(k值)不准确，或在此温度设定下无解。")

# --- 5. 主程序入口 ---
if __name__ == "__main__":
    # 第一步：标定模型参数
    k_heat_calibrated, k_cool_calibrated = calibrate_model()

    # 第二步：使用标定参数解决问题二
    if k_heat_calibrated is not None and k_cool_calibrated is not None:
        solve_question_2(k_heat_calibrated, k_cool_calibrated)
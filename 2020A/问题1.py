import pandas as pd
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import matplotlib.pyplot as plt
import os

# --- Matplotlib 中文显示设置 ---
# 尝试多种常用的中文兼容字体。如果系统中缺少'SimHei'，会尝试列表中的下一个。
# 'SimHei' (黑体) 在Windows系统上很常见。
# 'Microsoft YaHei' (微软雅黑) 也是Windows系统上的常用字体。
# 'Arial Unicode MS' (在某些系统和软件中提供，包含大量Unicode字符)
# 如果在Linux或macOS上运行，可能需要安装 'WenQuanYi Micro Hei' (文泉驿微米黑) 或其他字体。
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'Arial Unicode MS']
plt.rcParams['axes.unicode_minus'] = False # 解决负号显示为方块的问题
# --- Matplotlib 中文显示设置结束 ---

# --- 1. 定义炉子几何结构和常量 ---
PRE_FURNACE_LEN = 25.0
SMALL_ZONE_LEN = 30.5
GAP_LEN = 5.0
POST_FURNACE_LEN = 25.0
NUM_ZONES = 11
AMBIENT_TEMP = 25.0

# 计算各区域的边界位置
zone_gap_len = SMALL_ZONE_LEN + GAP_LEN
total_furnace_len = PRE_FURNACE_LEN + NUM_ZONES * SMALL_ZONE_LEN + (NUM_ZONES - 1) * GAP_LEN
total_system_len = total_furnace_len + POST_FURNACE_LEN

# --- 2. 核心建模函数 ---

def get_positions():
    """计算各温区和间隙的中点位置"""
    # 炉前区域的中点并非用于定义温区，而是用于spline的插值点
    # 这里我们定义的是各温区和间隙的插值参考点
    temperatures_x = [PRE_FURNACE_LEN / 2] # 炉前区域中点，其环境温度为AMBIENT_TEMP
    
    current_pos = PRE_FURNACE_LEN
    # 温区和间隙
    for i in range(1, NUM_ZONES + 1):
        # 温区中点
        temperatures_x.append(current_pos + SMALL_ZONE_LEN / 2)
        current_pos += SMALL_ZONE_LEN
        # 间隙中点 (除了最后一个温区后)
        if i < NUM_ZONES:
            temperatures_x.append(current_pos + GAP_LEN / 2)
            current_pos += GAP_LEN
            
    # 炉后区域中点
    temperatures_x.append(current_pos + POST_FURNACE_LEN / 2)
    return np.array(temperatures_x)

def create_env_temp_func(zone_temps_dict):
    """根据温区设定温度，创建环境温度的样条插值函数"""
    positions = get_positions()
    temps = []
    
    # 炉前区域的温度参考点
    temps.append(AMBIENT_TEMP) 
    
    # 各温区和间隙的温度参考点
    for i in range(1, NUM_ZONES + 1):
        temp_zone_i = zone_temps_dict[i]
        temps.append(temp_zone_i) # 温区i的设定温度
        
        if i < NUM_ZONES:
            temp_zone_j = zone_temps_dict[i+1]
            temps.append((temp_zone_i + temp_zone_j) / 2) # 间隙温度为相邻温区平均值
            
    # 炉后区域的温度参考点
    temps.append(AMBIENT_TEMP)
    
    # 增加首尾锚点以确保曲线在炉外是25度
    # 0 和 total_system_len 是整个系统的物理边界
    x_nodes = np.concatenate(([0], positions, [total_system_len]))
    y_nodes = np.concatenate(([AMBIENT_TEMP], temps, [AMBIENT_TEMP]))
    
    # 创建三次样条插值函数
    # bc_type='natural' 表示在边界处二阶导数为零，使曲线平滑
    return CubicSpline(x_nodes, y_nodes, bc_type='natural')

def ode_model(t, T, v_cmps, k_params, env_temp_func):
    """定义温度变化的微分方程"""
    k_heat, k_cool = k_params
    x = v_cmps * t # 计算当前时间对应的位置
    
    # 防止插值函数超出范围，确保x在定义域内
    # 如果x超出了我们定义的总长度，假定温度回到环境温度
    if x < 0 or x > total_system_len:
      T_env = AMBIENT_TEMP
    else:
      T_env = env_temp_func(x)
      
    # 根据当前温度与环境温度的比较，选择加热或冷却系数
    k = k_heat if T_env > T else k_cool
    
    return k * (T_env - T)

# --- 3. 模型标定（使用附件数据） ---
def calibrate_model():
    """使用实验数据标定k_heat和k_cool"""
    print("开始模型标定...")
    
    # a. 加载实验数据
    try:
        df_exp = pd.read_excel("附件.xlsx")
    except FileNotFoundError:
        print("错误：'附件.xlsx' 未找到。请确保文件在脚本所在目录。")
        return None, None
        
    t_exp = df_exp['时间(s)'].values
    T_exp = df_exp['温度(ºC)'].values

    # b. 实验参数
    v_exp_cmpm = 70.0 # 实验速度：厘米/分钟
    v_exp_cmps = v_exp_cmpm / 60.0 # 转换为厘米/秒
    
    # 实验温区设定温度
    exp_temps = {
        **{i: 175 for i in range(1, 6)},
        6: 195,
        7: 235,
        **{i: 255 for i in range(8, 10)},
        **{i: 25 for i in range(10, 12)}
    }
    
    # 根据实验设定的温区创建环境温度函数
    env_temp_exp_func = create_env_temp_func(exp_temps)

    # c. 定义优化目标函数 (残差平方和)
    def objective_func(k_params):
        # 求解微分方程
        sol = solve_ivp(
            ode_model,
            [t_exp[0], t_exp[-1]], # 模拟时间范围
            [T_exp[0]],             # 初始温度
            t_eval=t_exp,           # 在实验时间点上评估模型结果
            args=(v_exp_cmps, k_params, env_temp_exp_func)
        )
        T_model = sol.y[0] # 提取模型预测的温度曲线
        error = np.sum((T_model - T_exp)**2) # 计算残差平方和
        print(f"尝试 k_params={k_params}, 误差(SSR)={error:.2f}")
        return error

    # d. 执行优化
    initial_k = [0.01, 0.02]  # k_heat, k_cool 的初始猜测值
    # 使用Nelder-Mead方法进行无约束优化
    result = minimize(objective_func, initial_k, method='Nelder-Mead')
    
    if result.success:
        k_heat_opt, k_cool_opt = result.x
        print(f"\n标定成功！")
        print(f"  - 最佳加热系数 k_heat: {k_heat_opt:.6f}")
        print(f"  - 最佳冷却系数 k_cool: {k_cool_opt:.6f}")
        return k_heat_opt, k_cool_opt
    else:
        print("\n标定失败。")
        print(f"优化报告: {result.message}")
        return None, None

# --- 4. 解决问题一 ---
def solve_question1(k_heat, k_cool):
    """使用标定好的模型解决问题一"""
    print("\n--- 开始解决问题一 ---")
    
    # a. 问题一的参数
    v_q1_cmpm = 78.0 # 传送带速度：78 厘米/分钟
    v_q1_cmps = v_q1_cmpm / 60.0 # 转换为厘米/秒
    
    # 问题一的温区设定温度
    q1_temps = {
        **{i: 173 for i in range(1, 6)},
        6: 198,
        7: 230,
        **{i: 257 for i in range(8, 10)},
        **{i: 25 for i in range(10, 12)}
    }
    
    # b. 创建环境温度函数
    env_temp_q1_func = create_env_temp_func(q1_temps)
    
    # c. 求解微分方程
    # 计算模拟所需的时间长度。假设从炉头进入到完全离开炉尾，并额外增加50秒以观察炉外冷却。
    t_end = total_system_len / v_q1_cmps + 50 
    t_span = [0, t_end] # 模拟时间范围从0开始
    T0 = [AMBIENT_TEMP] # 初始温度为环境温度

    sol = solve_ivp(
        ode_model,
        t_span,
        T0,
        dense_output=True, # 使用密集输出以便在任意时间点插值
        args=(v_q1_cmps, [k_heat, k_cool], env_temp_q1_func)
    )

    print("微分方程求解完成。")

    # d. 提取特定点的温度
    # 计算各特定位置的坐标 x
    # 小温区3中点
    # PRE_FURNACE_LEN (炉前) + 2 * (SMALL_ZONE_LEN + GAP_LEN) (前两个温区和间隙) + SMALL_ZONE_LEN / 2 (第三个温区中点)
    pos_z3_mid = PRE_FURNACE_LEN + 2 * (SMALL_ZONE_LEN + GAP_LEN) + SMALL_ZONE_LEN / 2
    # 小温区6中点
    pos_z6_mid = PRE_FURNACE_LEN + 5 * (SMALL_ZONE_LEN + GAP_LEN) + SMALL_ZONE_LEN / 2
    # 小温区7中点
    pos_z7_mid = PRE_FURNACE_LEN + 6 * (SMALL_ZONE_LEN + GAP_LEN) + SMALL_ZONE_LEN / 2
    # 小温区8结束处
    # PRE_FURNACE_LEN (炉前) + 8 * SMALL_ZONE_LEN (8个温区总长) + 7 * GAP_LEN (7个间隙总长)
    pos_z8_end = PRE_FURNACE_LEN + 8 * SMALL_ZONE_LEN + 7 * GAP_LEN
    
    # 计算到达各点的时间 t = x / v
    time_z3_mid = pos_z3_mid / v_q1_cmps
    time_z6_mid = pos_z6_mid / v_q1_cmps
    time_z7_mid = pos_z7_mid / v_q1_cmps
    time_z8_end = pos_z8_end / v_q1_cmps
    
    # 使用解的插值功能获取在这些时间点的温度
    T_z3_mid = sol.sol(time_z3_mid)[0]
    T_z6_mid = sol.sol(time_z6_mid)[0]
    T_z7_mid = sol.sol(time_z7_mid)[0]
    T_z8_end = sol.sol(time_z8_end)[0]
    
    print("\n特定位置的焊接区域中心温度:")
    print(f"  - 小温区3中点 (t={time_z3_mid:.2f}s, x={pos_z3_mid:.2f}cm): {T_z3_mid:.2f} ºC")
    print(f"  - 小温区6中点 (t={time_z6_mid:.2f}s, x={pos_z6_mid:.2f}cm): {T_z6_mid:.2f} ºC")
    print(f"  - 小温区7中点 (t={time_z7_mid:.2f}s, x={pos_z7_mid:.2f}cm): {T_z7_mid:.2f} ºC")
    print(f"  - 小温区8结束处 (t={time_z8_end:.2f}s, x={pos_z8_end:.2f}cm): {T_z8_end:.2f} ºC")
    
    # e. 绘制炉温曲线
    t_plot = np.linspace(t_span[0], t_span[1], 1000) # 生成1000个时间点用于绘图
    T_plot = sol.sol(t_plot)[0] # 在这些时间点上获取模型预测温度
    
    plt.figure(figsize=(12, 7))
    plt.plot(t_plot, T_plot, label='焊接区域中心温度 (模型预测)', color='r')
    
    # 绘制环境温度曲线作为参考
    x_plot = v_q1_cmps * t_plot
    T_env_plot = np.array([env_temp_q1_func(val) for val in x_plot]) # 遍历计算环境温度
    plt.plot(t_plot, T_env_plot, label='环境参考温度 T_env', color='b', linestyle='--', alpha=0.6)

    plt.title('问题一：炉温曲线预测 (v = 78 cm/min)')
    plt.xlabel('时间 (s)')
    plt.ylabel('温度 (ºC)')
    plt.grid(True)
    plt.legend()
    plt.show()
    
    # f. 生成result.csv
    t_result = np.arange(0, t_end, 0.5) # 每0.5秒记录一个点
    T_result = sol.sol(t_result)[0]
    
    df_result = pd.DataFrame({
        '时间(s)': t_result,
        '温度(ºC)': T_result
    })
    
    output_filename = 'result.csv'
    df_result.to_csv(output_filename, index=False, float_format='%.2f')
    print(f"\n结果已保存到 '{output_filename}'")


# --- 5. 主程序入口 ---
if __name__ == "__main__":
    k_heat_calibrated, k_cool_calibrated = calibrate_model()
    
    if k_heat_calibrated is not None:
        solve_question1(k_heat_calibrated, k_cool_calibrated)
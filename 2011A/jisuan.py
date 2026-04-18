# --- Please replace your entire jisuan.py file with the complete code below ---

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import differential_evolution
from scipy.interpolate import griddata, CloughTocher2DInterpolator
import os

# --- 解决Matplotlib中文显示问题 ---
plt.rcParams['font.sans-serif'] = ['SimHei']
plt.rcParams['axes.unicode_minus'] = False

# --- 1. 配置 (Configuration) ---
DATA_DIR = './2011A/converted_csv'
LOC_FILE = os.path.join(DATA_DIR, 'attachment1.csv')
CONC_FILE = os.path.join(DATA_DIR, 'attachment2.csv')

BACKGROUND_VALUES = {
    'As': 3.6, 'Cd': 130, 'Cr': 31, 'Cu': 13.2,
    'Hg': 35, 'Ni': 12.3, 'Pb': 31, 'Zn': 69,
}
ELEMENTS = list(BACKGROUND_VALUES.keys())

# --- 2. 数据加载与预处理 ---

def load_and_prepare_data(loc_path, conc_path, background_vals):
    print("正在加载和准备数据...")
    if not os.path.exists(loc_path) or not os.path.exists(conc_path):
        raise FileNotFoundError(f"错误：无法在指定路径找到数据文件。请检查路径 '{DATA_DIR}' 是否正确。")
    
    loc_df = pd.read_csv(loc_path)
    loc_df.columns = ['ID', 'x', 'y', 'altitude', 'func_area']
    conc_df = pd.read_csv(conc_path)
    conc_df.columns = ['ID'] + ELEMENTS
    
    df = pd.merge(loc_df, conc_df, on='ID')

    pi_df = pd.DataFrame()
    for element in ELEMENTS:
        pi_df[f'PI_{element}'] = df[element] / background_vals[element]
    
    pi_max = pi_df.max(axis=1)
    pi_avg = pi_df.mean(axis=1)
    df['CPI'] = np.sqrt((pi_max**2 + pi_avg**2) / 2)
    
    print("数据准备完成，已计算内梅罗综合污染指数 (CPI)。")
    return df

# --- 3. 传播模型 ---

# 模型 1a: 工业源 (土壤扩散 + 简单高斯风羽模型)
def model_industrial_plume(params, x, y):
    """
    旧模型，用于对比。结合了土壤扩散和简化的线性风羽。
    参数 (8个): x0, y0, Qs, lambda_s, Qw, sigma_y, wind_angle, lambda_x
    """
    x0, y0, Qs, lambda_s, Qw, sigma_y, wind_angle, lambda_x = params
    dx, dy = x - x0, y - y0
    r = np.sqrt(dx**2 + dy**2) + 1e-9
    c_soil = Qs * np.exp(-lambda_s * r)
    
    wind_rad = np.deg2rad(wind_angle)
    x_prime = dx * np.cos(wind_rad) + dy * np.sin(wind_rad)
    y_prime = -dx * np.sin(wind_rad) + dy * np.cos(wind_rad)
    
    c_wind = np.zeros_like(x)
    downwind_mask = x_prime > 0
    c_wind[downwind_mask] = Qw * np.exp(-y_prime[downwind_mask]**2 / (2 * sigma_y**2)) * np.exp(-lambda_x * x_prime[downwind_mask])
    
    return c_soil + c_wind

# **【新模型】** 模型 1b: 工业源 (土壤扩散 + 椭圆高斯色散模型)
def model_industrial_elliptical(params, x, y):
    """
    更真实的模型，风的影响是椭圆形的。
    参数 (8个): x0, y0, Qs, lambda_s, Qw, sigma_x, sigma_y, wind_angle
    """
    x0, y0, Qs, lambda_s, Qw, sigma_x, sigma_y, wind_angle = params
    
    # 土壤扩散部分 (各向同性基础)
    dx, dy = x - x0, y - y0
    r = np.sqrt(dx**2 + dy**2) + 1e-9
    c_soil = Qs * np.exp(-lambda_s * r)
    
    # 风色散部分 (椭圆形)
    wind_rad = np.deg2rad(wind_angle)
    x_prime = dx * np.cos(wind_rad) + dy * np.sin(wind_rad)
    y_prime = -dx * np.sin(wind_rad) + dy * np.cos(wind_rad)
    
    # 为避免sigma为0，增加一个极小值
    sigma_x = max(sigma_x, 1e-6)
    sigma_y = max(sigma_y, 1e-6)

    # 仅在下风向计算风的影响
    c_wind = np.zeros_like(x)
    downwind_mask = x_prime > 0
    
    # 2D高斯函数，在旋转坐标系中形成椭圆
    exponent = (x_prime[downwind_mask]**2 / (2 * sigma_x**2)) + (y_prime[downwind_mask]**2 / (2 * sigma_y**2))
    c_wind[downwind_mask] = Qw * np.exp(-exponent)
    
    return c_soil + c_wind


# --- 4. 优化框架 ---

def objective_function(params, model_func, x, y, obs_cpi, *model_args):
    pred_cpi = model_func(params, x, y, *model_args)
    rmse = np.sqrt(np.mean((pred_cpi - obs_cpi)**2))
    return rmse

def run_optimization(model_func, bounds, x_data, y_data, cpi_data, model_specific_args=()):
    print(f"--- 开始为 {model_func.__name__} 模型进行优化 ---")
    
    all_args = (model_func, x_data, y_data, cpi_data) + model_specific_args
    
    result = differential_evolution(
        objective_function, bounds=bounds, args=all_args,
        strategy='best1bin', maxiter=150, popsize=15, # 迭代次数稍高一点，以获得更好结果
        tol=0.01, mutation=(0.5, 1), recombination=0.7,
        disp=True, updating='deferred', workers=-1 
    )
    print("优化完成。")
    print(f"最终均方根误差 (RMSE): {result.fun:.4f}")
    return result.x, result.fun

# --- 5. 可视化 ---

def plot_results(data, best_params, model_func, title, model_specific_args=()):
    print(f"正在生成图像: {title}")
    x_orig, y_orig, alt_orig, cpi_obs = data['x'], data['y'], data['altitude'], data['CPI']
    
    grid_x, grid_y = np.meshgrid(
        np.linspace(x_orig.min(), x_orig.max(), 200),
        np.linspace(y_orig.min(), y_orig.max(), 200)
    )
    
    grid_cpi = model_func(best_params, grid_x, grid_y, *model_specific_args)
    grid_alt = griddata((x_orig, y_orig), alt_orig, (grid_x, grid_y), method='cubic')

    fig, ax = plt.subplots(figsize=(14, 10))
    
    contour_fill = ax.contourf(grid_x, grid_y, grid_cpi, levels=50, cmap='inferno', alpha=0.8)
    fig.colorbar(contour_fill, ax=ax, label='预测的综合污染指数 (CPI)', pad=0.02)
    
    contour_lines = ax.contour(grid_x, grid_y, grid_alt, levels=15, colors='gray', linewidths=1, alpha=0.9)
    ax.clabel(contour_lines, inline=True, fontsize=9, fmt='%1.0f m')

    scatter = ax.scatter(x_orig, y_orig, c=cpi_obs, cmap='viridis', s=40, edgecolors='k', linewidth=0.5)
    fig.colorbar(scatter, ax=ax, label='观测的综合污染指数 (CPI)', pad=0.1)

    x0, y0 = best_params[0], best_params[1]
    ax.plot(x0, y0, 'X', color='cyan', markersize=15, markeredgewidth=3, label='识别出的污染源中心')
    
    ax.set_title(title, fontsize=18)
    ax.set_xlabel('X 坐标 (m)', fontsize=14)
    ax.set_ylabel('Y 坐标 (m)', fontsize=14)
    ax.set_aspect('equal', adjustable='box')
    ax.grid(True, linestyle='--', alpha=0.5)
    ax.legend(fontsize=12)
    plt.tight_layout()
    plt.show()

# --- 6. 主程序入口 ---

if __name__ == '__main__':
    full_data = load_and_prepare_data(LOC_FILE, CONC_FILE, BACKGROUND_VALUES)
    
    x_data = full_data['x'].values
    y_data = full_data['y'].values
    cpi_data = full_data['CPI'].values

    # --- 运行模型 1a: 简单风羽模型 (用于对比) ---
    bounds_s1_plume = [
        (1500, 3500), (2000, 4000), # x0, y0
        (0, 50), (0.0005, 0.01),     # Qs, lambda_s (土壤)
        (0, 300), (100, 2000),      # Qw, sigma_y (风)
        (0, 360),                   # wind_angle
        (1e-5, 1e-3)                # lambda_x (沿风向衰减)
    ]
    # best_params_s1a, rmse_s1a = run_optimization(model_industrial_plume, bounds_s1_plume, x_data, y_data, cpi_data)
    # plot_results(full_data, best_params_s1a, model_industrial_plume, 
    #              title=f'污染源 1 (模型a: 简单风羽) | RMSE: {rmse_s1a:.4f}')

    # --- 运行模型 1b: 椭圆色散模型 (推荐) ---
    # 定义新的参数边界
    bounds_s1_elliptical = [
        (1500, 3500), (2000, 4000),  # x0, y0
        (0, 50), (0.0005, 0.01),      # Qs, lambda_s (土壤)
        (0, 500),                    # Qw (风源强度)
        (500, 8000),                 # sigma_x (沿风向扩散 > sigma_y)
        (100, 1500),                 # sigma_y (横向扩散)
        (100, 140)                   # wind_angle (根据数据点分布，风向大致在100-140度)
    ]
    best_params_s1b, rmse_s1b = run_optimization(model_industrial_elliptical, bounds_s1_elliptical, x_data, y_data, cpi_data)
    plot_results(full_data, best_params_s1b, model_industrial_elliptical, 
                 title=f'污染源 1 (模型b: 椭圆色散) | RMSE: {rmse_s1b:.4f}')

    # 为了快速验证，暂时注释掉其他模型的运行。你可以稍后取消注释它们。
    # print("\n--- 后续模型运行已注释，如需运行请取消代码注释 ---")
    # --- 运行模型 2: 泄漏/径流源 (中下部) ---
    # ...
    # --- 运行模型 3: 交通源 (左中部) ---
    # ...
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# --- 1. 配置与常量定义 ---

# 设置中文字体，以防图例、标题显示为方框
plt.rcParams['font.sans-serif'] = ['SimHei']  # 'SimHei' 是黑体
plt.rcParams['axes.unicode_minus'] = False  # 解决负号显示问题

# 定义文件路径
# __file__ 获取当前脚本的路径，os.path.dirname获取其所在目录
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, 'converted_csv')
LOCATION_FILE = os.path.join(DATA_DIR, 'attachment1.csv')
CONCENTRATION_FILE = os.path.join(DATA_DIR, 'attachment2.csv')
OUTPUT_IMAGE = os.path.join(BASE_DIR, 'pollution_contour_map.png')

# 附件3：背景值（平均值），作为评价标准 S_i
# 注意单位: Cd 和 Hg 是 ng/g, 其他是 μg/g。计算比值时单位会自动抵消。
BACKGROUND_VALUES = {
    'As': 3.6,
    'Cd': 130,
    'Cr': 31,
    'Cu': 13.2,
    'Hg': 35,
    'Ni': 12.3,
    'Pb': 31,
    'Zn': 69
}

# 功能区定义，用于绘图标注
# 1:生活区, 2:工业区, 3:山区, 4:主干道路区, 5:公园绿地区
FUNC_AREA_MAP = {
    1: {'name': '生活区', 'color': 'blue'},
    2: {'name': '工业区', 'color': 'red'},
    3: {'name': '山区', 'color': 'green'},
    4: {'name': '主干道路区', 'color': 'orange'},
    5: {'name': '公园绿地区', 'color': 'purple'}
}

# --- 2. 数据加载与预处理 ---

def load_and_merge_data():
    """加载位置和浓度数据，并按'编号'合并。"""
    try:
        df_loc = pd.read_csv(LOCATION_FILE)
        df_conc = pd.read_csv(CONCENTRATION_FILE)
    except FileNotFoundError as e:
        print(f"错误：找不到文件 {e.filename}。请确保文件路径正确。")
        return None

    # 清理列名中的前后空格
    df_loc.columns = df_loc.columns.str.strip()
    df_conc.columns = df_conc.columns.str.strip()
    
    # 按 '编号' 合并数据
    df_merged = pd.merge(df_loc, df_conc, on='编号')
    
    # 再次清理，去除列名中的单位信息，如 'x(m)' -> 'x'
    # 这是导致原始错误的根源，但清理本身是好习惯，我们保留它
    df_merged.columns = [col.split('(')[0].strip() for col in df_merged.columns]
    
    print("数据加载与合并完成。数据集信息：")
    df_merged.info()
    return df_merged

# --- 3. 污染指数计算 ---

def calculate_pollution_index(df):
    """计算单因子污染指数和内梅罗综合污染指数。"""
    p_cols = []
    
    # 计算每种重金属的单因子污染指数 P_i
    for metal, bg_value in BACKGROUND_VALUES.items():
        if metal in df.columns:
            p_col_name = f'P_{metal}'
            df[p_col_name] = df[metal] / bg_value
            p_cols.append(p_col_name)
        else:
            print(f"警告：在数据中找不到列 '{metal}'")

    # 计算 P_i 的平均值和最大值
    df['P_avg'] = df[p_cols].mean(axis=1)
    df['P_max'] = df[p_cols].max(axis=1)

    # 计算内梅罗综合污染指数 P_n
    df['P_nemerow'] = np.sqrt((df['P_avg']**2 + df['P_max']**2) / 2)
    
    print("\n污染指数计算完成。综合污染指数描述：")
    print(df['P_nemerow'].describe())
    
    return df

# --- 4. 空间插值与可视化 ---

def create_contour_map(df):
    """进行空间插值并创建污染综合指数等高线图。"""
    # 提取插值所需数据
    # ----- 这是修正的部分 -----
    # 使用清理后的列名 'x', 'y', '海拔'
    x = df['x'].values
    y = df['y'].values
    z_altitude = df['海拔'].values
    # -------------------------
    z_pollution = df['P_nemerow'].values
    
    # 创建插值网格，'400j'表示在这个维度上生成400个点
    grid_x, grid_y = np.mgrid[
        min(x):max(x):400j, 
        min(y):max(y):400j
    ]
    
    # 对污染指数和海拔进行插值
    # 'cubic' 方法可以得到更平滑的曲面
    print("\n正在进行空间插值...")
    grid_pollution = griddata((x, y), z_pollution, (grid_x, grid_y), method='cubic')
    grid_altitude = griddata((x, y), z_altitude, (grid_x, grid_y), method='cubic')
    print("插值完成。")

    # 开始绘图
    fig, ax = plt.subplots(figsize=(16, 12))

    # a. 绘制填充的污染等高线图 (contourf)
    # 使用 'YlOrRd' 色彩映射，直观表示从低（黄）到高（红）的污染程度
    pollution_contour = ax.contourf(grid_x, grid_y, grid_pollution, levels=15, cmap='YlOrRd', alpha=0.7)
    fig.colorbar(pollution_contour, ax=ax, label='内梅罗综合污染指数 ($P_n$)')

    # b. 绘制地形等高线 (contour)
    altitude_contour = ax.contour(grid_x, grid_y, grid_altitude, levels=10, colors='gray', linewidths=0.8)
    ax.clabel(altitude_contour, inline=True, fontsize=8, fmt='%1.0f m')

    # c. 绘制原始采样点 (scatter)
    for area_code, info in FUNC_AREA_MAP.items():
        subset = df[df['功能区'] == area_code]
        # ----- 这也是修正的部分 -----
        # 同样使用清理后的列名 'x' 和 'y'
        ax.scatter(subset['x'], subset['y'], color=info['color'], 
                   label=f"{info['name']} ({area_code}类区)", s=30, edgecolor='black', zorder=5)
        # -----------------------------

    # d. 设置图表属性
    ax.set_title('城市表层土壤重金属综合污染空间分布及地形等高线图', fontsize=20, pad=20)
    ax.set_xlabel('X 坐标 (m)', fontsize=14)
    ax.set_ylabel('Y 坐标 (m)', fontsize=14)
    ax.legend(title='功能区', loc='upper left')
    ax.grid(True, linestyle='--', alpha=0.5)
    ax.set_aspect('equal', adjustable='box') # 保证地图比例正确

    # 保存图像
    plt.savefig(OUTPUT_IMAGE, dpi=300, bbox_inches='tight')
    print(f"\n图像已保存至: {OUTPUT_IMAGE}")
    
    # 显示图像
    plt.show()

# --- 主程序入口 ---
if __name__ == "__main__":
    # 1. 加载数据
    data = load_and_merge_data()
    
    if data is not None:
        # 2. 计算污染指数
        data_with_pollution = calculate_pollution_index(data)
        
        # 3. 创建并显示地图
        create_contour_map(data_with_pollution)
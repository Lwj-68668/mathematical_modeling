import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import numpy as np

# --- 1. 数据定义 ---

# 设置中文字体，确保图表中的中文能正常显示
plt.rcParams['font.sans-serif'] = ['SimHei']  # 'SimHei' 是黑体
plt.rcParams['axes.unicode_minus'] = False    # 解决负号'-'显示为方块的问题

# 无人机位置 (UAVs)
drones = {
    'FY1': (17800, 0, 1800),
    'FY2': (12000, 1400, 1400),
    'FY3': (6000, -3000, 700),
    'FY4': (11000, 2000, 1800),
    'FY5': (13000, -2000, 1300)
}

# 导弹初始位置 (Missiles)
missiles = {
    'M1': (20000, 0, 2000),
    'M2': (19000, 600, 2100),
    'M3': (18000, -600, 1900)
}

# 目标位置 (Targets)
false_target_pos = (0, 0, 0)
true_target_base_center = (0, 200, 0)
true_target_radius = 7
true_target_height = 10

# --- 2. 创建三维画布 ---

fig = plt.figure(figsize=(14, 11))
ax = fig.add_subplot(111, projection='3d')

# --- 3. 绘制各个元素 ---

# 绘制无人机 (蓝色三角)
drone_x = [pos[0] for pos in drones.values()]
drone_y = [pos[1] for pos in drones.values()]
drone_z = [pos[2] for pos in drones.values()]
ax.scatter(drone_x, drone_y, drone_z, c='blue', marker='^', s=100, label='无人机 (UAV)')
# 为每架无人机添加标签
for name, pos in drones.items():
    ax.text(pos[0], pos[1], pos[2], f'  {name}', color='blue')

# 绘制导弹初始位置 (红色'x')
missile_x = [pos[0] for pos in missiles.values()]
missile_y = [pos[1] for pos in missiles.values()]
missile_z = [pos[2] for pos in missiles.values()]
ax.scatter(missile_x, missile_y, missile_z, c='red', marker='x', s=100, label='导弹初始位置')
# 为每个导弹添加标签
for name, pos in missiles.items():
    ax.text(pos[0], pos[1], pos[2], f'  {name}', color='red')

# 绘制目标
# 假目标 (黑色星形)
ax.scatter(*false_target_pos, c='black', marker='*', s=250, label='假目标 (False Target)')
ax.text(*false_target_pos, '  假目标', color='black')

# 真目标 (绿色圆柱)
# 创建圆柱的参数
z = np.linspace(0, true_target_height, 20)
theta = np.linspace(0, 2 * np.pi, 50)
theta_grid, z_grid = np.meshgrid(theta, z)
# 圆柱的 x, y 坐标
x_grid = true_target_radius * np.cos(theta_grid) + true_target_base_center[0]
y_grid = true_target_radius * np.sin(theta_grid) + true_target_base_center[1]
# 使用 plot_surface 绘制圆柱侧面
ax.plot_surface(x_grid, y_grid, z_grid, alpha=0.6, color='green')
# 为了在图例中显示，我们创建一个代理艺术家
from matplotlib.lines import Line2D
legend_proxy = Line2D([0], [0], linestyle='none', c='green', marker='s', markersize=10, label='真目标 (True Target)')


# 绘制导弹行进路线 (红色虚线)
# 导弹直指假目标 (0,0,0)
for i, (name, pos) in enumerate(missiles.items()):
    label = '导弹行进路线' if i == 0 else "" # 只为第一条线添加图例
    ax.plot([pos[0], false_target_pos[0]], 
            [pos[1], false_target_pos[1]], 
            [pos[2], false_target_pos[2]], 
            'r--', label=label)

# --- 4. 设置图表样式 ---

# 设置坐标轴标签
ax.set_xlabel('X 轴 (m)', fontsize=12)
ax.set_ylabel('Y 轴 (m)', fontsize=12)
ax.set_zlabel('Z 轴 (m)', fontsize=12)

# 设置标题
ax.set_title('无人机、导弹与目标三维态势图', fontsize=16, pad=20)

# 设置图例
ax.legend(handles=ax.get_legend_handles_labels()[0] + [legend_proxy])

# 调整视角
ax.view_init(elev=25, azim=-120)

# 显示网格
ax.grid(True)

# --- 5. 显示图表 ---
plt.show()
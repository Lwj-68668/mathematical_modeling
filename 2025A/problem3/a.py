import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# --- 设置Matplotlib支持中文显示 ---
mpl.rcParams['font.sans-serif'] = ['KaiTi', 'SimHei', 'FangSong']
mpl.rcParams['axes.unicode_minus'] = False

# --- 1. 定义初始条件和常量 ---
M1_start = np.array([20000, 0])
# 【关键优化】为无人机设置一个Y轴偏移，以在视觉上分离路径
FY1_start = np.array([17800, -800]) 
Target = np.array([0, 0])

V_M1 = 300
V_FY1_OPT = 140

# --- 2. 计算基础路径 ---
dist_M1_total = np.linalg.norm(M1_start - Target)
time_M1_total = dist_M1_total / V_M1
u_M1 = (Target - M1_start) / dist_M1_total
t = np.linspace(0, time_M1_total, 200)
missile_path = M1_start + u_M1 * V_M1 * t[:, np.newaxis]

# --- 3. 定义策略并计算关键事件点 (基于最优解) ---

# 策略一: 迎头拦截 (最优策略)
# 根据之前的分析，无人机航向是固定的
# 第三枚烟幕弹的投放点 x 坐标约为 18985 m, y 坐标约为 83 m
# 我们用这个来反推无人机航向（考虑Y轴偏移）
final_drop_point_real = np.array([18985, 83])
final_drop_point_visual = np.array([18985, -800 + 83]) # 在可视化中加上偏移
u_FY1_opt = (final_drop_point_visual - FY1_start) / np.linalg.norm(final_drop_point_visual - FY1_start)
drone_path_opt = FY1_start + u_FY1_opt * V_FY1_OPT * t[:, np.newaxis]

# 最优策略的关键时间点
T_DROP_1, T_DROP_2, T_DROP_3 = 6.32, 7.32, 8.32
T_FUZE_1, T_FUZE_2 = 2.5, 2.0 # 假设的合理引信时间
T_ACT_1 = T_DROP_1 + T_FUZE_1  # ~8.82s
T_ACT_2 = T_DROP_2 + T_FUZE_2  # ~9.32s

# 计算事件发生的位置
pos_drop_1 = FY1_start + u_FY1_opt * V_FY1_OPT * T_DROP_1
pos_drop_2 = FY1_start + u_FY1_opt * V_FY1_OPT * T_DROP_2
pos_drop_3 = FY1_start + u_FY1_opt * V_FY1_OPT * T_DROP_3

# 起爆点在XY平面上与投弹点相同
pos_act_1_xy = pos_drop_1 
pos_act_2_xy = pos_drop_2

# 导弹在起爆瞬间的位置
pos_m1_at_act1 = M1_start + u_M1 * V_M1 * T_ACT_1
pos_m1_at_act2 = M1_start + u_M1 * V_M1 * T_ACT_2

# 策略二: 伴飞护航 (设想的策略)
escort_target_point = FY1_start + u_M1 * 10000 
u_FY1_escort = (escort_target_point - FY1_start) / np.linalg.norm(escort_target_point - FY1_start)
drone_path_escort = FY1_start + u_FY1_escort * V_FY1_OPT * t[:, np.newaxis]
# 伴飞无人机在 t=T_ACT_1 的位置
pos_escort_at_act1 = FY1_start + u_FY1_escort * V_FY1_OPT * T_ACT_1

# --- 4. 绘制精确复现的图形 ---
fig, ax = plt.subplots(figsize=(18, 10))

# 绘制路径
ax.plot(missile_path[:, 0], missile_path[:, 1], 'r-', label='导弹 M1 航线', linewidth=2.5, zorder=5)
ax.plot(drone_path_opt[:, 0], drone_path_opt[:, 1], 'g--', label='无人机策略: 迎头拦截 (最优)', linewidth=2, zorder=10)
ax.plot(drone_path_escort[:, 0], drone_path_escort[:, 1], 'b-.', label='无人机策略: 伴飞护航 (设想)', linewidth=2, zorder=10)

# 标记起点和目标
ax.plot(M1_start[0], M1_start[1], 'ro', markersize=12, label='M1 起点')
ax.plot(FY1_start[0], FY1_start[1], 'go', markersize=12, label='FY1 起点')
ax.plot(Target[0], Target[1], 'kx', markersize=15, markeredgewidth=3, label='目标')

# 标记最优策略的投弹点
ax.plot(pos_drop_1[0], pos_drop_1[1], 'g^', markersize=10, label=f'第1枚投弹 (t={T_DROP_1:.2f}s)')
ax.plot(pos_drop_2[0], pos_drop_2[1], 'g^', markersize=10, label=f'第2枚投弹 (t={T_DROP_2:.2f}s)')
ax.plot(pos_drop_3[0], pos_drop_3[1], 'g^', markersize=10, mfc='white', label=f'第3枚投弹 (t={T_DROP_3:.2f}s, 失效)')

# 核心事件：第一次成功遮蔽 (t = T_ACT_1)
# 1. 绘制烟幕云团
smoke_cloud_1 = plt.Circle(pos_act_1_xy, 400, color='orange', alpha=0.5, label=f'第1枚烟幕起爆 (t={T_ACT_1:.2f}s)')
ax.add_patch(smoke_cloud_1)
ax.plot(pos_act_1_xy[0], pos_act_1_xy[1], 'y*', markersize=15, label='烟幕中心')

# 2. 绘制导弹当时的位置
ax.plot(pos_m1_at_act1[0], pos_m1_at_act1[1], 'rD', markersize=12, label='导弹瞬时位置')

# 3. 绘制被成功拦截的视线
ax.plot([pos_m1_at_act1[0], Target[0]], [pos_m1_at_act1[1], Target[1]], 'k:', linewidth=1.5, label='导弹-目标视线 (被遮蔽)')
ax.annotate(f'导弹位置 @ t={T_ACT_1:.2f}s', xy=pos_m1_at_act1, xytext=(pos_m1_at_act1[0]+1500, pos_m1_at_act1[1]+400),
            arrowprops=dict(facecolor='red', shrink=0.05, width=1, headwidth=5), fontsize=12, color='red')

# 4. 展示伴飞策略的失败
ax.plot(pos_escort_at_act1[0], pos_escort_at_act1[1], 'bD', markersize=12, label='伴飞无人机瞬时位置')
ax.annotate(f'伴飞无人机 @ t={T_ACT_1:.2f}s\n(已远远落后)', xy=pos_escort_at_act1, xytext=(pos_escort_at_act1[0]-2000, pos_escort_at_act1[1]-500),
            arrowprops=dict(facecolor='blue', shrink=0.05, width=1, headwidth=5), fontsize=12, color='blue')


# 美化图形
ax.set_title('最优拦截策略的精确时空复现 (XY平面投影)', fontsize=20, pad=20)
ax.set_xlabel('X 坐标 (m)', fontsize=14)
ax.set_ylabel('Y 坐标 (m)', fontsize=14)
ax.legend(loc='best', fontsize=10)
ax.set_aspect('equal', adjustable='box')
ax.invert_xaxis()
plt.grid(True)
plt.tight_layout()
plt.show()
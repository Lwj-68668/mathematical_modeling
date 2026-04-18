import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

# --- 1. 定义几何形状的坐标和尺寸 ---
# 为了方便，我们先定义重叠区域，然后反推出两个正方形的位置
# 假设重叠区域是一个 1x1 的正方形
intersect_origin = (-1.5, -1.5)
intersect_size = 1.0

# 大正方形 (A) 的左下角 A₄ 与重叠区域的左下角重合
square_A_origin = intersect_origin
square_A_side = 4.0

# 小正方形 (B) 的右上角 T'B₂ 与重叠区域的右上角重合
square_B_side = 2.5
square_B_origin = (
    intersect_origin[0] + intersect_size - square_B_side, 
    intersect_origin[1] + intersect_size - square_B_side
) # -> (-3, -3)

# --- 2. 创建画布和坐标系 ---
fig, ax = plt.subplots(figsize=(8, 8))

# --- 3. 绘制坐标轴 ---
# 隐藏上边和右边的轴线
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# 将下边和左边的轴线移动到原点 (0,0)
ax.spines['bottom'].set_position('zero')
ax.spines['left'].set_position('zero')

# 设置轴线颜色和宽度
ax.spines['bottom'].set_color('black')
ax.spines['left'].set_color('black')
ax.spines['bottom'].set_linewidth(1.2)
ax.spines['left'].set_linewidth(1.2)

# 绘制箭头
ax.plot(1, 0, ">k", transform=ax.get_yaxis_transform(), clip_on=False, markersize=8)
ax.plot(0, 1, "^k", transform=ax.get_xaxis_transform(), clip_on=False, markersize=8)

# 隐藏刻度
ax.set_xticks([])
ax.set_yticks([])


# --- 4. 绘制图形 ---
# 定义颜色
line_color = '#6b4f24' # 一种深棕色，类似原图
fill_color = 'lightgray'

# 绘制大正方形 A
rect_A = patches.Rectangle(
    square_A_origin, square_A_side, square_A_side,
    linewidth=1.5, edgecolor=line_color, facecolor='none'
)
ax.add_patch(rect_A)

# 绘制小正方形 B
rect_B = patches.Rectangle(
    square_B_origin, square_B_side, square_B_side,
    linewidth=1.5, edgecolor=line_color, facecolor='none'
)
ax.add_patch(rect_B)

# 绘制重叠区域
intersect_rect = patches.Rectangle(
    intersect_origin, intersect_size, intersect_size,
    linewidth=1, edgecolor='black', facecolor=fill_color
)
ax.add_patch(intersect_rect)


# --- 5. 添加所有标注 (已修正) ---
# 标注的偏移量，让文字不直接压在点上
offset = 0.1
text_style = {'fontsize': 14, 'verticalalignment': 'center'}

# 大正方形 A 的顶点
A_corners = {
    'A₁': (square_A_origin[0], square_A_origin[1] + square_A_side),
    'A₂': (square_A_origin[0] + square_A_side, square_A_origin[1] + square_A_side),
    'A₃': (square_A_origin[0] + square_A_side, square_A_origin[1]),
    'A₄': square_A_origin
}
ax.text(A_corners['A₁'][0] - offset, A_corners['A₁'][1] + offset, r'$A_1$', ha='right', **text_style)
ax.text(A_corners['A₂'][0] + offset, A_corners['A₂'][1] + offset, r'$A_2$', ha='left', **text_style)
ax.text(A_corners['A₃'][0] + offset, A_corners['A₃'][1] - offset, r'$A_3$', va='top', ha='left', **text_style)
ax.text(A_corners['A₄'][0] - offset, A_corners['A₄'][1] - offset, r'$A_4$', va='top', ha='right', **text_style)

# 小正方形 B 的顶点 (T')
B_corners = {
    "T'_{B1}": (square_B_origin[0], square_B_origin[1] + square_B_side),
    "T'_{B2}": (square_B_origin[0] + square_B_side, square_B_origin[1] + square_B_side),
    "T'_{B3}": (square_B_origin[0] + square_B_side, square_B_origin[1]),
    "T'_{B4}": square_B_origin
}
# --- 这里是修正的地方 ---
ax.text(B_corners["T'_{B1}"][0] - offset, B_corners["T'_{B1}"][1] + offset, r"$T_{B1}'$", ha='right', **text_style)
ax.text(B_corners["T'_{B2}"][0] + offset, B_corners["T'_{B2}"][1] + offset, r"$T_{B2}'$", ha='left', **text_style)
ax.text(B_corners["T'_{B3}"][0] + offset, B_corners["T'_{B3}"][1] - offset, r"$T_{B3}'$", va='top', ha='left', **text_style)
ax.text(B_corners["T'_{B4}"][0] - offset, B_corners["T'_{B4}"][1] - offset, r"$T_{B4}'$", va='top', ha='right', **text_style)
# --- 修正结束 ---

# 绘制特殊点 AT1 和 AT2
AT1 = (intersect_origin[0], intersect_origin[1] + intersect_size)
AT2 = (intersect_origin[0] + intersect_size, intersect_origin[1])

ax.plot(AT1[0], AT1[1], 'ko', markersize=5) # 'ko' 表示黑色 (k) 圆点 (o)
ax.text(AT1[0] + offset, AT1[1], r'$AT_1$', ha='left', **text_style)

ax.plot(AT2[0], AT2[1], 'ko', markersize=5)
ax.text(AT2[0], AT2[1] - offset, r'$AT_2$', va='top', ha='center', **text_style)


# 标注坐标轴
ax.text(4.2, -0.1, 'x', fontsize=16, va='top')
ax.text(0.1, 3.8, 'y', fontsize=16, ha='left')


# --- 6. 最终调整 ---
# 设置坐标轴范围
ax.set_xlim(-4, 4.5)
ax.set_ylim(-4, 4)

# 设置长宽比为1，保证正方形是正的
ax.set_aspect('equal', adjustable='box')

# 隐藏外部边框
plt.box(False)

# 显示图形
plt.show()
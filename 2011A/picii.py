import pandas as pd
import matplotlib.pyplot as plt
import os
import re
import matplotlib.font_manager as fm # 导入font_manager

# --- 1. 定义文件路径和输出目录 (与您的一致) ---
# 注意：在本地运行时，确保 __file__ 是被定义的。
# 如果在Jupyter Notebook等环境中运行，请手动指定 SCRIPT_DIR
try:
    SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:
    # 在非脚本环境（如Jupyter）中的回退方案
    SCRIPT_DIR = os.getcwd() 
    print(f"在非脚本环境中运行，设置脚本目录为当前工作目录: {SCRIPT_DIR}")


# 构造数据文件的完整路径
LOCATION_FILE = os.path.join(SCRIPT_DIR, '附件1.md')
CONCENTRATION_FILE = os.path.join(SCRIPT_DIR, '附件2.md')
BACKGROUND_FILE = os.path.join(SCRIPT_DIR, '附件3.md')

# 也将输出目录放在脚本所在目录
OUTPUT_DIR = os.path.join(SCRIPT_DIR, 'pollution_maps') 

# 如果输出目录不存在，则创建它
if not os.path.exists(OUTPUT_DIR):
    os.makedirs(OUTPUT_DIR)
    print(f"创建目录: {OUTPUT_DIR}")

# --- Matplotlib 中文显示配置 (与您的一致) ---
font_path = None
font_candidates = [
    ('simhei.ttf', 'SimHei'), 
    ('msyh.ttf', 'Microsoft YaHei'), 
    ('msyhbd.ttf', 'Microsoft YaHei'), 
    ('wqy-zenhei.ttc', 'WenQuanYi Zen Hei'), 
    ('wqy-microhei.ttc', 'WenQuanYi Micro Hei'),
    ('PingFang.ttc', 'PingFang SC'), 
    ('Arial Unicode.ttf', 'Arial Unicode MS')
]

print("\n正在尝试查找中文字体文件...")
for fpath in fm.findSystemFonts(fontpaths=None, fontext='ttf'):
    fname = os.path.basename(fpath).lower()
    for candidate_file, candidate_family in font_candidates:
        if candidate_file in fname:
            font_path = fpath
            plt.rcParams['font.family'] = candidate_family
            plt.rcParams['font.sans-serif'] = [candidate_family]
            print(f"✅ 找到并使用字体文件: {font_path} (字体家族: {candidate_family})")
            break
    if font_path:
        break

if not font_path:
    print("❌ 未找到特定中文字体文件。将回退到通用字体名列表。")
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'FangSong', 'KaiTi', 'Arial Unicode MS']
    my_font_properties = fm.FontProperties(family='sans-serif')
    my_font_properties.set_name(plt.rcParams['font.sans-serif'][0])
else:
    my_font_properties = fm.FontProperties(fname=font_path)

plt.rcParams['axes.unicode_minus'] = False 
# --- Matplotlib 中文显示配置结束 ---

# --- 2. 定义数据加载和清洗函数 (与您的一致) ---
def load_and_clean_md(filepath, header_row=0, skiprows=None):
    try:
        df = pd.read_csv(filepath, sep='|', header=header_row, skiprows=skiprows, skipinitialspace=True)
        if df.columns[0].strip() == '': df = df.iloc[:, 1:]
        if df.columns[-1].strip() == '': df = df.iloc[:, :-1]
        df.columns = df.columns.str.strip()
        df.dropna(how='all', inplace=True)
        # 移除完全是分隔符的行（例如 '---'）
        df = df[~df.iloc[:, 0].astype(str).str.contains('---', na=False)]
        return df
    except Exception as e:
        print(f"读取文件 {filepath} 时出错: {e}")
        return None

# --- 3. 加载所有数据文件 (与您的一致) ---
try:
    locations_df = load_and_clean_md(LOCATION_FILE, header_row=3)
    concentrations_df = load_and_clean_md(CONCENTRATION_FILE, header_row=0, skiprows=[1])
    background_df = load_and_clean_md(BACKGROUND_FILE, header_row=3)
    
    if locations_df is None or concentrations_df is None or background_df is None:
        exit()
    print("所有附件文件加载成功。")
except FileNotFoundError as e:
    print(f"错误: 找不到文件 {e.filename}。请确保脚本与附件文件在同一目录下。")
    exit()

# --- 4. 数据预处理和合并 (与您的一致) ---
try:
    locations_df['编号'] = locations_df['编号'].astype(int)
    concentrations_df['编号'] = concentrations_df['编号'].astype(int)
except ValueError as e:
    print(f"错误: 在将 '编号' 列转换为整数时失败。请检查附件1和附件2的 '编号' 列是否包含非数字字符。错误: {e}")
    exit()

data_df = pd.merge(locations_df, concentrations_df, on='编号')
background_df['元素'] = background_df['元素'].apply(lambda x: str(x).strip().split(' ')[0])
background_df.set_index('元素', inplace=True)

for col in background_df.columns:
    if col != '范围':
        background_df[col] = pd.to_numeric(background_df[col], errors='coerce')

metals = background_df.index.tolist()
concentration_cols = {}
for metal in metals:
    for col_name in concentrations_df.columns:
        if str(col_name).strip().startswith(metal):
            concentration_cols[metal] = col_name
            data_df[col_name] = pd.to_numeric(data_df[col_name], errors='coerce')
            break

# --- 5. 【代码核心修改部分】计算污染指数并绘制2x4的综合图 ---

print("\n开始计算污染指数并生成综合图表...")

# 创建一个2行4列的子图网格。figsize调整整体大小，sharex和sharey实现坐标轴共享
fig, axes = plt.subplots(nrows=2, ncols=4, figsize=(24, 12), sharex=True, sharey=True)
plt.style.use('seaborn-v0_8-whitegrid')

# 将2D的axes数组扁平化，方便遍历
axes_flat = axes.flatten()

for i, metal in enumerate(metals):
    if metal not in concentration_cols:
        print(f"警告: 在浓度数据中找不到金属 '{metal}' 对应的列，跳过。")
        continue

    # 选择当前要操作的子图
    ax = axes_flat[i]
    
    # --- 数据计算 (与原逻辑相同) ---
    conc_col = concentration_cols[metal]
    bg_value = background_df.loc[metal, '平均值']
    
    pi_col = f'{metal}_Pi'
    data_df[pi_col] = data_df[conc_col] / bg_value
    
    # --- 在指定的子图(ax)上绘图 ---
    scatter = ax.scatter(
        data_df['x(m)'], 
        data_df['y(m)'], 
        c=data_df[pi_col],
        cmap='YlOrRd',  # 使用统一的色谱，便于比较模式
        alpha=0.8,
        s=40,
        edgecolor='k',
        linewidth=0.5
    )
    
    # 为每个子图添加独立的色条
    cbar = fig.colorbar(scatter, ax=ax)
    # 色条标签更简洁
    cbar.set_label(f'Pi 值', fontsize=12, fontproperties=my_font_properties)
    
    # 设置每个子图的标题（只显示元素名称）
    ax.set_title(metal, fontsize=16, pad=10, fontproperties=my_font_properties)
    ax.set_aspect('equal', adjustable='box')
    # 为每个子图的刻度标签设置字体
    for label in ax.get_xticklabels() + ax.get_yticklabels():
        label.set_fontsize(10)

# 如果子图数量多于元素数量（例如3x3网格有9个位置），隐藏多余的子图
for j in range(len(metals), len(axes_flat)):
    axes_flat[j].set_visible(False)

# --- 设置整个图的共享标签和总标题 ---
# 总标题
fig.suptitle('城区表层土壤中8种重金属元素污染指数(Pi)空间分布', fontsize=28, y=0.97, fontproperties=my_font_properties)

# 共享的X轴和Y轴标签
fig.supxlabel('X 坐标 (m)', fontsize=18, fontproperties=my_font_properties)
fig.supylabel('Y 坐标 (m)', fontsize=18, fontproperties=my_font_properties)

# 自动调整子图间距，防止标签重叠
# rect参数为总标题留出空间 [left, bottom, right, top]
plt.tight_layout(rect=[0, 0.03, 1, 0.94])

# --- 保存最终的综合图 ---
output_path = os.path.join(OUTPUT_DIR, 'composite_pollution_distribution_map.png')
plt.savefig(output_path, dpi=300, bbox_inches='tight')
plt.close(fig)

print(f"✅ 任务完成！综合污染分布图已保存在: {output_path}")

# (可选) 如果你还想保留原来的8张独立图，可以取消下面代码的注释
# print("\n正在生成独立的污染分布图...")
# for metal in metals:
#     # ... (此处可以粘贴您原来的单个绘图循环代码) ...
# print("所有独立的污染图也已生成。")
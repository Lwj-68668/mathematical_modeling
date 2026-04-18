import pandas as pd
import matplotlib.pyplot as plt
import os
import re
import matplotlib.font_manager as fm # 导入font_manager

# --- 1. 定义文件路径和输出目录 (使用您建议的健壮方式) ---
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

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

# --- Matplotlib 中文显示配置 ---
# 尝试查找特定中文字体文件的路径
font_path = None
# 常见的中文字体文件名及其对应的字体家族名
# 通常 'SimHei.ttf' (黑体) 或 'msyh.ttf' (微软雅黑) 是Windows上最可靠的选择
font_candidates = [
    ('simhei.ttf', 'SimHei'), # Windows 黑体
    ('msyh.ttf', 'Microsoft YaHei'), # Windows 微软雅黑 Regular
    ('msyhbd.ttf', 'Microsoft YaHei'), # Windows 微软雅黑 Bold
    ('wqy-zenhei.ttc', 'WenQuanYi Zen Hei'), # Linux 文泉驿正黑
    ('wqy-microhei.ttc', 'WenQuanYi Micro Hei'), # Linux 文泉驿微米黑
    ('PingFang.ttc', 'PingFang SC'), # macOS 苹方
    ('Arial Unicode.ttf', 'Arial Unicode MS') # 跨平台常用字体
]

# 遍历系统字体库，尝试找到一个可用的中文字体文件
print("\n正在尝试查找中文字体文件...")
for fpath in fm.findSystemFonts(fontpaths=None, fontext='ttf'):
    fname = os.path.basename(fpath).lower()
    for candidate_file, candidate_family in font_candidates:
        if candidate_file in fname:
            font_path = fpath
            # 如果找到，设置 Matplotlib 的全局字体参数
            plt.rcParams['font.family'] = candidate_family # 设置字体家族名
            plt.rcParams['font.sans-serif'] = [candidate_family] # 将其作为首选无衬线字体
            print(f"✅ 找到并使用字体文件: {font_path} (字体家族: {candidate_family})")
            break
    if font_path:
        break

if not font_path:
    # 如果没有找到特定的字体文件，则回退到通用字体名列表
    print("❌ 未找到特定中文字体文件。将回退到通用字体名列表。")
    plt.rcParams['font.family'] = 'sans-serif' # 设置默认字体家族为sans-serif
    plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'FangSong', 'KaiTi', 'Arial Unicode MS']
    # 如果回退，尝试使用通用 FontProperties (可能会再次查找)
    my_font_properties = fm.FontProperties(family='sans-serif')
    my_font_properties.set_name(plt.rcParams['font.sans-serif'][0]) # 尝试使用列表中第一个字体名
else:
    # 如果找到了字体文件，创建 FontProperties 对象，这将用于显式设置文本元素的字体
    my_font_properties = fm.FontProperties(fname=font_path)

# 解决负号 '-' 显示为方块的问题
plt.rcParams['axes.unicode_minus'] = False 
# --- Matplotlib 中文显示配置结束 ---

# --- 2. 定义数据加载和清洗函数 (保持不变) ---
def load_and_clean_md(filepath, header_row=0, skiprows=None):
    """
    从Markdown文件中加载表格数据并进行清洗。
    """
    try:
        df = pd.read_csv(filepath, sep='|', header=header_row, skiprows=skiprows, skipinitialspace=True)
        
        # 删除因前后'|'产生的空列
        if df.columns[0].strip() == '':
             df = df.iloc[:, 1:]
        if df.columns[-1].strip() == '':
             df = df.iloc[:, :-1]
        
        df.columns = df.columns.str.strip()
        df.dropna(how='all', inplace=True)
        return df
    except Exception as e:
        print(f"读取文件 {filepath} 时出错: {e}")
        return None

# --- 3. 加载所有数据文件 (修正了附件2的加载方式) ---
try:
    # 附件1: 标题在第4行 (index=3)
    locations_df = load_and_clean_md(LOCATION_FILE, header_row=3)
    
    # 附件2: 标题在第1行 (index=0)，并且需要跳过第2行 (index=1) 的分隔符
    concentrations_df = load_and_clean_md(CONCENTRATION_FILE, header_row=0, skiprows=[1])

    # 附件3: 标题在第4行 (index=3)
    background_df = load_and_clean_md(BACKGROUND_FILE, header_row=3)
    
    if locations_df is None or concentrations_df is None or background_df is None:
        exit()
        
    print("所有附件文件加载成功。")

except FileNotFoundError as e:
    print(f"错误: 找不到文件 {e.filename}。请确保脚本与附件文件在同一目录下。")
    exit()

# --- 4. 数据预处理和合并 (增加了更详细的错误捕获) ---
try:
    locations_df['编号'] = locations_df['编号'].astype(int)
    concentrations_df['编号'] = concentrations_df['编号'].astype(int)
except ValueError as e:
    print("错误: 在将 '编号' 列转换为整数时失败。")
    # 检查哪个DataFrame出了问题
    for df_name, df in [('locations_df', locations_df), ('concentrations_df', concentrations_df)]:
        for i, val in enumerate(df['编号']):
            try:
                int(val)
            except (ValueError, TypeError):
                print(f"问题出在 {df_name} 的第 {i+2} 行数据，值为: '{val}'")
                exit()
    exit()

data_df = pd.merge(locations_df, concentrations_df, on='编号')

background_df['元素'] = background_df['元素'].apply(lambda x: str(x).strip().split(' ')[0])
background_df.set_index('元素', inplace=True)

for col in background_df.columns:
    if col != '范围':
        background_df[col] = pd.to_numeric(background_df[col], errors='coerce')

# --- 5. 计算污染指数并绘图 ---
metals = background_df.index.tolist()
concentration_cols = {}
for metal in metals:
    for col_name in concentrations_df.columns:
        if str(col_name).strip().startswith(metal):
            concentration_cols[metal] = col_name
            data_df[col_name] = pd.to_numeric(data_df[col_name], errors='coerce')
            break

print("\n开始计算污染指数并生成图表...")

for metal in metals:
    if metal not in concentration_cols:
        print(f"警告: 在浓度数据中找不到金属 '{metal}' 对应的列，跳过。")
        continue
        
    conc_col = concentration_cols[metal]
    bg_value = background_df.loc[metal, '平均值']
    
    pi_col = f'{metal}_Pi'
    data_df[pi_col] = data_df[conc_col] / bg_value
    
    plt.style.use('seaborn-v0_8-whitegrid')
    fig, ax = plt.subplots(figsize=(12, 10))
    
    scatter = ax.scatter(
        data_df['x(m)'], 
        data_df['y(m)'], 
        c=data_df[pi_col],
        cmap='YlOrRd',
        alpha=0.8,
        s=40,
        edgecolor='k',
        linewidth=0.5
    )
    
    cbar = fig.colorbar(scatter, ax=ax)
    # 显式使用 fontproperties
    cbar.set_label(f'{metal} 污染指数 (Pi = 测量值/背景平均值)', fontsize=12, fontproperties=my_font_properties) 
    
    # 显式使用 fontproperties
    ax.set_title(f'{metal} 元素在城区表层土壤中的空间污染分布', fontsize=16, pad=20, fontproperties=my_font_properties)
    # 显式使用 fontproperties
    ax.set_xlabel('X 坐标 (m)', fontsize=12, fontproperties=my_font_properties)
    ax.set_ylabel('Y 坐标 (m)', fontsize=12, fontproperties=my_font_properties)
    ax.set_aspect('equal', adjustable='box')
    
    output_path = os.path.join(OUTPUT_DIR, f'{metal}_pollution_distribution.png')
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    
    print(f"已生成图表: {output_path}")

print(f"\n任务完成！所有 {len(metals)} 张污染分布图已保存在 '{OUTPUT_DIR}' 文件夹中。")
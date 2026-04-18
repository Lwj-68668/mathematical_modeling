import pandas as pd
import numpy as np
from sklearn.cluster import DBSCAN
import matplotlib.pyplot as plt
import os

# -----------------
# 1. 数据加载与准备
# -----------------
print("--- 步骤 1: 加载并合并数据 ---")

script_dir = os.path.dirname(os.path.abspath(__file__))
loc_path = os.path.join(script_dir, 'converted_csv', 'attachment1.csv')
conc_path = os.path.join(script_dir, 'converted_csv', 'attachment2.csv')

print(f"正在从以下路径加载文件: {loc_path}")
print(f"正在从以下路径加载文件: {conc_path}")

loc_df = pd.read_csv(loc_path)
conc_df = pd.read_csv(conc_path)

# --- [新修正] 清理和重命名列名，一劳永逸 ---
# 附件1的列重命名
loc_df.columns = ['编号', 'x', 'y', '海拔', '功能区']
# 附件2的列重命名 (假设它们被读成了简单形式)
# 为了保险起见，我们也可以手动重命名
conc_df.columns = ['编号', 'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn']
print("\n手动重命名后的列名:")
print("附件1:", loc_df.columns.tolist())
print("附件2:", conc_df.columns.tolist())
# -----------------------------------------------

data = pd.merge(loc_df, conc_df, on='编号')
print(f"数据加载完成，共 {len(data)} 个采样点。")


# -----------------
# 2. 计算内梅罗综合污染指数 (PN)
# -----------------
print("\n--- 步骤 2: 计算内梅罗综合污染指数 (PN) ---")

background_values = {
    'As': 3.6, 'Cd': 130, 'Cr': 31, 'Cu': 13.2, 
    'Hg': 35, 'Ni': 12.3, 'Pb': 31, 'Zn': 69
}

# 因为我们已经重命名了列，所以可以直接使用简单的元素名
Pi_df = pd.DataFrame()
for elem in background_values.keys():
    Pi_df[elem] = data[elem] / background_values[elem]

# 计算每个样本的 P_max 和 P_avg
P_max = Pi_df.max(axis=1)
P_avg = Pi_df.mean(axis=1)

# 计算内梅罗指数 PN
data['PN'] = np.sqrt((P_max**2 + P_avg**2) / 2)

# 定义污染等级
def get_pollution_level(pn):
    if pn <= 0.7: return '清洁'
    if pn <= 1.0: return '尚清洁'
    if pn <= 2.0: return '轻度污染'
    if pn <= 3.0: return '中度污染'
    return '重度污染'

data['Pollution_Level'] = data['PN'].apply(get_pollution_level)
print("\n内梅罗指数计算完成。各污染等级样本数:")
print(data['Pollution_Level'].value_counts())

# -----------------
# 3. 使用DBSCAN识别重度污染中心
# -----------------
print("\n--- 步骤 3: 使用DBSCAN识别重度污染中心 ---")

heavy_pollution_points = data[data['PN'] > 3.0].copy()

if not heavy_pollution_points.empty:
    # --- [新修正] 使用我们重命名后的列名 'x' 和 'y' ---
    coords = heavy_pollution_points[['x', 'y']].values
    # ----------------------------------------------------

    db = DBSCAN(eps=1500, min_samples=3).fit(coords)
    heavy_pollution_points['cluster'] = db.labels_
    
    unique_clusters = set(db.labels_) - {-1}
    print(f"DBSCAN 发现 {len(unique_clusters)} 个污染集群。")

    cluster_centers = []
    for k in unique_clusters:
        cluster_points = heavy_pollution_points[heavy_pollution_points['cluster'] == k]
        # --- [新修正] 使用我们重命名后的列名 'x' 和 'y' ---
        center_x = cluster_points['x'].mean()
        center_y = cluster_points['y'].mean()
        # ----------------------------------------------------
        center_pn_avg = cluster_points['PN'].mean()
        cluster_centers.append((center_x, center_y, center_pn_avg))
        print(f"  - 集群 {k}: 中心坐标 (x, y) ≈ ({center_x:.0f}, {center_y:.0f}), 平均PN值: {center_pn_avg:.2f}")
    
    with open('cluster_centers.txt', 'w') as f:
        for x_center, y_center, _ in cluster_centers:
            f.write(f"{x_center},{y_center}\n")
    print("\n污染中心坐标已保存到 cluster_centers.txt")

else:
    print("未发现重度污染点，无法进行聚类。")
    cluster_centers = []

# -----------------
# 4. 可视化综合污染图与聚类结果
# -----------------
print("\n--- 步骤 4: 生成可视化图表 ---")

plt.style.use('seaborn-v0_8-whitegrid')
fig, ax = plt.subplots(figsize=(14, 12))

# --- [新修正] 使用我们重命名后的列名 'x' 和 'y' ---
scatter = ax.scatter(data['x'], data['y'], c=data['PN'], cmap='viridis_r', 
                     s=30, alpha=0.8, vmin=0, vmax=10, label='采样点 (颜色: PN值)')

if cluster_centers:
    for i, (x_center, y_center, _) in enumerate(cluster_centers):
        ax.plot(x_center, y_center, 'rP', markersize=15, markeredgecolor='k', 
                label=f'污染源 {i+1}' if i == 0 else "")
        ax.text(x_center + 300, y_center + 300, f'源 {i+1}', color='red', fontsize=12, weight='bold')
# ----------------------------------------------------

cbar = fig.colorbar(scatter, ax=ax, shrink=0.8)
cbar.set_label('内梅罗综合污染指数 (PN)', fontsize=12)
ax.set_xlabel('X坐标 (m)', fontsize=12)
ax.set_ylabel('Y坐标 (m)', fontsize=12)
ax.set_title('城市表层土壤综合污染空间分布及污染源识别', fontsize=16, weight='bold')
ax.set_aspect('equal', adjustable='box')
ax.legend(loc='upper right')
plt.grid(True)
plt.savefig('pollution_map_with_sources.png', dpi=300)
plt.show()

print("\n分析完成。可视化图已保存为 pollution_map_with_sources.png")
import pandas as pd
import os # 导入 os 模块，用于处理文件路径

# --- 1. 从题目中提取的常量 ---
# 传送带速度 (cm/min)
BELT_SPEED_CMPM = 70.0
# 转换为 cm/s
BELT_SPEED_CMPS = BELT_SPEED_CMPM / 60.0

# 炉子各部分几何尺寸 (cm)
PRE_FURNACE_LEN = 25.0
SMALL_ZONE_LEN = 30.5
GAP_LEN = 5.0
POST_FURNACE_LEN = 25.0
NUM_ZONES = 11

# --- 2. 定义一个函数来判断所在区域 ---
def get_zone_by_distance(distance):
    """根据距离炉子入口的距离，判断当前所在的区域。"""
    
    # 检查是否在炉前区域
    if distance < 0:
        return "尚未进入炉子" # 或者 "炉前区域（负距离）"

    # 炉前区域
    if distance < PRE_FURNACE_LEN:
        return "炉前区域"

    # 循环检查11个温区和10个间隙区
    current_pos = PRE_FURNACE_LEN # 从炉前区域结束位置开始
    for i in range(1, NUM_ZONES + 1):
        # 小温区
        zone_end_pos = current_pos + SMALL_ZONE_LEN
        if current_pos <= distance < zone_end_pos:
            return f"小温区{i}"
        current_pos = zone_end_pos

        # 间隙区 (如果不是最后一个温区)
        if i < NUM_ZONES: # 最后一个温区后面没有间隙直接是炉后区域
            gap_end_pos = current_pos + GAP_LEN
            if current_pos <= distance < gap_end_pos:
                return f"间隙区{i}-{i+1}"
            current_pos = gap_end_pos
            
    # 炉后区域
    post_furnace_end_pos = current_pos + POST_FURNACE_LEN
    if current_pos <= distance < post_furnace_end_pos:
        return "炉后区域"

    # 超过所有定义区域，则已出炉
    return "已出炉"

# --- 3. 主处理逻辑 ---
def main():
    # 获取当前脚本的目录，用于构建文件路径
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # 定义输入Excel文件和输出CSV文件的名称
    excel_file_name = '附件.xlsx'
    output_csv_name = 'extended_furnace_data.csv'
    
    # 构建文件的完整路径
    excel_file_path = os.path.join(script_dir, excel_file_name)
    output_csv_path = os.path.join(script_dir, output_csv_name)

    # *** 关键修改在这里！根据你实际读取到的列名进行修改 ***
    # 实际读取到的列名是 '时间(s)' 和 '温度(ºC)'
    time_col = '时间(s)'
    temp_col = '温度(ºC)' # 注意这里，将 '°C' 改为 'ºC'

    try:
        # 读取Excel文件
        print(f"尝试从 '{excel_file_path}' 读取数据...")
        df = pd.read_excel(excel_file_path)
        print("数据读取成功。")
        
        # 打印实际读取到的列名，方便用户调试
        print(f"实际读取到的列名: {df.columns.tolist()}")

        # 检查必需的列是否存在
        if time_col not in df.columns or temp_col not in df.columns:
            # 如果列名不匹配，则抛出KeyError，由后续except块捕获并给出详细提示
            raise KeyError(
                f"Excel文件中未找到必需的列。请确保包含 '{time_col}' 和 '{temp_col}'。"
            )
        
        # 计算新列 '距离(cm)'
        df['距离(cm)'] = df[time_col] * BELT_SPEED_CMPS
        
        # 计算新列 '所在区域'
        df['所在区域'] = df['距离(cm)'].apply(get_zone_by_distance)
        
        # 调整列的顺序，使其更具可读性
        df = df[[time_col, '距离(cm)', '所在区域', temp_col]]
        
        # 为了在控制台完整显示，设置pandas显示选项
        pd.set_option('display.max_rows', None) # 显示所有行
        pd.set_option('display.width', 150)    # 增加宽度以防截断
        pd.set_option('display.max_columns', None) # 显示所有列
        
        print("\n扩展后的数据表格（部分显示，因行数可能过多）：")
        # 打印数据框的前5行和后5行，或如果总行数少于10行则全部打印
        if len(df) > 10:
            print(df.head())
            print("...")
            print(df.tail())
        else:
            print(df) # 如果数据量不大，直接全部打印
        
        # 将扩展后的表格保存为新的CSV文件
        df.to_csv(output_csv_path, index=False, encoding='utf-8-sig')
        print(f"\n结果已成功保存到文件: {output_csv_path}")

    except FileNotFoundError:
        print(f"错误：未找到文件 '{excel_file_path}'。")
        print("请确认 '附件.xlsx' 文件确实存在于脚本所在的目录：")
        print(f"  {script_dir}")
    except KeyError as e:
        print(f"数据处理错误：{e}")
        print("请检查Excel文件中列名是否与脚本中定义的 'time_col' 和 'temp_col' 变量严格匹配。")
        print(f"  脚本中期望的列名：'{time_col}' 和 '{temp_col}'")
        print(f"  实际读取到的列名：{df.columns.tolist()}") # 再次提示实际列名
    except pd.errors.EmptyDataError:
        print(f"错误：文件 '{excel_file_path}' 为空或不包含可解析的数据。")
    except pd.errors.ParserError:
        print(f"错误：无法解析文件 '{excel_file_path}'。请检查文件格式是否正确（Excel XLSX/XLS）。")
    except Exception as e:
        print(f"处理过程中发生未知错误: {type(e).__name__}: {e}")

# --- 4. 脚本入口点 ---
if __name__ == "__main__":
    main()
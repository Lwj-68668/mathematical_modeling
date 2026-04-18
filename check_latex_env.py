#!/usr/bin/env python3
import re

def check_latex_environments(filename):
    """检查LaTeX文件中的环境匹配情况"""
    with open(filename, 'r', encoding='utf-8') as f:
        content = f.read()
    
    lines = content.split('\n')
    
    # 查找所有的begin和end环境
    begin_pattern = r'\\begin\{([^}]+)\}'
    end_pattern = r'\\end\{([^}]+)\}'
    
    environments = []
    
    for i, line in enumerate(lines, 1):
        # 跳过注释行
        if line.strip().startswith('%'):
            continue
            
        # 查找begin环境
        begin_matches = re.finditer(begin_pattern, line)
        for match in begin_matches:
            env_name = match.group(1)
            environments.append(('begin', env_name, i, line.strip()))
        
        # 查找end环境
        end_matches = re.finditer(end_pattern, line)
        for match in end_matches:
            env_name = match.group(1)
            environments.append(('end', env_name, i, line.strip()))
    
    # 检查匹配情况
    stack = []
    unmatched = []
    
    for env_type, env_name, line_num, line_content in environments:
        if env_type == 'begin':
            stack.append((env_name, line_num, line_content))
        elif env_type == 'end':
            if stack and stack[-1][0] == env_name:
                stack.pop()
            else:
                unmatched.append(('unmatched_end', env_name, line_num, line_content))
    
    # 剩余的begin环境没有匹配的end
    for env_name, line_num, line_content in stack:
        unmatched.append(('unmatched_begin', env_name, line_num, line_content))
    
    return unmatched

if __name__ == "__main__":
    filename = "Paper2011A/example.tex"
    unmatched = check_latex_environments(filename)
    
    if unmatched:
        print("发现未匹配的LaTeX环境:")
        for issue_type, env_name, line_num, line_content in unmatched:
            if issue_type == 'unmatched_begin':
                print(f"第{line_num}行: 未关闭的 \\begin{{{env_name}}}")
            else:
                print(f"第{line_num}行: 多余的 \\end{{{env_name}}}")
            print(f"  内容: {line_content}")
            print()
    else:
        print("所有LaTeX环境都正确匹配!")

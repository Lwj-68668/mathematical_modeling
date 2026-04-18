function [data, grid_x, grid_y, grid_altitude] = prepare_data()
    % 加载数据
    loc_data = readtable('attachment1.csv');
    conc_data = readtable('attachment2.csv');
    
    % 清理列名（MATLAB会自动处理，但以防万一）
    loc_data.Properties.VariableNames = {'ID', 'x', 'y', 'Altitude', 'FuncArea'};
    conc_data.Properties.VariableNames{1} = 'ID';
    
    % 合并数据
    data = outerjoin(loc_data, conc_data, 'Keys', 'ID', 'MergeKeys', true);
    
    % 定义背景值
    bg_values = containers.Map(...
        {'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn'}, ...
        [3.6, 130, 31, 13.2, 35, 12.3, 31, 69]);
    
    % 计算内梅罗综合指数
    metals = bg_values.keys;
    p_indices = zeros(height(data), length(metals));
    for i = 1:length(metals)
        metal = metals{i};
        p_indices(:, i) = data.(metal) / bg_values(metal);
    end
    
    p_avg = mean(p_indices, 2);
    p_max = max(p_indices, [], 2);
    data.P_nemerow = sqrt((p_avg.^2 + p_max.^2) / 2);
    
    fprintf('数据准备完成。\n');
    
    % --- 创建插值网格和地形数据 ---
    x = data.x;
    y = data.y;
    altitude = data.Altitude;
    
    [grid_x, grid_y] = meshgrid(linspace(min(x), max(x), 200), linspace(min(y), max(y), 200));
    
    % 插值得到连续的海拔数据
    altitude_interp = scatteredInterpolant(x, y, altitude, 'natural');
    grid_altitude = altitude_interp(grid_x, grid_y);
    
    fprintf('地形数据插值完成。\n');
end
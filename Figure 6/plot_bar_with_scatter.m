function plot_bar_with_scatter(means, sems, raw_data, group_names, colors, title_str, ylabel_str, save_name)
    % 创建图形
    figure('Position', [100, 100, 800, 600], 'Color', 'w');
    hold on;
    
    % 绘制柱状图
    bar_handles = bar(1:length(means), means, 'FaceColor', 'flat');
    
    % 确保所有颜色都是有效的 RGB 三元组
    for i = 1:length(means)
        % 验证颜色值
        if any(colors{i} > 1) || any(colors{i} < 0)
            % 如果颜色值在 0-255 范围，转换为 0-1 范围
            colors{i} = colors{i} / 255;
        end
        
        % 设置颜色
        bar_handles.CData(i, :) = colors{i};
    end
    
    % 添加 SEM 误差条
    errorbar(1:length(means), means, sems, 'k.', 'LineWidth', 1.5, 'CapSize', 15);
    
    % 添加个体数据点 (带抖动)
    for i = 1:length(raw_data)
        if ~isempty(raw_data{i})
            % 计算抖动位置 (避免重叠)
            jitter = 0.15 * (rand(size(raw_data{i})) - 0.5); % -0.5 到 0.5 之间的随机值
            
            % 创建 RGBA 颜色 (带透明度)
            face_color = colors{i};
            edge_color = max(0, min(1, face_color * 0.8)); % 稍深的边框颜色
            
            % 绘制个体数据点
            scatter(i + jitter, raw_data{i}, ...
                50, ... % 点大小
                'MarkerFaceColor', face_color, ...
                'MarkerFaceAlpha', 0.6, ... % 60% 透明度
                'MarkerEdgeColor', edge_color, ...
                'MarkerEdgeAlpha', 0.8);    % 80% 边框透明度
        end
    end
    
    % 美化图形
    set(gca, 'FontSize', 12, 'LineWidth', 1.5, 'XTick', 1:length(group_names));
    xticklabels(group_names);
    xlabel('Intruder Type', 'FontSize', 14);
    ylabel(ylabel_str, 'FontSize', 14);
    title(title_str, 'FontSize', 16, 'FontWeight', 'bold');
    box off;
    grid on;
    
    % 添加图例
    h = [];
    h(1) = plot(NaN, NaN, 'o', 'MarkerSize', 8, 'MarkerFaceColor', [0.5, 0.5, 0.5], 'MarkerEdgeColor', 'k');
    h(2) = plot(NaN, NaN, 'k', 'LineWidth', 1.5);
    legend(h, {'Individual Data', 'Mean ± SEM'}, 'Location', 'best', 'Box', 'off');
    
    % 保存图像
    saveas(gcf, save_name);
    print(gcf, [save_name(1:end-4), '.pdf'], '-dpdf', '-bestfit');
end
close all; clear all;clc
dbstop if error


Group=["control","shRNA"];
timewindow_control=[2,30;30,60];
timewindow_shRNA=[2,8;20,60];
Intruder=["female","male","female_urine","male_urine","object","pup"];
Gender=["male","female"];


fidx=dir('DATA_*forAverage.mat');
DataRecord={};
dataRecord=[];
groupRecord={};
postDayRecord=[];

intruderTypeRecord=[];
DeltaDataRecord=[];
genderRecord=[];
batchRecord=[];
filenameRecord={};


for n=1:length(fidx)
    filename=fidx(n).name;
    load(filename)
    disp(strcat(num2str(n),'/',num2str(length(fidx)),'--',filename));
    groupRecord=[groupRecord,group];
    postDayRecord=[postDayRecord,postDay];
    intruderTypeRecord=[intruderTypeRecord,intruderType];

    DeltaDataRecord=[DeltaDataRecord,DeltaData_truncated];
    filenameRecord{n}=thisfile;
    genderRecord=[genderRecord,gender];
    batchRecord=[batchRecord,batch];
    % pause
end
for k=1:length(Group)
    switch k
        case 1
            timewindow=timewindow_control;
        case 2
            timewindow=timewindow_shRNA;
    end
    
    for kk=1:2 % 改变timewindow
        for kkk=1:length(Intruder)
            for a=1 %male

                idx=find(groupRecord==Group(k)&genderRecord==Gender(a)&...
                    postDayRecord>timewindow(kk,1)&postDayRecord<=timewindow_shRNA(kk,2)&...
                    intruderTypeRecord==Intruder{kkk});

                dataRecord=[];
                if ~isempty(idx)
                    identity=unique(batchRecord(idx));
                    for b= 1:length(identity)
                        n=find(batchRecord(idx)==identity(b));
                        data=mean(DeltaDataRecord(:,idx(n)),2);
                        dataRecord=[dataRecord,data];
                        disp([identity(b),'/',Group{k},'/',num2str(postDayRecord(idx(n))),'/',Intruder{kkk}])
                        plot(dataRecord)
                        %                         pause
                    end
                    DataRecord{k}{a}{kkk}=dataRecord;
                else

                    DataRecord{k}{a}{kkk}=nan(1,size(DeltaDataRecord,1));

                end
            end
        end
    end
end
% pause
%% Figure 1
% close all
% a=1; % 1 for male;2 for female
% colorma=distinguishable_colors(50);
% %浅橙色[1,0.87,0.68];橙色[1,0.38,0];浅灰色[0.75,0.75,0.75];深灰色[0.5,0.54,0.53
% pretime=20;
% postime=50;
% data=[];
% i=0;
%
% for k=2%1:length(Group)
%     i=i+1;
%     for kkk=1:length(Intruder)
%         figure(k),hold on
%         subplot(1,length(Intruder),kkk)
%         data=DataRecord{k}{a}{kkk};
%         tspan=linspace(-pretime,postime,size(data,1));
%         plot(tspan',data);
%
%         dataMean=mean(data,2);
%         if ~isnan(dataMean)
%             sem=std(data,0,2)./sqrt(size(data,2));
%             shadedErrorBar(tspan',dataMean,sem,{'-','color',colorma(kkk,:)},0);
%         end
%         xlim([-20 50])
%         ylim([-5 75])
%         title([Intruder(kkk), '--n=',num2str(size(data,2))])
%         box off
%         % pause
%     end
%
% end

% %% Z score  plot
%
% close all;
% for k=1:length(Group)
%
%     for kkk=1:length(Intruder)
%         figure(100),hold on
%         subplot(1,length(Intruder),kkk)
%
%         data=DataRecord{k}{a}{kkk};
%         dataZscore=(data-mean(data,1))./std(data,0,1); %Z score = (x-mean)/std, x = ΔF/F.
%         tspan=linspace(-pretime,postime,size(data,1));
%         %                     plot(tspan',dataZscore);
%         data=dataZscore;
%         dataMean=mean(data,2);
%         if ~isnan(dataMean)
%             sem=std(data,0,2)./sqrt(size(data,2));
%             shadedErrorBar(tspan',dataMean,sem,{'-','markerfacecolor',colorma(kkk,:)});
%         end
%         %
%         ylim([-2 5])
%         box off
%     end
% end
%
%

%% statistics
close all
a = 1; % 1 for male; 2 for female

% 专业科学配色方案
color_palette = struct();
color_palette.intruder1 = [0.90, 0.33, 0.23];  % 红橙色
color_palette.intruder2 = [0.23, 0.49, 0.71];  % 深蓝色
color_palette.intruder3 = [0.15, 0.68, 0.38];  % 翡翠绿
color_palette.intruder4 = [0.89, 0.61, 0.06];  % 琥珀黄
color_palette.intruder5 = [0.58, 0.40, 0.74];  % 紫罗兰
color_palette.intruder6 = [0.00, 0.62, 0.45];  % 青绿色

% 中性背景色
bg_gray = [0.96, 0.96, 0.96];  % 浅灰背景
grid_gray = [0.85, 0.85, 0.85]; % 网格线灰

pretime = 20;
postime = 50;
i = 0;

% 初始化存储结构
stat_results = struct();

% 主循环
for k = 1%:length(Group)
    i = i + 1;

    % 创建主图形
    fig = figure(k);
    set(fig, 'Position', [100, 100, 1200, 600], 'Color', 'w');

    % 初始化存储峰值和AUC
    all_peaks = cell(1, length(Intruder));
    all_auc = cell(1, length(Intruder));
    group_names = cell(1, length(Intruder));

    % 初始化存储尿液刺激数据的变量
    urine_data = struct();
    urine_data.female = [];
    urine_data.male = [];
    urine_data.tspan = [];
    urine_data.colors = struct('female', [], 'male', []);

    for kkk = 1:4%length(Intruder)
        % 获取当前入侵者类型名称
        intruder_name = Intruder{kkk};
        group_names{kkk} = intruder_name;

        % 获取对应颜色
        color_field = ['intruder' num2str(kkk)];
        if isfield(color_palette, color_field)
            line_color = color_palette.(color_field);
        else
            % 默认颜色 (深灰色)
            line_color = [0.3, 0.3, 0.3];
        end

        % 创建子图
        subplot(1, length(Intruder), kkk);
        set(gca, 'Color', bg_gray, 'GridColor', grid_gray);
        grid on;
        hold on;

        % 获取数据
        data = DataRecord{k}{a}{kkk};
        tspan = linspace(-pretime, postime, size(data, 1));

        % 初始化当前intruder的存储
        peaks = zeros(1, size(data, 2));
        auc_values = zeros(1, size(data, 2));

        % 绘制所有轨迹并计算峰值/AUC
        for trace_idx = 1:size(data, 2)
            trace = data(:, trace_idx);
            plot(tspan, trace, 'Color', [line_color, 0.1], 'LineWidth', 0.5);

            % 计算峰值 (事件后0-50秒)
            post_window = tspan >= 0 & tspan <= 50;
            peaks(trace_idx) = max(trace(post_window));

            % % 计算AUC (基线校正后)
            baseline = mean(trace(tspan >= -20 & tspan <0)); % 事件前基线
            auc_values(trace_idx) = trapz(tspan(post_window), trace(post_window) - baseline);
        end

        % 存储结果
        all_peaks{kkk} = peaks;
        all_auc{kkk} = auc_values;

        % 计算均值和误差
        dataMean = mean(data, 2);
        if ~isnan(dataMean)
            sem = std(data, 0, 2) ./ sqrt(size(data, 2));

            % 修复填充区域
            x_fill = [tspan, fliplr(tspan)];
            y_fill = [dataMean' + sem', fliplr(dataMean' - sem')];

            % 绘制误差带
            fill(x_fill, y_fill, line_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

            % 绘制均值线
            plot(tspan, dataMean, 'Color', line_color, 'LineWidth', 2.5);

            % 添加事件标记
            plot([0, 0], ylim, 'k--', 'LineWidth', 1.5);
        end

        % 设置坐标轴范围
        xlim([-20, 50]);
        ylim([-5, 75]);

        % 优化标题
        title(sprintf('%s (n = %d)', intruder_name, size(data, 2)), ...
            'FontSize', 14, 'FontWeight', 'bold');

        % 添加坐标轴标签
        ylabel('Normalized \Delta F/F', 'FontSize', 13);
        xlabel('Time (Seconds)', 'FontSize', 13);

        box off;

        % ===== 额外：存储尿液刺激数据用于Figure 5 =====
        if strcmpi(intruder_name, 'female_urine') || strcmpi(intruder_name, 'male_urine')
            % 存储数据
            urine_data.(strrep(lower(intruder_name), '_', '')) = data;
            urine_data.colors.(strrep(lower(intruder_name), '_', '')) = line_color;
            urine_data.tspan = tspan;  % 假设所有组的时间轴相同
        end
    end



    % 添加整体标题
    sgtitle(sprintf('Group %d Calcium Dynamics by Intruder Type', k), ...
        'FontSize', 16, 'FontWeight', 'bold');

    % 添加图例
    h = zeros(3, 1);
    h(1) = plot(NaN, NaN, 'Color', [0.5, 0.5, 0.5, 0.1], 'LineWidth', 2);
    h(2) = plot(NaN, NaN, 'Color', line_color, 'LineWidth', 2.5);
    h(3) = plot(NaN, NaN, 'k--', 'LineWidth', 1.5);
    legend(h, {'Individual Traces', 'Mean', 'Event Onset'}, ...
        'Box', 'off', 'Location', 'best', 'Orientation', 'horizontal');

    % 保存高质量图片
    saveas(fig, sprintf('Group_%d_Intruder_Comparison.png', k));

    % ========== 统计分析与柱状图 (修复版本) ==========
    % 准备统计检验
    stat_results.group = k;
    stat_results.intruder_names = group_names;

    % 1. 峰值分析 - 处理不同样本量
    all_peaks_vector = [];
    group_labels_peak = [];
    for kkk = 1:length(Intruder)
        % 确保数据为列向量
        peaks_col = all_peaks{kkk}(:);
        all_peaks_vector = [all_peaks_vector; peaks_col];
        group_labels_peak = [group_labels_peak; kkk * ones(length(peaks_col), 1)];
    end

    % 执行ANOVA
    if ~isempty(all_peaks_vector)
        [p_peak, tbl_peak, stats_peak] = anova1(all_peaks_vector, group_labels_peak, 'off');

        % 存储峰值结果
        stat_results.peak.means = cellfun(@mean, all_peaks);
        stat_results.peak.sems = cellfun(@(x) std(x)/sqrt(length(x)), all_peaks);
        stat_results.peak.raw = all_peaks;
        stat_results.peak.anova_p = p_peak;

        % 3. 多重比较 (Tukey-Kramer)
        if p_peak < 0.05
            c_peak = multcompare(stats_peak, 'CType', 'tukey-kramer', 'Display', 'off');
            stat_results.peak.multcompare = c_peak;
        else
            c_peak = [];
        end
    else
        p_peak = NaN;
        c_peak = [];
        stat_results.peak.means = NaN(1, length(Intruder));
        stat_results.peak.sems = NaN(1, length(Intruder));
        stat_results.peak.anova_p = NaN;
    end

    % 2. AUC分析 - 处理不同样本量
    all_auc_vector = [];
    group_labels_auc = [];
    for kkk = 1:length(Intruder)
        % 确保数据为列向量
        auc_col = all_auc{kkk}(:);
        all_auc_vector = [all_auc_vector; auc_col];
        group_labels_auc = [group_labels_auc; kkk * ones(length(auc_col), 1)];
    end

    % 执行ANOVA
    if ~isempty(all_auc_vector)
        [p_auc, tbl_auc, stats_auc] = anova1(all_auc_vector, group_labels_auc, 'off');

        % 存储AUC结果
        stat_results.auc.means = cellfun(@mean, all_auc);
        stat_results.auc.sems = cellfun(@(x) std(x)/sqrt(length(x)), all_auc);
        stat_results.auc.raw = all_auc;
        stat_results.auc.anova_p = p_auc;

        % 多重比较 (Tukey-Kramer)
        if p_auc < 0.05
            c_auc = multcompare(stats_auc, 'CType', 'tukey-kramer', 'Display', 'off');
            stat_results.auc.multcompare = c_auc;
        else
            c_auc = [];
        end
    else
        p_auc = NaN;
        c_auc = [];
        stat_results.auc.means = NaN(1, length(Intruder));
        stat_results.auc.sems = NaN(1, length(Intruder));
        stat_results.auc.anova_p = NaN;
    end

    % 保存统计结果
    save(sprintf('Group_%d_Statistics.mat', k), 'stat_results');

    % ========== 绘制柱状图 ==========
    % 在您的主代码中调用此函数 (峰值柱状图)
    plot_bar_with_scatter(...
        stat_results.peak.means, ...
        stat_results.peak.sems, ...
        stat_results.peak.raw, ...
        group_names, ...
        arrayfun(@(x) color_palette.(['intruder' num2str(x)]), 1:length(group_names), 'UniformOutput', false), ...
        sprintf('Peak Calcium Response (Group %d)', k), ...
        'Peak \Delta F/F', ...
        sprintf('Group_%d_Peak_Comparison.png', k));

    % 在您的主代码中调用此函数 (AUC柱状图)

    plot_bar_with_scatter(...
        stat_results.auc.means, ...
        stat_results.auc.sems, ...
        stat_results.auc.raw, ...
        group_names, ...
        arrayfun(@(x) color_palette.(['intruder' num2str(x)]), 1:length(group_names), 'UniformOutput', false), ...
        sprintf('Calcium Response AUC (Group %d)', k), ...
        'AUC (baseline corrected)', ...
        sprintf('Group_%d_AUC_Comparison.png', k));
    box off;
    grid on;



    % ========== 输出统计结果 ==========
    fprintf('\n===== Group %d Statistical Results =====\n', k);

    % 输出峰值结果
    fprintf('\nPeak Values:\n');
    fprintf('%-15s %-10s %-10s\n', 'Intruder', 'Mean', 'SEM');
    for kkk = 1:length(Intruder)
        fprintf('%-15s %-10.3f %-10.3f\n', group_names{kkk}, ...
            stat_results.peak.means(kkk), stat_results.peak.sems(kkk));
    end
    fprintf('ANOVA p-value: %.4f\n', p_peak);

    % 输出AUC结果
    fprintf('\nAUC Values:\n');
    fprintf('%-15s %-10s %-10s\n', 'Intruder', 'Mean', 'SEM');
    for kkk = 1:length(Intruder)
        fprintf('%-15s %-10.3f %-10.3f\n', group_names{kkk}, ...
            stat_results.auc.means(kkk), stat_results.auc.sems(kkk));
    end
    fprintf('ANOVA p-value: %.4f\n', p_auc);

    % 输出多重比较结果
    if p_peak < 0.05
        fprintf('\nPeak Multiple Comparisons (Tukey-Kramer):\n');
        fprintf('%-15s vs %-15s: p = %.4f\n', ...
            group_names{c_peak(:,1)}, group_names{c_peak(:,2)}, c_peak(:,6));
    end

    if p_auc < 0.05
        fprintf('\nAUC Multiple Comparisons (Tukey-Kramer):\n');
        fprintf('%-15s vs %-15s: p = %.4f\n', ...
            group_names{c_auc(:,1)}, group_names{c_auc(:,2)}, c_auc(:,6));
    end
end


%% ===== 性别偏好编码对比图代码 =====
% ===== 创建 Figure 5：显示所有原始 trace =====
fig5 = figure(5);
clf(fig5);
set(fig5, 'Position', [100, 100, 1000, 800], 'Color', 'w');

% 获取数据
data_female_urine = urine_data.femaleurine;
data_male_urine = urine_data.maleurine;
t = urine_data.tspan;

% 确保所有向量是列向量
t = t(:);

% 确定子图布局
n_traces_f = size(data_female_urine, 2);
n_traces_m = size(data_male_urine, 2);
n_total = max(n_traces_f, n_traces_m);

% 创建网格布局
grid_rows = ceil(sqrt(n_total));
grid_cols = ceil(n_total / grid_rows);

% 设置颜色
female_color = urine_data.colors.femaleurine;
male_color = urine_data.colors.maleurine;

% 为每个 trace 创建子图
for trace_idx = 1:n_total
    subplot(grid_rows, grid_cols, trace_idx);
    hold on;

    % 绘制 female urine trace (如果存在)
    if trace_idx <= n_traces_f
        plot(t, data_female_urine(:, trace_idx), 'Color', female_color, 'LineWidth', 1.5);
    end

    % 绘制 male urine trace (如果存在)
    if trace_idx <= n_traces_m
        plot(t, data_male_urine(:, trace_idx), 'Color', male_color, 'LineWidth', 1.5);
    end

    % 添加事件标记
    plot([0, 0], ylim, 'k--', 'LineWidth', 1);

    % 设置坐标轴范围
    xlim([-20, 50]);

    % 添加标题
    title(sprintf('Trace %d', trace_idx), 'FontSize', 10);

    % 只在左侧和底部添加标签
    if mod(trace_idx, grid_cols) == 1 || grid_cols == 1
        ylabel('\Delta F/F', 'FontSize', 9);
    end

    if trace_idx > (grid_rows - 1) * grid_cols
        xlabel('Time (s)', 'FontSize', 9);
    end

    grid on;
    box off;
end

% 添加整体标题和说明
sgtitle(sprintf('Urine Stimuli Traces Comparison (Group %d)', k), 'FontSize', 14, 'FontWeight', 'bold');

% 添加图例
legend_ax = axes(fig5, 'Position', [0.8, 0.9, 0.1, 0.05], 'Visible', 'off');
hold(legend_ax, 'on');
plot(legend_ax, [0, 1], [0, 0], 'Color', female_color, 'LineWidth', 2, 'DisplayName', 'Female Urine');
plot(legend_ax, [0, 1], [0.1, 0.1], 'Color', male_color, 'LineWidth', 2, 'DisplayName', 'Male Urine');
legend(legend_ax, 'Location', 'northwest', 'Box', 'off');

% 添加样本量信息
text(0.5, 0.5, sprintf('Female Urine: %d traces\nMale Urine: %d traces', n_traces_f, n_traces_m), ...
    'Units', 'normalized', 'FontSize', 10, 'HorizontalAlignment', 'center', ...
    'BackgroundColor', 'w');

% 保存图像
saveas(fig5, sprintf('Group_%d_Urine_Traces.png', k));




%% ========== 简化的统计结果保存 ==========

% 创建描述性统计表格
desc_data = cell(length(Intruder), 8); % 预分配单元格数组
for kkk = 1:length(Intruder)
    intruder_name = Intruder{kkk};

    % 获取峰值统计
    [peak_mean, peak_sem, peak_n] = get_stat_data(all_peaks, kkk);

    % 获取AUC统计
    [auc_mean, auc_sem, auc_n] = get_stat_data(all_auc, kkk);

    % 收集数据
    desc_data(kkk, :) = {intruder_name, peak_mean, peak_sem, peak_n, ...
        auc_mean, auc_sem, auc_n, k};
end

% 创建表格并保存
desc_table = cell2table(desc_data, ...
    'VariableNames', {'Intruder', 'Peak_Mean', 'Peak_SEM', 'Peak_N', ...
    'AUC_Mean', 'AUC_SEM', 'AUC_N', 'Group'});
writetable(desc_table, sprintf('Group_%d_Descriptive_Stats.csv', k));

% 创建并保存ANOVA结果
if ~isnan(p_peak) || ~isnan(p_auc)
    anova_data = {};
    if ~isnan(p_peak)
        anova_data = [anova_data; {'Peak', p_peak, 'ANOVA', k}];
    end
    if ~isnan(p_auc)
        anova_data = [anova_data; {'AUC', p_auc, 'ANOVA', k}];
    end

    anova_table = cell2table(anova_data, ...
        'VariableNames', {'Measure', 'P_Value', 'Test', 'Group'});
    writetable(anova_table, sprintf('Group_%d_ANOVA_Results.csv', k));
end

% 创建并保存多重比较结果
multcomp_data = {};
measures = {'peak', 'auc'};

for m = 1:length(measures)
    measure = measures{m};
    if isfield(stat_results, measure) && ...
            isfield(stat_results.(measure), 'multcompare') && ...
            ~isempty(stat_results.(measure).multcompare)

        comp_data = stat_results.(measure).multcompare;

        for comp = 1:size(comp_data, 1)
            g1_idx = comp_data(comp, 1);
            g2_idx = comp_data(comp, 2);

            multcomp_data = [multcomp_data; ...
                {upper(measure), group_names{g1_idx}, group_names{g2_idx}, ...
                comp_data(comp, 3), comp_data(comp, 4), comp_data(comp, 5), ...
                comp_data(comp, 6), k}];
        end
    end
end

if ~isempty(multcomp_data)
    multcomp_table = cell2table(multcomp_data, ...
        'VariableNames', {'Measure', 'Group1', 'Group2', ...
        'LowerCI', 'Difference', 'UpperCI', 'P_Value', 'Group'});
    writetable(multcomp_table, sprintf('Group_%d_Multiple_Comparisons.csv', k));
end

%% ===== 计算偏好指数并进行统计检验 =====
% 定义需要计算偏好指数的组对
pref_pairs = {
    {'female', 'male'}, 'gender';
    {'female_urine', 'male_urine'}, 'urine'
    };

% 初始化结果结构
pref_results = struct();

% 循环计算每种偏好指数
for pair_idx = 1:size(pref_pairs, 1)
    % 获取当前配对的组名和类型
    pair_groups = pref_pairs{pair_idx, 1};
    pair_type = pref_pairs{pair_idx, 2};

    % 初始化存储
    pref_peak = [];
    pref_auc = [];

    % 获取两个组的索引
    group1_idx = find(strcmpi(Intruder, pair_groups{1}));
    group2_idx = find(strcmpi(Intruder, pair_groups{2}));

    % 检查是否找到两组
    if ~isempty(group1_idx) && ~isempty(group2_idx)
        % 提取峰值数据
        group1_peak = stat_results.peak.raw{group1_idx};
        group2_peak = stat_results.peak.raw{group2_idx};

        % 提取AUC数据
        group1_auc = stat_results.auc.raw{group1_idx};
        group2_auc = stat_results.auc.raw{group2_idx};

        % 确保样本量匹配（取最小样本量）
        min_n = min([length(group1_peak), length(group2_peak)]);
        if min_n > 0
            group1_peak = group1_peak(1:min_n);
            group2_peak = group2_peak(1:min_n);
            group1_auc = group1_auc(1:min_n);
            group2_auc = group2_auc(1:min_n);

            % 计算偏好指数 (Preference Index)
            pref_peak = (group1_peak - group2_peak) ./ (group1_peak + group2_peak);
            pref_auc = (group1_auc - group2_auc) ./ (group1_auc + group2_auc);

            % 存储结果
            pref_results.(pair_type).peak.values = pref_peak;
            pref_results.(pair_type).auc.values = pref_auc;

            % 计算描述性统计
            pref_results.(pair_type).peak.mean = mean(pref_peak);
            pref_results.(pair_type).peak.std = std(pref_peak);
            pref_results.(pair_type).peak.sem = std(pref_peak) / sqrt(length(pref_peak));
            pref_results.(pair_type).peak.n = length(pref_peak);

            pref_results.(pair_type).auc.mean = mean(pref_auc);
            pref_results.(pair_type).auc.std = std(pref_auc);
            pref_results.(pair_type).auc.sem = std(pref_auc) / sqrt(length(pref_auc));
            pref_results.(pair_type).auc.n = length(pref_auc);

            % 与0进行差异检验 (单样本t检验)
            [~, p_peak] = ttest(pref_peak);
            [~, p_auc] = ttest(pref_auc);

            % 非参数检验 (Wilcoxon符号秩检验)
            p_peak_signrank = signrank(pref_peak);
            p_auc_signrank = signrank(pref_auc);

            % 存储检验结果
            pref_results.(pair_type).peak.p_ttest = p_peak;
            pref_results.(pair_type).peak.p_signrank = p_peak_signrank;
            pref_results.(pair_type).auc.p_ttest = p_auc;
            pref_results.(pair_type).auc.p_signrank = p_auc_signrank;
        else
            warning('没有足够的样本计算 %s 偏好指数', pair_type);
        end
    else
        warning('未找到 %s 和 %s 组', pair_groups{1}, pair_groups{2});
    end
end

% 保存偏好指数结果
save(sprintf('Group_%d_Preference_Results.mat', k), 'pref_results');

% ===== 创建偏好指数结果表格并保存为CSV =====
% 初始化结果表格
pref_table = table();
row_counter = 1;

% 循环所有偏好类型
for pair_idx = 1:size(pref_pairs, 1)
    pair_type = pref_pairs{pair_idx, 2};

    if isfield(pref_results, pair_type)
        % 峰值偏好指数结果
        new_row = table();
        new_row.Group = k;
        new_row.PairType = {pair_type};
        new_row.Measure = {'Peak'};
        new_row.Mean = pref_results.(pair_type).peak.mean;
        new_row.STD = pref_results.(pair_type).peak.std;
        new_row.SEM = pref_results.(pair_type).peak.sem;
        new_row.N = pref_results.(pair_type).peak.n;
        new_row.P_ttest = pref_results.(pair_type).peak.p_ttest;
        new_row.P_signrank = pref_results.(pair_type).peak.p_signrank;

        pref_table = [pref_table; new_row];

        % AUC偏好指数结果
        new_row = table();
        new_row.Group = k;
        new_row.PairType = {pair_type};
        new_row.Measure = {'AUC'};
        new_row.Mean = pref_results.(pair_type).auc.mean;
        new_row.STD = pref_results.(pair_type).auc.std;
        new_row.SEM = pref_results.(pair_type).auc.sem;
        new_row.N = pref_results.(pair_type).auc.n;
        new_row.P_ttest = pref_results.(pair_type).auc.p_ttest;
        new_row.P_signrank = pref_results.(pair_type).auc.p_signrank;

        pref_table = [pref_table; new_row];
    end
end

% 保存为CSV
if ~isempty(pref_table)
    writetable(pref_table, sprintf('Group_%d_Preference_Index_Results.csv', k));
end


% ===== 绘制偏好指数图 =====
if isfield(pref_results, 'gender') || isfield(pref_results, 'urine')
    fig_pref = figure(6);
    set(fig_pref, 'Position', [100, 100, 800, 600], 'Color', 'w');

    % 创建子图布局
    tiledlayout(2, 1, 'TileSpacing', 'compact');

    % 峰值偏好指数图
    nexttile;
    hold on;
    peak_values_all = [];
    group_labels = {};
    positions = [];
    % 绘制0参考线
    yline(0, 'k--', 'LineWidth', 1.5);

    % 绘制每个偏好指数
    colors = lines(2); % 使用不同的颜色
    pair_types = fieldnames(pref_results);
    for i = 1:length(pair_types)
        pt = pair_types{i};
        if isfield(pref_results.(pt), 'peak')
            values = pref_results.(pt).peak.values(:);  % 转为列向量
            peak_values_all = [peak_values_all; values];
            group_labels = [group_labels; repmat({pt}, numel(values), 1)];
            positions = [positions; repmat(i, numel(values), 1)];
        end
    end

    boxplot(peak_values_all, group_labels, 'Colors', 'k', 'Widths', 0.4, 'Symbol', '');

    % 添加散点
    for i = 1:length(pair_types)
        pt = pair_types{i};
        if isfield(pref_results.(pt), 'peak')
            values = pref_results.(pt).peak.values(:);
            jitter = 0.2 * randn(size(values));
            scatter(i + jitter, values, 36, ...
                'MarkerFaceColor', colors(i, :), ...
                'MarkerEdgeColor', colors(i, :), ...
                'MarkerFaceAlpha', 0.5);

            % 添加显著性星号
            if isfield(pref_results.(pt).peak, 'p_ttest') && pref_results.(pt).peak.p_ttest < 0.05
                mean_val = mean(values);
                sem_val = std(values) / sqrt(length(values));
                text(i, mean_val + sem_val + 0.05, '*', ...
                    'HorizontalAlignment', 'center', 'FontSize', 18, 'FontWeight', 'bold');
            end
        end
    end

    title('Peak Preference Index');
    ylabel('Preference Index (Peak)');
    ylim([-1, 1]);
    set(gca, 'XTickLabelRotation', 20);
    box off;
    grid on;

    %% --- 子图2：AUC Index 箱线图 ---
    nexttile;
    hold on;
    yline(0, 'k--', 'LineWidth', 1.2);

    auc_values_all = [];
    group_labels = {};
    positions = [];

    for i = 1:length(pair_types)
        pt = pair_types{i};
        if isfield(pref_results.(pt), 'auc')
            values = pref_results.(pt).auc.values(:);
            auc_values_all = [auc_values_all; values];
            group_labels = [group_labels; repmat({pt}, numel(values), 1)];
            positions = [positions; repmat(i, numel(values), 1)];
        end
    end

    boxplot(auc_values_all, group_labels, 'Colors', 'k', 'Widths', 0.4, 'Symbol', '');

    for i = 1:length(pair_types)
        pt = pair_types{i};
        if isfield(pref_results.(pt), 'auc')
            values = pref_results.(pt).auc.values(:);
            jitter = 0.2 * randn(size(values));
            scatter(i + jitter, values, 36, ...
                'MarkerFaceColor', colors(i, :), ...
                'MarkerEdgeColor', colors(i, :), ...
                'MarkerFaceAlpha', 0.5);

            if isfield(pref_results.(pt).auc, 'p_ttest') && pref_results.(pt).auc.p_ttest < 0.05
                mean_val = mean(values);
                sem_val = std(values) / sqrt(length(values));
                text(i, mean_val + sem_val + 0.05, '*', ...
                    'HorizontalAlignment', 'center', 'FontSize', 18, 'FontWeight', 'bold');
            end
        end
    end

    title('AUC Preference Index');
    ylabel('Preference Index (AUC)');
    ylim([-1, 1]);
    set(gca, 'XTickLabelRotation', 20);
    box off;
    grid on;

    % 保存图像
    saveas(fig_pref, 'Preference_Index_Boxplot.png');

end
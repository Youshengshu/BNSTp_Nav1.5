clear all; clc; close all;
%% ========== 参数 ==========
varNames = {'Filename','Timeoffset','Gender','Group','label','Batch','Number','intruder','postDay','Note'};
varTypes = {'char','single','char','char','char','char','double','char','single','char'};
opts = spreadsheetImportOptions('VariableNames', varNames, 'VariableTypes', varTypes);
DataIndex = readtable('BehaviorAnnotation_fullLength.xlsx', opts);
DataIndex(1,:) = [];
filename = DataIndex.Filename;
unique_behaviorType = {'intruderIn','Agentialsniff','investagation','mount'};
Group = ["control", "shRNA"];
Timewindow{1}=[2,30;30,60]; %for control
Timewindow{2} = [3,8; 20,60];%for shRNA
color = [0 0 0; 1 0 0; 0 0.807 0.819; 1 0.5 0.31];
pretime = 5; postime = 8;
%% ========== 循环处理 ==========
bigTable = table(); % 初始化
for k = 1:length(Group)
    for kk = 1:2 % timewindow
        fileIdx = find(strcmp(DataIndex.intruder, 'female') & ...
            strcmp(DataIndex.Group, Group(k)) & ...
            DataIndex.postDay > Timewindow{k}(kk,1) & ...
            DataIndex.postDay <= Timewindow{k}(kk,2));
        for kkk = 1:length(fileIdx)
            % 确保 DATA_filename.mat 和 filename.txt 文件存在于 MATLAB 路径中
            file=['DATA_', filename{fileIdx(kkk)}, '.mat'];
            if exist(file)
                load(file); % 你要保证这句能正确执行
                disp([num2str(k),'-',Group{k},'/',num2str(kkk),'/',num2str(length(fileIdx)),'/',filename{fileIdx(kkk)}]);
            else 
                continue
            end

            Event = readtable([filename{fileIdx(kkk)}, '.txt']);
            Event(strcmp(Event.Var3, 'other'), :) = []; % 去掉other
            sampleFrame = 30;
            idx = strcmp(DataIndex.Filename, filename{fileIdx(kkk)});
            timeoffset = DataIndex.Timeoffset(idx);
            Event_start = Event.Var1/sampleFrame - timeoffset - 0.5;
            Event_end   = Event.Var2/sampleFrame - timeoffset - 0.5;
            behaviorType = Event.Var3;
            stridx = strfind(behaviorType, 'intruderIn');
            intruderIn_idx = find(~cellfun(@isempty, stridx) == 1);
            intruderIn = Event_start(intruderIn_idx);
            for i = 1:length(unique_behaviorType)
                stridx = strfind(behaviorType, unique_behaviorType{i});
                idx = find(~cellfun(@isempty, stridx) == 1);
                if i > 1
                    idx(Event_start(idx) < intruderIn) = [];
                end
                if isempty(idx), continue; end
                dataRecord = [];
                for ii = 1:length(idx)
                    TimeStart = Event_start(idx(ii));
                    timewindow = round((TimeStart-2)/dt):round((TimeStart+2)/dt);

                    % 确保 timewindow 不超出 DeltaData 的范围
                    timewindow = timewindow(timewindow > 0 & timewindow <= length(DeltaData));
                    if isempty(timewindow), continue; end % 如果timewindow为空，跳过

                    slope = diff(DeltaData(timewindow));
                    [~, slopeidx] = max(slope);

                    % 确保 TimeStart 计算后不会导致后续索引越界
                    temp_TimeStart = TimeStart + slopeidx*dt - 2;

                    baseidx = round((temp_TimeStart-3)/dt):round((temp_TimeStart)/dt);
                    dataidx = round((temp_TimeStart-pretime)/dt):round((temp_TimeStart+postime)/dt);

                    % 再次检查索引范围
                    baseidx = baseidx(baseidx > 0 & baseidx <= length(DeltaData));
                    dataidx = dataidx(dataidx > 0 & dataidx <= length(DeltaData));

                    if (temp_TimeStart-pretime)<0 || max(slope)<0.2 || isempty(baseidx) || isempty(dataidx)
                        sig = nan(1, length(round((temp_TimeStart-pretime)/dt):round((temp_TimeStart+postime)/dt)));
                    else
                        sig = DeltaData(dataidx) - mean(DeltaData(baseidx));
                    end

                    % 确保 sig 的长度一致，否则会导致 dataRecord 维度不匹配
                    if length(sig) == (round((temp_TimeStart+postime)/dt) - round((temp_TimeStart-pretime)/dt) + 1)
                        dataRecord = [dataRecord, sig]; % 使用分号进行垂直连接
                    else
                        % 如果长度不匹配，可能是由于索引越界导致 sig 截断，这里可以根据需要处理
                        % 比如，用 NaN 填充到期望的长度，或者直接跳过
                        % fprintf('Warning: sig length mismatch for %s, behavior %s, event %d\n', filename{fileIdx(kkk)}, unique_behaviorType{i}, ii);
                    end
                end
                dataRecord(any(isnan(dataRecord),2),:) = []; % 删除包含 NaN 的行
                if isempty(dataRecord), continue; end

                % 确保 tspan 的长度与 dataRecord 的列数匹配
                tspan_expected_len = round((postime+pretime)/dt) + 1; % 理论上的长度
                if size(dataRecord,2) < tspan_expected_len
                    % 如果实际数据长度不够，调整 tspan 以匹配实际数据列数
                    tspan = linspace(-pretime, (size(dataRecord,1)-1)*dt - pretime, size(dataRecord,1));
                else
                    tspan = linspace(-pretime, postime, size(dataRecord,1));
                end


                peak_values = max(dataRecord, [], 1);
                peak_values=peak_values';
                auc_values = trapz(tspan, dataRecord, 1);
                auc_values=auc_values';
                group_label = repmat(string(Group(k)), length(peak_values),1);
                timewindow_label = repmat(kk, length(peak_values),1);
                behavior_label = repmat(unique_behaviorType(i), length(peak_values),1);
                T = table(peak_values, auc_values, group_label, timewindow_label, behavior_label);
                bigTable = [bigTable; T];
            end
        end
    end
end
%% ========== 循环外统一画图和统计检验 ==========
figure(999); clf

% 定义你想要的组别顺序
desired_order_labels = {'control\_pre', 'control\_post', 'shRNA\_pre', 'shRNA\_post'};
g_categories = {'control_pre', 'control_post', 'shRNA_pre', 'shRNA_post'}; % 用于 categorical 的实际类别字符串

% === 在这里定义 char_to_add ===
char_to_add = {'', ' *'}; 

for i = 1:length(unique_behaviorType)
    % ========== 组装四组索引 ==========
    idx1 = strcmp(bigTable.behavior_label, unique_behaviorType{i}) & ...
        bigTable.timewindow_label == 1 & strcmp(bigTable.group_label, 'control');
    idx2 = strcmp(bigTable.behavior_label, unique_behaviorType{i}) & ...
        bigTable.timewindow_label == 2 & strcmp(bigTable.group_label, 'control');
    idx3 = strcmp(bigTable.behavior_label, unique_behaviorType{i}) & ...
        bigTable.timewindow_label == 1 & strcmp(bigTable.group_label, 'shRNA');
    idx4 = strcmp(bigTable.behavior_label, unique_behaviorType{i}) & ...
        bigTable.timewindow_label == 2 & strcmp(bigTable.group_label, 'shRNA');

    % ========== 峰值 - 绘图 ==========
    subplot(length(unique_behaviorType), 2, 2*(i-1)+1)
    hold on
    data_peak = [bigTable.peak_values(idx1);
                 bigTable.peak_values(idx2);
                 bigTable.peak_values(idx3);
                 bigTable.peak_values(idx4)];

    g_cell_peak = [repmat({'control_pre'}, sum(idx1),1);
                   repmat({'control_post'}, sum(idx2),1);
                   repmat({'shRNA_pre'}, sum(idx3),1);
                   repmat({'shRNA_post'}, sum(idx4),1)];
    g_peak = categorical(g_cell_peak, g_categories);

    violinplot(data_peak, g_peak);
    box off
    ax_peak = gca;
    ax_peak.XTickLabel = desired_order_labels;
    ylabel('Peak ΔF/F')

    % ========== AUC - 绘图 ==========
    subplot(length(unique_behaviorType), 2, 2*(i-1)+2)
    hold on
    data_auc = [bigTable.auc_values(idx1);
                bigTable.auc_values(idx2);
                bigTable.auc_values(idx3);
                bigTable.auc_values(idx4)];

    g_cell_auc = [repmat({'control_pre'}, sum(idx1),1);
                  repmat({'control_post'}, sum(idx2),1);
                  repmat({'shRNA_pre'}, sum(idx3),1);
                  repmat({'shRNA_post'}, sum(idx4),1)];
    g_auc = categorical(g_cell_auc, g_categories);

    violinplot(data_auc, g_auc);
    box off
    ax_auc = gca;
    ax_auc.XTickLabel = desired_order_labels;
    ylabel('AUC ΔF/F·s')

    % ========== 统计检验 (仅针对 Agentialsniff 和 investagation) ==========
    if strcmp(unique_behaviorType{i}, 'Agentialsniff') || strcmp(unique_behaviorType{i}, 'investagation')
        fprintf('\n--- Statistical Analysis for %s ---\n', unique_behaviorType{i});

        % --- Peak Values ---
        fprintf('  --- Peak ΔF/F ---\n');
        [p_peak, ~, stats_peak] = kruskalwallis(data_peak, g_peak, 'off'); % 'off' suppresses default output
        fprintf('  Kruskal-Wallis test (Overall Peak): p = %.4f\n', p_peak);

        if p_peak < 0.05
            fprintf('  Significant overall difference found. Performing post-hoc tests...\n');
            % 获取组名，与 g_categories 保持一致
            group_names = g_categories;
            
            p_values_peak = [];
            comparison_pairs_peak = {};
            
            % 进行所有可能的两两比较 (Wilcoxon Rank Sum Test)
            comp_idx = 1;
            for j = 1:length(group_names)
                for jj = j+1:length(group_names)
                    group1_name = group_names{j};
                    group2_name = group_names{jj};
                    
                    data1 = data_peak(strcmp(string(g_peak), group1_name));
                    data2 = data_peak(strcmp(string(g_peak), group2_name));
                    
                    if ~isempty(data1) && ~isempty(data2)
                        p_val = ranksum(data1, data2); % Wilcoxon Rank Sum Test (Mann-Whitney U)
                        p_values_peak(comp_idx) = p_val;
                        comparison_pairs_peak{comp_idx} = sprintf('%s vs %s', strrep(group1_name, '_', '\_'), strrep(group2_name, '_', '\_')); % For display
                        comp_idx = comp_idx + 1;
                    end
                end
            end
            
            % Using bonf_holm for correction
            [p_peak_corrected, h_peak_corrected] = bonf_holm(p_values_peak, 0.05);

            fprintf('  Post-hoc comparisons (Holm-Bonferroni corrected):\n');
            for k_comp = 1:length(p_peak_corrected)
                fprintf('    %s: p = %.4f%s\n', comparison_pairs_peak{k_comp}, p_peak_corrected(k_comp), ...
                    char_to_add{h_peak_corrected(k_comp) + 1}); 
            end
        else
            fprintf('  No significant overall difference for Peak ΔF/F.\n');
        end

        % --- AUC Values ---
        fprintf('  --- AUC ΔF/F·s ---\n');
        [p_auc_kw, ~, stats_auc_kw] = kruskalwallis(data_auc, g_auc, 'off');
        fprintf('  Kruskal-Wallis test (Overall AUC): p = %.4f\n', p_auc_kw);

        if p_auc_kw < 0.05
            fprintf('  Significant overall difference found. Performing post-hoc tests...\n');
            p_values_auc = [];
            comparison_pairs_auc = {};
            
            comp_idx = 1;
            for j = 1:length(group_names)
                for jj = j+1:length(group_names)
                    group1_name = group_names{j};
                    group2_name = group_names{jj};
                    
                    data1 = data_auc(strcmp(string(g_auc), group1_name));
                    data2 = data_auc(strcmp(string(g_auc), group2_name));

                    if ~isempty(data1) && ~isempty(data2)
                        p_val = ranksum(data1, data2);
                        p_values_auc(comp_idx) = p_val;
                        comparison_pairs_auc{comp_idx} = sprintf('%s vs %s', strrep(group1_name, '_', '\_'), strrep(group2_name, '_', '\_'));
                        comp_idx = comp_idx + 1;
                    end
                end
            end
            
            % Using bonf_holm for correction
            [p_auc_corrected, h_auc_corrected] = bonf_holm(p_values_auc, 0.05);

            fprintf('  Post-hoc comparisons (Holm-Bonferroni corrected):\n');
            for k_comp = 1:length(p_auc_corrected)
                fprintf('    %s: p = %.4f%s\n', comparison_pairs_auc{k_comp}, p_auc_corrected(k_comp), ...
                    char_to_add{h_auc_corrected(k_comp) + 1});
            end
        else
            fprintf('  No significant overall difference for AUC ΔF/F·s.\n');
        end
    end
    
    % 设置标题，包含统计结果（仅当进行了统计检验时）
    if strcmp(unique_behaviorType{i}, 'Agentialsniff') || strcmp(unique_behaviorType{i}, 'investagation')
        subplot(length(unique_behaviorType), 2, 2*(i-1)+1); % Peak
        title_text_peak = sprintf('Peak - %s (p=%.4f)', unique_behaviorType{i}, p_peak);
        title(title_text_peak, 'Interpreter', 'none'); % 确保标题中的下划线不被解释

        subplot(length(unique_behaviorType), 2, 2*(i-1)+2); % AUC
        title_text_auc = sprintf('AUC - %s (p=%.4f)', unique_behaviorType{i}, p_auc_kw);
        title(title_text_auc, 'Interpreter', 'none'); % 确保标题中的下划线不被解释
    else
        subplot(length(unique_behaviorType), 2, 2*(i-1)+1); % Peak
        title(['Peak - ' unique_behaviorType{i}], 'Interpreter', 'none');
        subplot(length(unique_behaviorType), 2, 2*(i-1)+2); % AUC
        title(['AUC - ' unique_behaviorType{i}], 'Interpreter', 'none');
    end

end
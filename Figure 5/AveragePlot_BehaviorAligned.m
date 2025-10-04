clear all;clc
close all;

varNames={'Filename','Timeoffset','Gender','Group','label','Batch','Number','intruder','postDay','Note'};
varTypes = {'char','single','char','char','char','char','double','char','single','char'} ;
opts = spreadsheetImportOptions('VariableNames',varNames, 'VariableTypes',varTypes); %为了解决readtable 表头丢失的问题
DataIndex=readtable('BehaviorAnnotation_fullLength.xlsx',opts);
DataIndex(1,:)=[];
filename=DataIndex.Filename;

color=[ 0     0    0;%black
    1     0    0;%red
    0    0.807     0.819;%gray
    1    0.5       0.31];%orange
Gender='male';
intruder='female';
unique_behaviorType={'intruderIn','Agentialsniff','investagation','mount'};
% unique_behaviorType={'intruderIn','Agentialsniff','investagation','climbing'};
Group=["control","shRNA"];

Timewindow=[2,14;20,60];
n=[0,2]
Event_duration_total={};
Event_type_total={};

for k=1:length(Group)
    Delta580_Record={};
    for kk=1:length(Timewindow)
        fileIdx=find(strcmp(DataIndex.intruder,intruder)&strcmp(DataIndex.Group,Group(k))...
            &DataIndex.postDay>Timewindow(kk,1)&DataIndex.postDay<=Timewindow(kk,2));
        iset=0;

        Event_duration_Record=[];
        Event_type_Record=[];

        for kkk=1:length(fileIdx)

            Event_duration=[];
            Event_type=[];
            %% loading data
            file=['DATA_', filename{fileIdx(kkk)}, '.mat'];
            if exist(file)
                load(file); % 你要保证这句能正确执行
                disp([num2str(k),'-',Group{k},'/',num2str(kkk),'/',num2str(length(fileIdx)),'/',filename{fileIdx(kkk)}]);
            else 
                continue
            end
          
            Event=readtable([cell2mat(filename(fileIdx(kkk))),'.txt']);
            Event(find(strcmp(Event.Var3,'other')),:)=[];%去掉other
            sampleFrame=30; %视频采样率为30Hz

            idx=strcmp(DataIndex.Filename,cell2mat(filename(fileIdx(kkk))));
            timeoffset=DataIndex.Timeoffset(idx);
            Event_start=Event.Var1/sampleFrame-timeoffset-0.5;%视频采样率为30Hz,且钙信号delay500ms
            Event_end=Event.Var2/sampleFrame-timeoffset-0.5;%视频采样率为30Hz,且钙信号delay500ms
            Event_duration= Event_end-Event_start;
            behaviorType=Event.Var3;

            Event_duration_Record=[Event_duration;Event_duration_Record];
            Event_type_Record=[behaviorType;Event_type_Record];


            %% segmentation by behaviorType
            pretime=5;
            postime=8;
            dataidx=[];
            stridx=strfind(behaviorType,'intruderIn');
            intruderIn_idx=find( ~cellfun(@isempty, stridx)==1);
            intruderIn=Event_start(intruderIn_idx);
            for i=1:length(unique_behaviorType)
                stridx=[];
                stridx=strfind(behaviorType,unique_behaviorType(i));
                idx=find( ~cellfun(@isempty, stridx)==1);
                if i>1
                    idx(find(Event_start(idx)<intruderIn))=[]; %去掉intruderIn之前的event
                end
                if ~isempty(idx)

                    for ii=1:length(idx)
                        TimeStart(ii)=Event_start(idx(ii));
                        timewindow=round((TimeStart(ii)-2)/dt):round((TimeStart(ii)+2)/dt);%看这个时间窗内是否有与行为偶联的信号变化
                        slope=diff(DeltaData(timewindow));
                        [~,slopeidx]=max(slope);
                        TimeStart(ii)=TimeStart(ii)+slopeidx*dt-2;
                        baseidx=round((TimeStart(ii)-3)/dt):round((TimeStart(ii))/dt);
                        dataidx=round((TimeStart(ii)-pretime)/dt):round((TimeStart(ii)+postime)/dt);
                        if (TimeStart(ii)-pretime)<0|max(slope)<0.2
                            Delta580_Record{kk}{kkk}{i}(ii,:)=nan(length(dataidx),1);
                        else
                            Delta580_Record{kk}{kkk}{i}(ii,:)=DeltaData(dataidx)-mean(DeltaData(baseidx));

                            tspan=linspace(-pretime,postime,size(DeltaData(dataidx),1));
                        end
                    end

                    %% plot behavior aligned signal in each mice
                    figure(i)
                    signal=mean(Delta580_Record{kk}{kkk}{i},1);
                    sem=std(Delta580_Record{kk}{kkk}{i},0,1)./sqrt(size(Delta580_Record{kk}{kkk}{i},1));

                    tiledlayout(3,1)
                    nexttile
                    plot(tspan,Delta580_Record{kk}{kkk}{i})
                    nexttile
                    shadedErrorBar(tspan,signal,sem,'r',0.2);
                    nexttile
                    clims = [1 20];
                    imagesc(Delta580_Record{kk}{kkk}{i},clims)
                    colorbar
                end
            end
            %     pause
        end
        Event_duration_total{k}{kk}=Event_duration_Record;
        Event_type_total{k}{kk}=Event_type_Record;

        %% plot behavior aligned average signal
        figure(k*100)
        for i=1:length(unique_behaviorType)
            iset=iset+1;
            dataRecord=[];
            plt_num=iset+4*(kk-1);
            H(kk)=subplot(2,4,plt_num);
            for kkk=1:length(fileIdx)
                if i>size(Delta580_Record{kk}{kkk},2)
                    dataRecord=dataRecord;
                else
                    data=Delta580_Record{kk}{kkk}{i};
                    dataRecord=[dataRecord;data];
                end
            end
            dataRecord(any(isnan(dataRecord), 2), :) = [];

            if ~isempty(dataRecord)
                %% plot average data
                % dataRecord(all(isnan(dataRecord),2),:)=[];%去掉全为nan的行
                % % plot(tspan,dataRcord)
                % 
                % %dataRcord=(dataRcord-mean(dataRcord,2))./std(dataRcord,0,2); %Z score = (x-mean)/std, x = ΔF/F.
                % sem=std(dataRecord,0,1)./sqrt(size(dataRecord,1));
                % shadedErrorBar(tspan,mean(dataRecord,1),sem,'r',0.2);
                % if plt_num==1|plt_num==5
                %     ylim([-10 40])
                % else
                %     ylim([-4 10])
                % end
                % ylabel('Delta F/F')
                % box off
                % xlabel('Time (Seconds)')
                % xlim([-2,2])
                % title(strcat(unique_behaviorType(i)),'Interpreter', 'none')
                % % %
                %% plot each trial heatmap
                clims = [1 20;-5 5; -5 5; -5 5;
                    1 20;-5 5; -5 5; -5 5];
                dataRecord_mean=mean(dataRecord,2);

                dataRecord=[dataRecord_mean,dataRecord];
                dataRecord=sortrows(dataRecord, 1, 'descend');
                dataRecord(:,1)=[];

                % --- 优化配色部分开始 ---

                % 获取当前绘图的句柄，如果没有当前图，imagesc 会创建一个新的
                h_fig = gcf;
                h_ax = gca;

                % 创建一个时间向量，用于 X 轴。
                % linspace(-pretime, postime, size(dataRecord, 2)) 会生成
                % size(dataRecord, 2) 个均匀分布的点，从 -pretime 到 postime。
                time_vector = linspace(-pretime, postime, size(dataRecord, 2));

                % 使用 imagesc 绘制热图，同时指定 X 轴和 Y 轴的数据范围
                % 1:size(dataRecord, 1) 是 Y 轴的默认行索引，或者你可以根据需要自定义 Y 轴
                imagesc(time_vector, 1:size(dataRecord, 1), dataRecord, clims(plt_num,:));
                colorbar;

                % 获取当前子图的 clims 范围
                current_clim_min = clims(plt_num, 1);
                current_clim_max = clims(plt_num, 2);

                % 计算 0 值在归一化颜色范围 [0, 1] 中的位置
                if current_clim_min < 0 && current_clim_max > 0
                    zero_position = (0 - current_clim_min) / (current_clim_max - current_clim_min);
                else
                    zero_position = NaN;
                end

                % 定义颜色映射的关键点和对应的 RGB 颜色
                if ~isnan(zero_position)
                    % clims 跨越 0 的情况：蓝 -> 白 -> 红
                    color_positions = [0, zero_position, 1];
                    rgb_colors = [
                        0.15, 0.25, 0.5; % 深蓝色 (类似参考图的蓝色)
                        1,    1,    1;   % 白色
                        1,    0,    0    % 红色
                        ];
                else
                    % clims 不跨越 0 的情况：例如只有正值或只有负值
                    if current_clim_min >= 0 % 只有正值或 0
                        color_positions = [0, 1];
                        rgb_colors = [
                            1,    1,    1;   % 白色 (作为起始)
                            1,    0,    0    % 红色
                            ];
                    else % 只有负值
                        color_positions = [0, 1];
                        rgb_colors = [
                            0.15, 0.25, 0.5; % 深蓝色
                            1,    1,    1    % 白色 (作为结束)
                            ];
                    end
                end

                % 定义颜色映射的步数
                num_colors = 256;

                % 使用 interp1 进行插值，创建平滑的自定义颜色映射
                custom_colormap = interp1(color_positions, rgb_colors, linspace(0, 1, num_colors));

                % 确保所有颜色值都在 [0, 1] 范围内
                custom_colormap = max(0, min(1, custom_colormap));

                % 应用自定义颜色映射到当前坐标轴
                colormap(h_ax, custom_colormap);

                % --- 优化配色和时间轴部分结束 ---

                ylabel('Trial Num');
                box off;
                xlabel('Time (Seconds)'); % X轴标签保持不变
                title(strcat(unique_behaviorType(i)),'Interpreter', 'none');
               

            else
                continue
            end
        end

    end
    %     pause
end


%% plot signal vs trial num
for i = 2 %:length(unique_behaviorType)
    dataRecord = {};
    figure(50), clf;
    set(gcf, 'Position', [100, 100, 1000, 700], 'Color', 'w'); % 增大图形尺寸

    % 收集数据并过滤不足9个trace的cell
    validData = {};
    for kkk = 1:length(fileIdx)
        if i > size(Delta580_Record{kk}{kkk}, 2)
            continue;
        else
            data = Delta580_Record{kk}{kkk}{i};
            if size(data, 1) >= 9
                validData{end+1} = data(1:9, :);
            end
        end
    end

    if isempty(validData)
        warning('没有足够的有效数据（至少9个trace）用于行为类型 %d', i);
        continue;
    end

    % 计算峰值
    num_positions = 9;
    num_cells = length(validData);
    peak_values = zeros(num_positions, num_cells);

    for cell_idx = 1:num_cells
        data = validData{cell_idx};
        for trace_idx = 1:num_positions
            trace_data = data(trace_idx, :);
            peak_values(trace_idx, cell_idx) = max(trace_data);
        end
    end

    mean_peaks = mean(peak_values, 2);
    sem_peaks = std(peak_values, 0, 2) / sqrt(num_cells);

    % ===== 优化配色方案 =====
    % 创建专业配色方案
    bg_color = [0.98, 0.98, 0.98]; % 浅灰背景
    grid_color = [0.9, 0.9, 0.9];  % 网格线颜色

    % 个体数据颜色方案（使用感知均匀的颜色映射）
    if num_cells <= 8
        % 对于少量单元，使用高区分度颜色
        cell_colors = [
            0.00, 0.45, 0.74;  % 蓝色
            0.85, 0.33, 0.10;  % 橙色
            0.93, 0.69, 0.13;  % 黄色
            0.49, 0.18, 0.56;  % 紫色
            0.47, 0.67, 0.19;  % 绿色
            0.30, 0.75, 0.93;  % 青色
            0.64, 0.08, 0.18;  % 红色
            0.50, 0.50, 0.50   % 灰色
            ];
    else
        % 对于多个单元，使用渐变色
        cell_colors = turbo(num_cells); % 使用turbo颜色映射
    end

    % 平均值颜色
    mean_color = [0, 0, 0]; % 黑色
    sem_color = [0.3, 0.3, 0.3]; % 深灰色

    % ===== 绘制合并图 =====
    axes('Position', [0.1, 0.1, 0.85, 0.85]); % 自定义位置
    set(gca, 'Color', bg_color, 'GridColor', grid_color, 'FontSize', 8);
    hold on;
    grid on;

    % 绘制所有数据点和连接线
    for cell_idx = 1:num_cells
        % 轻微抖动避免点重叠
        jitter = 0.03 * randn(1, num_positions);

        % 获取当前颜色
        if size(cell_colors, 1) >= cell_idx
            color = cell_colors(cell_idx, :);
        else
            color = [0.9, 0.9, 0.9]; % 默认灰色
        end

        % 绘制连接线（半透明）
        plot((1:num_positions) + jitter, peak_values(:, cell_idx), ...
            'Color', [color, 0.25], 'LineWidth', 1.2, ...
            'Marker', 'none');

        % 绘制数据点
        scatter((1:num_positions) + jitter, peak_values(:, cell_idx), ...
            55, ... % 点大小
            'MarkerFaceColor', color, ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceAlpha', 0.7, ...
            'MarkerEdgeAlpha', 0.8);
    end

    % 绘制平均峰值曲线（加粗）
    plot(1:num_positions, mean_peaks, ...
        'Color', mean_color, ...
        'LineWidth', 1, ...
        'Marker', 'o', ...
        'MarkerSize', 10, ...
        'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', mean_color);

    % 添加误差条
    errorbar(1:num_positions, mean_peaks, sem_peaks, ...
        'Color', sem_color, ...
        'LineWidth', 1, ...
        'CapSize', 15, ...
        'LineStyle', 'none');

    % ===== 美化图形 =====
    % 设置坐标轴
    xlabel('Trace 位置 (1-9)', 'FontSize', 8, 'FontWeight', 'bold');
    ylabel('峰值 (\Delta F/F)', 'FontSize', 8, 'FontWeight', 'bold');
    title(sprintf('前9个Trace的峰值分析 | 行为类型 %d', i), ...
        'FontSize', 8, 'FontWeight', 'bold');

    xlim([0.5, 9.5]);
    xticks(1:9);
    y_min = min(peak_values(:)) - 0.1 * range(peak_values(:));
    y_max = max(peak_values(:)) + 0.1 * range(peak_values(:));
    ylim([y_min, y_max]);

    box off

end

%% cdf plot
time=["pre","post"];

for kk=1:length(Timewindow)
    for k=1:length(Group)


        Event_dura=Event_duration_total{k}{kk};
        Event_type=Event_type_total{k}{kk};% area数值过大故求log2

        % stridx=strfind(Event_type,'Agentialsniff');
        % idx=find( ~cellfun(@isempty, stridx)==1);
        % Event_dura=Event_dura(idx);
        %% Define bin edges explicitly for uniform width from 0 to 20 with 20 bins
        figure(3)
        subplot(2,1,kk),hold on
        bin_edges = linspace(0, 30, 31); % 21 edges for 20 bins
        histogram(Event_dura, bin_edges, 'Normalization', 'count'); % 'count' is default, but good to be explicit

        % xlim([0 20])
        ylim([0 110])
        title(strcat(time(kk),"--",intruder))
        %% cdf fit
        % figure(4)
        % subplot(2,1,kk),hold on
        % [y,x]=ksdensity(Event_dura,linspace(0,20,200),'Support','positive','Bandwidth',0.6);
        % plot(x,y);hold on
        %
        % title(strcat(time(kk),"--",intruder))
        %% cumulation curve
        figure(5)
        subplot(2,1,kk),hold on

        h1 = cdfplot(Event_dura);
        [f,x] = ecdf(Event_dura);
        plot(x,f);hold on
        box off;grid off
        xlim([0,14])
        title(strcat(time(kk),"--",intruder))
        % pause
    end

end

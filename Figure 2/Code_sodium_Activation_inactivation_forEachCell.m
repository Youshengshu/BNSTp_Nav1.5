clear all;close all;clc;

% --- 文件及通道信息设置 ---
Fidx{1}=dir('20*_activation*.abf');   % 激活文件
Fidx{2}=dir('20*_inactivation*.abf'); % 失活文件

VCOMD{1}=-90:5:40;     % 激活曲线电压
VCOMD{2}=-120:5:-45;   % 失活曲线电压

tstart=[0.053,0.559];  % 峰值检测起始时间（s）
tend  =[0.055,0.561];  % 峰值检测结束时间（s）

% liquidJunction=6;      % 液接电位修正（mV, bath - pipette）
liquidJunction=0;      

VCOMD{1}=VCOMD{1}-liquidJunction;  % activation
VCOMD{2}=VCOMD{2}-liquidJunction;  % inactivation
Erevese=64;            % 反转电位（如需用到）

% --- 数据存储及绘图颜色设置 ---
IRecord={}; GmaxRecord={}; tauRecord={}; waveformRecord={};
mycolors={[1,0.38,0],[0.5,0.54,0.53]}; % 浅橙/深灰（避免与内置 colormap 冲突）

% 新增：收集每个条件下每个细胞的 V1/2 和 k（n）
ThetaAll = cell(1,2);     % V1/2（mV）
kAll     = cell(1,2);     % 斜率因子（n）

% --- 主循环：遍历激活和失活 ---
for kk=1:length(Fidx) % kk=1 激活, kk=2 失活
    if isempty(Fidx{kk})
        warning('Condition kk=%d: 未找到匹配文件。', kk);
        ThetaAll{kk} = []; kAll{kk} = [];
        continue;
    end

    % 当前条件下各文件（细胞）的参数容器
    file_theta = nan(length(Fidx{kk}), 1); % V1/2
    file_n     = nan(length(Fidx{kk}), 1); % k（脚本中名为 n）

    % 存放 I/Imax（用于平均）
    I_Imax_all_files = [];

    % 图窗：单细胞拟合曲线与数据
    figure(kk+2); clf; hold on;
    ylabel('I/I_{max}')
    xlabel('Voltage (mV)')
    title(sprintf('Condition kk = %d: Individual I/I_{max} Fits', kk));
    box off;

    for k=1:length(Fidx{kk})
        filename=Fidx{kk}(k).name;

        % 读取 ABF
        [data,si,~]=abfload(filename,'start',0,'stop','e','channels',{'IN 0C'});
        data=squeeze(data);
        [stim,~,~]=abfload(filename,'start',0,'stop','e','channels',{'IN 1'});
        stim=squeeze(stim);

        dt=si*1E-6;
        tspan=linspace(0,size(data,1)*dt,size(data,1));

        disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename]);

        currpeakvalue=zeros(size(data,2),1);
        peakidx = nan(size(data,2),1);

        % 峰值与基线
        for n=1:size(data,2)
            win = (tspan>tstart(kk) & tspan<tend(kk));
            [~,relIdx] = min(data(win,n));
            idx0 = find(win,1,'first');
            peakidx(n) = idx0 + relIdx - 1;
            basecurrent=mean(data(tspan<tstart(kk) & tspan>tstart(kk)-0.001,n));
            currpeakvalue(n,1)=data(peakidx(n),n)-basecurrent;
        end

        % 归一化 I/Imax（电流为负时用 min 归一）
        I_Imax_current_file = currpeakvalue / min(currpeakvalue);
        I_Imax_all_files(:,k) = I_Imax_current_file;

        % ----------- 定义/拟合 Boltzmann -----------
        fit_data_y = I_Imax_current_file;

        switch kk
            case 1  % 激活：下凹上升
                fstr_fit = 'B + (A - B) / (1 + exp(-(x - theta)/n))';
                fo_fit = fitoptions('Method','NonlinearLeastSquares', ...
                    'Lower',[0.0, 0,   -60, 1], ...
                    'Upper',[1.0, 0.2,  20, 10], ...
                    'StartPoint',[0.9, 0.05, -30, 3]);
                xx_fit = linspace(min(VCOMD{kk}), max(VCOMD{kk}), 100);

            case 2  % 失活：上凸下降
                fstr_fit = 'B + (A - B) / (1 + exp((x - theta)/n))';
                fo_fit = fitoptions('Method','NonlinearLeastSquares', ...
                    'Lower',[0.1, 0,   -100, 0.1], ...
                    'Upper',[1.0, 0.1,  -30, 12], ...
                    'StartPoint',[1, 0.01, -85, 5]);
                xx_fit = linspace(min(VCOMD{kk}), max(VCOMD{kk}), 100);
        end

        ft_fit = fittype(fstr_fit,'independent','x',...
            'coefficients',{'A','B','theta','n'},'options',fo_fit);

        [Model_current_file, ~] = fit(VCOMD{kk}(:), fit_data_y, ft_fit);

        % 保存当前文件的参数：V1/2 与 k（n）
        file_theta(k) = Model_current_file.theta;
        file_n(k)     = Model_current_file.n;

        % 绘制单细胞拟合与点
        yy_fit = feval(Model_current_file, xx_fit);
        figure(kk+2);
        plot(xx_fit, yy_fit, 'Color', mycolors{kk}, 'LineWidth', 0.8, 'HandleVisibility','off');
        plot(VCOMD{kk}, fit_data_y, 'o', 'Color', mycolors{kk}, 'MarkerSize', 4, 'HandleVisibility','off');
        % pause
    end

    % 保存到总容器（用于最终柱状图）
    ThetaAll{kk} = file_theta(:);
    kAll{kk}     = file_n(:);

    % --- 在命令行输出均值 ± SEM ---
    Mean_theta = mean(file_theta,'omitnan');
    Sem_theta  = std(file_theta,'omitnan') / sqrt(sum(~isnan(file_theta)));
    Mean_n     = mean(file_n,'omitnan');
    Sem_n      = std(file_n,'omitnan') / sqrt(sum(~isnan(file_n)));

    fprintf('--- Condition kk = %d (I/Imax Fit) ---\n', kk);
    fprintf('Average V1/2 (theta): %.2f +/- %.2f mV\n', Mean_theta, Sem_theta);
    fprintf('Average slope factor (k=n): %.2f +/- %.2f\n', Mean_n, Sem_n);
    fprintf('--------------------------------------\n');

    % --- 平均 I/Imax（点+误差）与基于均值参数的示意曲线 ---
    Mean_data = mean(I_Imax_all_files, 2, 'omitnan');
    Sem_data  = std(I_Imax_all_files, 0, 2, 'omitnan') ./ sqrt(size(I_Imax_all_files, 2));

    errorbar(VCOMD{kk}(:), Mean_data, Sem_data, 's', ...
        'MarkerEdgeColor','k','MarkerFaceColor',mycolors{kk}, 'DisplayName','Avg I/I_{max}');

    if kk==1
        A_avg_plot=1; B_avg_plot=0;
        yy_avg_fit = B_avg_plot + (A_avg_plot - B_avg_plot) ./ (1 + exp(-(xx_fit - Mean_theta) ./ Mean_n));
    else
        A_avg_plot=1; B_avg_plot=0;
        yy_avg_fit = B_avg_plot + (A_avg_plot - B_avg_plot) ./ (1 + exp((xx_fit - Mean_theta) ./ Mean_n));
    end
    plot(xx_fit, yy_avg_fit, 'k--', 'LineWidth', 2, 'DisplayName','Avg Fit (Avg Params)');

    title(sprintf('Condition kk = %d: Avg V_{1/2}=%.2f \\pm %.2f mV, Avg k=%.2f \\pm %.2f', ...
        kk, Mean_theta, Sem_theta, Mean_n, Sem_n));
    legend('show','Location','best');
    xlim([min(VCOMD{kk})-5 max(VCOMD{kk})+5]);
    ylim([-0.1 1.1]);
end % for kk

%% ========= 新增：最终柱状图（V1/2 与 k） =========
condLabels = {'Activation','Inactivation'};

% ---- V1/2 柱状图 ----
MeanTheta = cellfun(@(v) mean(v,'omitnan'), ThetaAll);
SemTheta  = cellfun(@(v) std(v,'omitnan')/sqrt(max(1,numel(v))), ThetaAll);

figure(20); clf; hold on; box off;
for kk=1:2
    bar(kk, MeanTheta(kk), 0.6, 'FaceColor', mycolors{kk});
end
errorbar(1:2, MeanTheta, SemTheta, 'k.', 'LineWidth', 1.5, 'CapSize', 14);
% 叠加每个细胞散点
for kk=1:2
    v = ThetaAll{kk};
    if isempty(v), continue; end
    jitter = 0.06*randn(size(v));
    scatter(kk+jitter, v, 40, 'MarkerFaceColor', mycolors{kk}, ...
        'MarkerEdgeColor','k','MarkerFaceAlpha',0.45);
end
set(gca,'XTick',1:2,'XTickLabel',condLabels);
ylabel('V_{1/2} (mV)');
title('V_{1/2} by condition (mean \pm SEM)');
set(gca,'YDir','reverse');   % ← 这行让 V1/2 纵向上下颠倒显示（更负在上）

% ---- k（斜率因子）柱状图 ----
Meank = cellfun(@(v) mean(v,'omitnan'), kAll);
Semk  = cellfun(@(v) std(v,'omitnan')/sqrt(max(1,numel(v))), kAll);

figure(21); clf; hold on; box off;
for kk=1:2
    bar(kk, Meank(kk), 0.6, 'FaceColor', mycolors{kk});
end
errorbar(1:2, Meank, Semk, 'k.', 'LineWidth', 1.5, 'CapSize', 14);
for kk=1:2
    v = kAll{kk};
    if isempty(v), continue; end
    jitter = 0.06*randn(size(v));
    scatter(kk+jitter, v, 40, 'MarkerFaceColor', mycolors{kk}, ...
        'MarkerEdgeColor','k','MarkerFaceAlpha',0.45);
end
set(gca,'XTick',1:2,'XTickLabel',condLabels);
ylabel('Slope factor k (=n)');
title('Slope factor k by condition (mean \pm SEM)');

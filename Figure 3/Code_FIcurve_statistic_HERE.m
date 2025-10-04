close all;
clear all;clc
dbstop if error
% dbstop at 45 in AP_Statistic

Fidx{1}=dir('DATA_FIcurve*control*.mat');
Fidx{2}=dir('DATA_FIcurve*_shRNA.mat');

GroupName={'WT','shRNA'};
WantState=1;%1/2：分析with/without holding状态下的数据
Num=6;%选择大部分细胞都会达到的一个AP Num

%Binwidth=10;
Binwidth=10;
BinL=-20:Binwidth:100-Binwidth;
BinR=BinL+Binwidth;
BinsFIcurveS=[BinL',BinR'];

Binwidth=20;
BinL=100:Binwidth:300-Binwidth;
BinR=BinL+Binwidth;
BinsFIcurveM=[BinL',BinR'];

%Binwidth=100;
Binwidth=50;
BinL=300:Binwidth:450-Binwidth;
BinR=BinL+Binwidth;
BinsFIcurveL=[BinL',BinR'];

BinsFIcurve{1}=[BinsFIcurveS;BinsFIcurveM;BinsFIcurveL];
BinsFIcurve{2}=[BinsFIcurveS;BinsFIcurveM;BinsFIcurveL];
%%
colormap = [
    0.75,0.75,0.75;   % 对照组：灰色
    0.3, 0.6, 1.0    % 实验组：蓝色
];

%浅橙色[1,0.87,0.68];橙色[1,0.38,0];浅灰色[0.75,0.75,0.75];深灰色[0.5,0.54,0.53

for kk=1:length(Fidx)
    for k=1:length(Fidx{kk})
        
%         for WantState=1:2
            filename=Fidx{kk}(k).name;
            load(filename);
            dt=tspanV(2)-tspanV(1);
            
            FilenameRecord{kk}{k,1}=filename;
            FilenameRecord_row{kk}{1,k}=filename;
            
            stateIdx{1}=find(round(Vrest)<=-64);%筛选Vrest<-60mV的trial
            stateIdx{2}=find(round(Vrest)>-58);%筛选without holding的trial
            %% fitting ReLU
            Stimidx=stateIdx{WantState};
            uniqueStim=unique(StimAmp(Stimidx));
            if ~isempty(uniqueStim)
                StimAmp_act=zeros(size(Stimidx))';
                spkFreq_act=zeros(size(Stimidx))';
                for i=1:length(uniqueStim)
                    idx=find(StimAmp==uniqueStim(i));
                    StimAmp_act(i)=mean(StimAmp(intersect(idx,Stimidx)));
                    spkFreq_act(i)=round(mean(spkFreq(intersect(idx,Stimidx))));
                end
                
                %             Fun=@(a,b,x) max([zeros(length(x),1),a.*x(:)+b],[],2);
                %             fo= fitoptions('Method','NonlinearLeastSquares',...
                %                 'Lower',[0.001,-1000],...
                %                 'Upper',[10,1000], ...
                %                 'Startpoint',[0.1,-10]);
                %
                %             [tempx,idx]=sort(StimAmp_act);tempy=spkFreq_act(idx);
                %             idx=find(tempy>=5,1,'first');
                %             x=[0;tempx(idx:end)];
                %             y=[0;tempy(idx:end)];
                %
                %             [Model,~]=fit(x(:),y(:),fittype(Fun),fo);
                %             xx=linspace(0,x(end),100);
                %             yy=feval(Model,xx);
                %             FIcurveParamRecord{kk}(k,:)=[-(Model.b/Model.a),Model.a];
            end
            %% ------------- Bin FIcurve ---------------------------
            for i=1:size(BinsFIcurve{1},1)
                idx=find(StimAmp>=BinsFIcurve{1}(i,1)&StimAmp<BinsFIcurve{1}(i,2));
                idx=intersect(stateIdx{WantState},idx);
                if ~isempty(idx)
                    spkFreqBin{kk}(k,i)=mean(spkFreq(idx));
                else
                    spkFreqBin{kk}(k,i)=nan;
                end
            end
                    figure(1),clf
                    plot(StimAmp_act,spkFreq_act,'o','markeredgecolor',colormap(kk,:),'markersize',6),hold on
                    %         plot(xx,yy,'m')
                    drawnow
                    pause(0.1)
            
            %% ------------- Bin spkshape,1~5 AP first spike ---------------------------
            Wantidx=find(ismember(spkFreq,[(Num-1)*2:2:(Num+3)*2]));
            Wantidx=Wantidx';         
            Wantidx=intersect(stateIdx{WantState},Wantidx);
            


            if ~isempty(Wantidx)       
                disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename])

                % 找出 StimAmp 最小的那个在 validIdx 中的索引
                [~, minIdx] = min(StimAmp(Wantidx));

                % 获取最终索引                
                Wantidx = Wantidx(minIdx);
               

                figure(2)
                plot(tspanV,waveformV(:,Wantidx),'color',colormap(kk,:))
                hold on
                ylim([-75,75])
                box off
                
                spkwaveform_temp=[];
                HWtemp=[];
                AHPtemp=[];
                Thresholdtemp=[];
                Amptemp=[];
                max_slopetemp=[];
                min_slopetemp=[];
                AIS_slope=[];
                
                for jj=1%:length(spkTime{Wantidx})
                    data=waveformV(:,Wantidx);
                   [spkwaveform, ttspanspk, HW, AHP, Threshold, Amp, inflection_idx, initialSlope, max_slope, min_slope, ...
                    HWidx, AHPidx, Thresholdidx, min_slope2idx] = AP_Statistic_new(data, spkTime{Wantidx}(jj), tspanV, 1);

                    spkwaveform_temp(:,jj)=spkwaveform;
                    HWtemp(jj,:)=HW;
                    AHPtemp(jj)=AHP;
                    Thresholdtemp(jj)=Threshold;
                    Amptemp(jj)=Amp;
                    max_slopetemp(jj)=max_slope;
                    min_slopetemp(jj)=min_slope;
                    
                    if initialSlope==0;
                        AIS_slope(jj)=nan;
                    else
                        AIS_slope(jj)=initialSlope;
                    end

                    OnsetLatency=spkTime{Wantidx}(1)-0.1;
                    
                   % Inside the loop for plotting AP shape parameters
                figure(200),clf
                H=[];

                H(1)=subplot(4, 1, 1);
                plot(ttspanspk, spkwaveform_temp(:,jj)), hold on
                plot(ttspanspk(HWidx), spkwaveform_temp(HWidx,jj), 'ro')
                plot(ttspanspk(AHPidx), spkwaveform_temp(AHPidx,jj), 'ko')
                plot(ttspanspk(Thresholdidx), spkwaveform_temp(Thresholdidx,jj), 'co')
                ylim([-70 40])

                H(2)=subplot(4, 1, 2);
                slope(:,jj) = [nan; diff(spkwaveform_temp(:,jj)) / (dt*1000)];
                plot(ttspanspk, slope(:,jj), 'b', 'LineWidth', 1.5); 
                hold on
                plot(ttspanspk(inflection_idx), initialSlope, 'ko', 'MarkerFaceColor', 'k');
                xlabel('Time (ms)')
                ylabel('dV/dt (V/s)')
                title('Slope with Inflection Point')
                box off



                % New subplot for slope2, inflection_idx, and initialSlope

                H(3) = subplot(4, 1, 3);  % Adding new subplot
                slope2=[nan; diff(slope(:,jj))/(dt*1000)]; slope2=smooth(slope2,5);
                plot(ttspanspk, slope2, 'b', 'LineWidth', 1.5);  % Plot slope2
                hold on;
                plot(ttspanspk(inflection_idx), slope2(inflection_idx), 'ro', 'MarkerFaceColor', 'r');  % Highlight inflection points

                xlabel('Time (ms)')
                ylabel('Slope (V/ms)')
                title('Slope2 with Inflection Points ')
                legend({'Slope2', 'Inflection Points'}, 'Location', 'Best')
                box off

                H(4)=subplot(4, 1, 4);
                plot(spkwaveform_temp(:, jj), slope(:, jj)), hold on
                axis([-70 50 -100 500])
                
                fitidx=Thresholdidx-6:Thresholdidx;
                slopeInitial= polyfit(spkwaveform_temp(fitidx),slope(fitidx),1);
                Fit=polyval(slopeInitial,spkwaveform_temp(fitidx));
                OnsetSlope=slopeInitial(1);
                plot(H(4),spkwaveform_temp(:,jj),slope(:,jj)),hold on
                plot(H(4),spkwaveform_temp(fitidx),Fit,'r')
                end
                
                spkparamRecord{kk}{1}(:,k)=mean(HWtemp);
                spkparamRecord{kk}{2}(:,k)=mean(AHPtemp);
                spkparamRecord{kk}{3}(:,k)=mean(Thresholdtemp);
                spkparamRecord{kk}{4}(:,k)=mean(Amptemp);
                spkparamRecord{kk}{5}(:,k)=mean(max_slopetemp);
                spkparamRecord{kk}{6}(:,k)=mean(min_slopetemp);
                spkparamRecord{kk}{7}(:,k)=Vrest(Wantidx);
                % spkparamRecord{kk}{7}(:,k)=OnsetSlope;

                spkparamRecord{kk}{8}(:,k)=rheobase;
                spkparamRecord{kk}{9}(:,k)=AIS_slope(1);
        
                spkparamRecord{kk}{10}(:,k)=OnsetLatency;
                spkwaveformRecord{kk}(k,:,:)=spkwaveform_temp(:,1);%第一个spike waveform
                
                FIcurveParamName={'theta','slope'};
                spkParamName={'HW', 'AHP', 'Threshold', 'Amp','max slope','min slope','Vm','Rheobase','AIS_maxslope','onsetLatency'};
                
                save('Results_FIcurve.mat','Fidx','GroupName','colormap',...
                    'tspanV',...
                    'spkwaveformRecord','spkparamRecord','ttspanspk',...
                    'spkFreqBin','BinsFIcurve',...
                    'Num',...
                    'FIcurveParamName',...
                    'spkParamName','GroupName')
            else
                ttspanspk=[];
                spkparamRecord{kk}{1}(:,k)=nan;
                spkparamRecord{kk}{2}(:,k)=nan;
                spkparamRecord{kk}{3}(:,k)=nan;
                spkparamRecord{kk}{4}(:,k)=nan;
                spkparamRecord{kk}{5}(:,k)=nan;
                spkparamRecord{kk}{6}(:,k)=nan;
                spkparamRecord{kk}{7}(:,k)=nan;
                spkparamRecord{kk}{8}(:,k)=nan;
                spkparamRecord{kk}{9}(:,k)=nan;
                spkparamRecord{kk}{10}(:,k)=nan;
                spkwaveformRecord{kk}(k,:,:)=nan(350,1);
            end
            pause

        end
       
%         
         
    end
    
% end
load('Results_FIcurve.mat')

%% ==================== FIcurve ====================
data={};
y={};
figure(1),clf
for kk=1:length(Fidx)
    
    n=1:18%length(BinsFIcurve{kk});
    x=mean(BinsFIcurve{kk},2);
    data{kk}=spkFreqBin{kk}(:,n);
    data{kk}(find(data{kk}==0))=nan;
    y{kk}=nanmean(data{kk},1);
    N=sum(~isnan(data{kk}),1);
    sem=nanstd(data{kk},[],1)./sqrt(N);
    
    idx=find(~isnan(y{kk}));
    x=x(idx);
    y{kk}=y{kk}(idx);
    data{kk}=data{kk}(:,idx);
    sem=sem(idx);
    xx=linspace(x(1),x(end),100);
    
    %     %     ====== log-normal distribution fit
    %     FunLogn=@(muA,muB,stdA,stdB,A,x) A.*logncdf(x,muA,stdA).*(1-logncdf(x,muB,stdB));
    %     foLogn= fitoptions('Method','NonlinearLeastSquares','MaxIter',10000,'TolX',1e-20,'TolFun',1e-20,...
    %         'Lower',[log(1),log(200),0,0,2],...
    %         'Upper',[log(2000),log(10000),log(1000),log(1000),1000], ...
    %         'Startpoint',[log(300),log(1300),log(100),log(1000),50]);
    %
    %     [ModelLogn,~]=fit(x(:),y{kk}(:),fittype(FunLogn),foLogn)
    %     yy=feval(ModelLogn,xx);
    %% fit
    
    [ModelLogn,~]=fit(x(:),y{kk}(:),'poly2')
    yy=feval(ModelLogn,xx);
    plot(xx,yy,'-','color',colormap(kk,:));hold on
    errorbar(x,y{kk},sem,'ro','color',colormap(kk,:),'markerfacecolor',colormap(kk,:),'markersize',8)
%     pause
end
ylabel('Frequency (Hz)')
xlabel('Current injection (pA)')
box off

for i=1:size(data{1},2)
    A=data{1}(:,i);
    B=data{2}(:,i);
    if ~isempty(A)&~isempty(B)
        if swtest(A,0.05)==0&swtest(B,0.05)==0
            [~,p]=ttest2(A,B);
        else
            [p,~]=ranksum(A,B);% or Mann-Whitney U-test
        end
    end
    
    figure(1)
    hold on
    if p<0.05&p>=0.01;
        text(x(i),y{1}(i)+20,'*','fontsize',20);
    elseif p<0.01&p>=0.001;
        text(x(i),y{1}(i)+20,'**','fontsize',20);
    elseif p<0.001
        text(x(i),y{1}(i)+20,'***','fontsize',20);
    end
end

%% ====================ReLU fitting statistic ====================
% figure(4),clf
% figure(400),clf
% data={};
% for k=1:length(FIcurveParamName)
%     for kk=1:length(Fidx)
%         data{kk}=FIcurveParamRecord{kk}(:,k);
%         N=sum(~isnan(data{kk}));
%         Mean=nanmean(data{kk});
%         Sem=nanstd(data{kk})./sqrt(N);
%         figure(4)
%         subplot(1,length(FIcurveParamName),k)
%         bar(kk,Mean,'facecolor',colormap(kk,:));hold on
%         errorbar(kk,Mean,Sem,'color',colormap(kk,:))
%
%         if k==1
%             figure(400)
%             subplot(length(FIcurveParamName),length(Fidx),kk)
%             hist(data{kk},10)
%         end
%     end
%     ylabel(FIcurveParamName{k})
%     %========== test===========
%     A=data{1};B=data{end};
%     if swtest(A,0.05)==0&swtest(B,0.05)==0
%         [~,p]=ttest2(A,B);
%         tmethod='two samples T-test';
%     else
%         [p,~]=ranksum(A,B);
%         tmethod='Wilcoxon rank sum ';% or Mann-Whitney U-test
%     end
%     title({['No ',num2str(nanmean(A)),'\pm',num2str(nanstd(A)./sqrt(length(A)))]
%         ['YES ',num2str(nanmean(B)),'\pm',num2str(nanstd(B)./sqrt(length(B)))]
%         [tmethod]
%         ['  p = ',num2str(p)]})
%
% end

%% ========AP waveform parameter==========
figure(5); clf
data = {};
stat_results = {};

% 定义颜色（对照组灰色，实验组蓝色）
groupColors = [
    0.75, 0.75, 0.75;   % 对照组
    0.3,  0.6,  1.0     % 实验组
];

% 表头
stat_results(1,:) = {'Parameter', ...
                     'Group1_Mean', 'Group1_SEM', 'Group1_N', ...
                     'Group2_Mean', 'Group2_SEM', 'Group2_N', ...
                     'TestMethod', 'pValue'};
% y 轴范围设置（根据上传图）
yLims = {
    [0.6 2];
    [-8 30];
    [-55 -25];
    [50 110];
    [80 500];
    [-135 -35];
    [-75 -35];
    [-55,100];
    [0 250];
    [0 0.1]
};

% 通用绘图参数
ms = 30; lw = 1.2; fs = 11;
nParam = length(spkParamName);

% 更美观的布局
tiledlayout(2, ceil(nParam/2), 'Padding', 'compact', 'TileSpacing', 'compact');

for m = 1:nParam
    nexttile
    Data=[];
    tag=[];
    Mean = zeros(1,2); Sem = zeros(1,2); N = zeros(1,2);
    for kk = 1:length(Fidx)
        data{kk} = spkparamRecord{kk}{m}';
        data{kk} = data{kk}(~isnan(data{kk}));
        N(kk) = sum(~isnan(data{kk}));
        Mean(kk) = nanmean(data{kk});
        Sem(kk) = nanstd(data{kk}) ./ sqrt(N(kk));
    end

    Data = [data{1}; data{2}];
    tag = [ones(size(data{1})); 2 * ones(size(data{2}))];

    % 绘制 boxplot
    boxplot(Data, tag, 'Widths', 0.4, 'Colors', [0 0 0], 'Symbol', '');
    hold on

    % 绘制散点图（加 jitter）
    x1 = 0.8 + 0.2 * rand(size(data{1}));
    x2 = 1.8 + 0.2 * rand(size(data{2}));
    scatter(x1, data{1}, ms, 'filled', ...
        'MarkerFaceColor', groupColors(1,:), ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.5)
    scatter(x2, data{2}, ms, 'filled', ...
        'MarkerFaceColor', groupColors(2,:), ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.5)

    % 设置坐标与外观
    ylabel(spkParamName{m}, 'Interpreter', 'none', 'FontSize', fs)
    set(gca, 'XTick', [1 2], 'XTickLabel', {'Ctrl', 'Stim'}, ...
        'FontSize', fs, 'Box', 'off', 'LineWidth', lw)

    % % Y轴自动放大一点
    % ydata_all = [data{1}; data{2}];
    % if ~isempty(ydata_all)
    %     yMin = min(ydata_all); yMax = max(ydata_all);
    %     yRange = yMax - yMin;
    %     ylim([yMin - 0.1*yRange, yMax + 0.2*yRange]);
    % end
  % 替换自动设置 Y 轴为固定范围
    ylim(yLims{m});

    % 统计检验
    A = data{1}; B = data{2};
    if swtest(A,0.05)==0 && swtest(B,0.05)==0
        [~, p] = ttest2(A, B);
        tmethod = 'Two-sample t-test';
    else
        [p, ~] = ranksum(A, B);
        tmethod = 'Wilcoxon rank sum';
    end

    % 显著性星号
    if p < 0.001
        star = '***';
    elseif p < 0.01
        star = '**';
    elseif p < 0.05
        star = '*';
    else
        star = 'n.s.';
    end
    % 写在图上方
    ylim_current = ylim;
    text(1.5, ylim_current(2) - 0.05 * range(ylim_current), ...
        ['p = ', num2str(round(p,4)), ' (', star, ')'], ...
        'HorizontalAlignment', 'center', 'FontSize', fs)

    % 保存统计结果
    stat_results{m+1,1} = spkParamName{m};
    stat_results{m+1,2} = Mean(1);
    stat_results{m+1,3} = Sem(1);
    stat_results{m+1,4} = N(1);
    stat_results{m+1,5} = Mean(2);
    stat_results{m+1,6} = Sem(2);
    stat_results{m+1,7} = N(2);
    stat_results{m+1,8} = tmethod;
    stat_results{m+1,9} = p;

      % ==== 追加：保存当前参数的原始数据 ====
    paramName = spkParamName{m};
    paramData = [ ...
        repmat({paramName}, N(1)+N(2), 1), ...
        [repmat({'Ctrl'}, N(1), 1); repmat({'shRNA'}, N(2), 1)], ...
        num2cell([data{1}; data{2}]) ...
    ];
    % 追加到整体数据表中
    if m == 1
        all_raw_data = paramData;
    else
        all_raw_data = [all_raw_data; paramData];
    end
end

% 导出统计表
writecell(stat_results, 'hyper_spk_param_stats.csv');

% 导出所有原始数据（长表形式）
raw_header = {'Parameter', 'Group', 'Value'};
raw_data_full = [raw_header; all_raw_data];
writecell(raw_data_full, 'hyper_spk_param_rawdata.csv');



%% ====================  Waveform display ====================
xlim_min=-0.0015;
xlim_max= 0.004;
figure(7),clf

for kk=1:length(Fidx)
    tempidx=find(ttspanspk>-0.004&ttspanspk<0.0040);

    data=spkwaveformRecord{kk};
    data = data(~any(isnan(data),2), :);   % 去掉“含任意 NaN”的整行
    meandata=squeeze(nanmean(spkwaveformRecord{kk},1));
    dt=ttspanspk(2)-ttspanspk(1);
    h1=subplot(2,2,1);
    for k=1:size(data,1)
        plot(data(k,tempidx(2:end)),diff(data(k,tempidx))./(dt*1000),'--','color',colormap(kk,:)),hold on
        xlabel('Vm (mV)');ylabel('Slope');
        box off
    end
    h2=subplot(2,2,2);
    plot(meandata(tempidx(2:end)),diff(meandata(tempidx))./(dt*1000),'--','color',colormap(kk,:)),hold on
    xlabel('Vm (mV)');ylabel('Slope');
    box off
    h3=subplot(2,2,3);
    plot(ttspanspk,spkwaveformRecord{kk},'color',colormap(kk,:)),hold on
    axis([xlim_min,xlim_max,-65,65])
    xlabel('Time (s)');ylabel('Vm (mV)');
    box off
    h4=subplot(2,2,4);
    plot(ttspanspk,meandata,'color',colormap(kk,:)),hold on
    axis([xlim_min,xlim_max,-65,65])
    xlabel('Time (s)');ylabel('Vm (mV)');
    box off

end

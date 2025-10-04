close all;clear all;clc
Fidx{1}=dir('2023*contr*female*.txt');
Fidx{2}=dir('2023*contr*_male*.txt');
Fidx{3}=dir('2023*shRNA*female*.txt');
Fidx{4}=dir('2023*shRNA*_male*.txt');

colormap={[1,0.64,0.38];[1,0.38,0];[0.75,0.75,0.75];[0.5,0.54,0.53]};
%浅橙色[1,0.87,0.68];橙色[1,0.38,0];浅灰色[0.75,0.75,0.75];深灰色[0.5,0.54,0.53
Binwidth=50;
BinS=0:Binwidth:300-Binwidth;
BinR=BinS+Binwidth;
Bins=[BinS',BinR'];

duraBin={};
Duratotal=[];
n=10;%实验小鼠有几只

%% show behavior annotator time stamp
MountCount_total={};
% 初始化存储单元（在循环外部定义）
durationMean_Record = {};
all_durations = {};  % 用于存储不同组的数据
legend_labels = {};   % 用于存储图例标签

for kk=1:length(Fidx)
    for k=1:length(Fidx{kk})
        %% reading data
        filename=Fidx{kk}(k).name;
        disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename]);
        
        Event=readtable(filename);
        Event(find(strcmp(Event.Var3,'other')),:)=[];%去掉other
        sampleFrame=30; %视频采样率为30Hz
        Event_start=Event.Var1/sampleFrame;
        Event_end=Event.Var2/sampleFrame;
        idx=find(Event_start>300|Event_start>300);
        if ~isempty(idx)
            Event_start(idx)=[];
            Event_end(idx)=[];
            Event(idx,:)=[];
        end
        
        behaviorType=Event.Var3;
        unique_behaviorType=["Agentialsniff","investagation","mount","grooming"];
        
        Colormap=[ 0     0    0;%black
            1     0    0;%red
            0    0.807     0.819;%gray
            1    0.5       0.31];%orange
        figure(kk),hold on
        MountCount=0;
        for i=1:size(Event,1)
            x= [Event_start(i) Event_start(i) Event_end(i) Event_end(i)];
            y= [10 11 11 10]+2*k;
            isset=1;
            while ~strcmp(Event.Var3(i),unique_behaviorType(isset))
                isset=isset+1;
            end
            
            if strcmp(Event.Var3(i),unique_behaviorType(3))
                MountCount=MountCount+1;
            end
            patch(x,y,Colormap(isset,:),'FaceAlpha',0.6,'EdgeColor','none');
            title(filename,"Interpreter", "none")
        end
        MountCount_total{kk}(k)= MountCount;
        
    end
end
%% plot for mounting behavior
figure(100)
subplot(1,2,1)
x1=MountCount_total{1};
x2=[MountCount_total{3},nan];% x1 x2长度必须一样
plotData=[x1',x2'];
boxchart(plotData),hold on
x = repmat(1:2,length(plotData),1);  % create the x data needed to overlay the swarmchart on the boxchart
swarmchart(x,plotData,[])

ylabel("Number of events")
ylim([0,9]);box off

subplot(1,2,2)
x3=length(find(x1~=0))/length(x1);
x4=length(find(MountCount_total{3}~=0))/length(MountCount_total{3});
bar([x3,x4])
ylim([0,1]);box off
ylabel("%Males")


%% ============Duration_bin vs time================
for kk=1:length(Fidx)
    duration_Record=[];
    durationMean=[];
    time_odd_Record=[];
    for k=1:length(Fidx{kk})
        time_odd=[];
        time_even=[];
        duration=[];
        %         filename=Fidx{kk}(k).name;
        %         disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename]);
        %         data= readtable(filename);
        %         timePoint= table2array(data(:,4));
        %         [~,~,~,min,s,ms]=datevec(timePoint);
        %         timePoint=[min,s,ms]*[60;1;1/60];%时分秒换算成秒
        %         time_odd= timePoint(1:2:end);
        %         time_even=timePoint(2:2:end);
        filename=Fidx{kk}(k).name;
        disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename]);
        
        Event=readtable(filename);
        Event(find(strcmp(Event.Var3,'other')),:)=[];%去掉other
        sampleFrame=30; %视频采样率为30Hz
        Event_start=Event.Var1/sampleFrame;
        Event_end=Event.Var2/sampleFrame;
        behaviorType=Event.Var3;
        
        time_even=Event_end;
        time_odd=Event_start;
        duration=time_even-time_odd;
        durationMean=[durationMean;mean(duration)];
        duration_Record=[duration_Record;duration];
        time_odd_Record=[time_odd_Record;time_odd];
        save ([filename(1:end-4),'.mat'],"time_odd","duration");
        
        figure(200)
        plot(time_odd,duration,'color',colormap{kk},'linewidth',1)
        hold on
        xlabel('Time(s)')
        ylabel('Duration(s)')
        
        for i=1:size(Bins)
            a=[];b=[];c=[];d=[]; %计算bin与交互时间的重叠部分（重叠分四种方式）
            idx1=find(time_odd>=Bins(i,1)&time_even<=Bins(i,2));
            idx2=find(time_odd<Bins(i,1)&Bins(i,1)<time_even&time_even<Bins(i,2));
            idx3=find(Bins(i,1)<time_odd&time_odd<Bins(i,2)&time_even>Bins(i,2));
            idx4=find(time_odd<Bins(i,1)&time_even>=Bins(i,2));
            if ~isempty(idx1)
                a=sum(duration(idx1));
            elseif  ~isempty(idx2)
                b=time_even(idx2)-Bins(i,1);
            elseif  ~isempty(idx3)
                c=Bins(i,2)-time_odd(idx3);
            elseif  ~isempty(idx4)
                d=Bins(i,2)-Bins(i,1);
            end
            durasum=[a,b,c,d];
            duraBin{kk}(k,i)=sum(durasum);
        end
    end
    
    Lable=["control_MvsF","control_MvsM","shRNA_MvsF","shRNA_MvsM"];    
    figure(300), hold on
    %     plot(mean(Bins,2),cumsum(nanmean(duraBin{kk}))/sum(nanmean(duraBin{kk})),'--','color',colormap{kk},'linewidth',1)
    %     plot(mean(Bins,2),cumsum(nanmean(duraBin{kk})),'--','color',colormap{kk},'linewidth',2)
    sem=std(cumsum(duraBin{kk},2))./sqrt(length(nanmean(duraBin{kk})));
    errorbar(mean(Bins,2),mean(cumsum(duraBin{kk},2)),sem,"-o","color",colormap{kk})
    
    xlabel('Time(s)')
    ylabel('Duration_sum(s)',"Interpreter", "none")
    %     legend(Lable,"Interpreter", "none")
    axis([0 300 0 120])
    box off
   
    %% cumulative curve
    figure(400), hold on
    % 存储数据用于后续检验
    all_durations{kk} = duration_Record(:);  % 确保列向量
    legend_labels{kk} = ['Group ', Lable(kk)];
    durationMean_Record{kk} = durationMean;
  
    h=cdfplot(duration_Record);
    set(h,'Color',colormap{kk},'Linewidth',1);
    ylim([0,1.2]);xlim([0,15]);
    xlabel('Duration per bouts(s)')
    ylabel('Percentage')
    grid off
    %% durantion_bouts_Mean bar plot
    figure(500), hold on

    x_pos = kk;  % 使用循环索引作为 X 坐标

    % 绘制 boxchart 并指定 X 位置
    boxchart(x_pos * ones(size(durationMean)), durationMean, ...
        'BoxFaceColor', colormap{kk}, ...
        'MarkerColor', colormap{kk}, ...
        'BoxWidth', 0.6);
    jitter = 0.1 * randn(size(durationMean));
        scatter(kk + jitter, durationMean, ...
            'MarkerEdgeColor', colormap{kk}, ...
            'MarkerFaceColor', colormap{kk}, ...
            'MarkerFaceAlpha', 0.4, ...
            'SizeData', 20);

    ylabel("durantion_bouts_Mean")
    box off

 
end

%% ===========cumsum statistics=============

% 准备用于 Kruskal-Wallis 的数据
allDurationData = [];
groupLabels = [];

% 四组标签对应关系：1-control_female, 2-control_male, 3-shRNA_female, 4-shRNA_male
for kk = 1:length(all_durations)
    data_vec = all_durations{kk}(:); % 列向量
    allDurationData = [allDurationData; data_vec];
    groupLabels = [groupLabels; repmat(kk, length(data_vec), 1)];
end

% 使用 Kruskal-Wallis H 检验比较4组累计持续时间分布差异
[p_kw, tbl_kw, stats_kw] = kruskalwallis(allDurationData, groupLabels, 'off');

fprintf('\n========== Kruskal-Wallis H检验结果 ==========\n');
fprintf('p = %.6f\n', p_kw);

if p_kw < 0.05
    fprintf('--> 四组分布存在显著差异 (p < 0.05)，进行多重比较\n');
    multcompare(stats_kw,'CType','dunn-sidak');
else
    fprintf('--> 四组分布无显著差异\n');
end

%% ===========duration_bouts 均值的双因素方差分析=============

% 准备数据
durationMeans = [];
groupFactor = [];
sexFactor = [];

% 定义组别和性别标签
% 假设 Lable 顺序是：
% 1-control_female, 2-control_male, 3-shRNA_female, 4-shRNA_male
for kk = 1:length(durationMean_Record)
    data_vec = durationMean_Record{kk}(:);
    durationMeans = [durationMeans; data_vec];
    
    % 组别标签
    if contains(Lable(kk), 'control')
        grp = 1; % control
    else
        grp = 2; % shRNA
    end
    
    % 性别标签
    if contains(Lable(kk), 'F')
        sex = 1; % female
    else
        sex = 2; % male
    end
    
    groupFactor = [groupFactor; repmat(grp, length(data_vec),1)];
    sexFactor = [sexFactor; repmat(sex, length(data_vec),1)];
end

% 转为分类变量
groupFactor = categorical(groupFactor, [1 2], {'control', 'shRNA'});
sexFactor = categorical(sexFactor, [1 2], {'female', 'male'});

% 使用 fitrm 和 ranova 做双因素混合设计 ANOVA（假设无重复测量因素）
% 先构造表格
T = table(durationMeans, groupFactor, sexFactor, 'VariableNames', {'Duration','Group','Sex'});

% 双因素ANOVA
[p, tbl, stats] = anovan(durationMeans, {groupFactor, sexFactor}, ...
    'model', 'interaction', 'varnames', {'Group', 'Sex'}, 'display', 'off');

fprintf('ANOVA结果:\nGroup p=%.4f\nSex p=%.4f\nGroup×Sex p=%.4f\n', p(1), p(2), p(3));






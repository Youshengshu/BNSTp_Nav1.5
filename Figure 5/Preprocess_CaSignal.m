% dbstop if error
clear all;clc
close all;
% DataIndex=readtable('Scent time.xlsx');
opts = spreadsheetImportOptions;  
opts.VariableNames ={'Filename','Timeoffset','Gender','Group','label','Batch','Number','intruder','PostDay','Note'};
opts.VariableTypes  = {'string','single','string','string','string','string','double','string','single','string'} ;
DataIndex=readtable('Timeoffset_MeApVSBNSTp.xlsx',opts);


Fidx=dir('2024*.mat');

for n=1:length(Fidx)
    %% reading data
    data405=[];
    data=[];
    filename=Fidx(n).name;
    load(filename)
    disp(strcat(num2str(n),'/',num2str(length(Fidx)),'--',filename));
    varia=who('*Ch*');
    for i=1:length(varia)
        if isfield(eval(varia{i}),'title')
            str=eval([varia{i},'.title']);
            if ismember('470',str)
                data405=eval([varia{i} '.values']);
            end
            if ismember('580',str)
                data=eval([varia{i} '.values']);
                dt=eval([varia{i} '.interval']);
            end
            if ismember('405',str)
                data405=eval([varia{i} '.values']);
                dt=eval([varia{i} '.interval']);
            end
        end
    end
    clear(varia{:})
    tspan=linspace(0,length(data405)*dt,length(data405));
    
    %% baseline correction    
    str=extractBetween(filename,1,length(filename)-4);
    ans=exist([cell2mat(str),'.txt']);
    if ans==0
        continue
    else
        Event=readtable([cell2mat(str),'.txt']);
    end
    Event(find(strcmp(Event.Var3,'other')),:)=[];%去掉other
    sampleFrame=30; %视频采样率为30Hz
    
    idx=strcmp(DataIndex.Filename,str);
    timeoffset=DataIndex.Timeoffset(idx);
    Event_start=Event.Var1/sampleFrame-timeoffset;
    Event_end=Event.Var2/sampleFrame-timeoffset;
    
    
    %                     fitidx=round(Event_start(1)/dt)-2000:round(Event_start(1)/dt);
    %                     [p,S]=polyfit(data405(fitidx),data(fitidx),1);
    %                     [Y_Fit,~] = polyval(p,data405,S);
    %                     delta=mean(Y_Fit(fitidx))-mean(data405(fitidx));
    %                     Y_Fit=data405+delta-2;
    %
    %                     [p,S]=polyfit(data405,data,1);
    %                     [Y_Fit,~] = polyval(p,data405,S);  % method from PMAT
    
    % remove quench effect
    [p,s]=polyfit(tspan()',data,2);
    [data_corrected,~] = polyval(p,tspan',s);
    data=data-data_corrected+mean(data_corrected);
    
    [p,s]=polyfit(tspan',data405,2);
    [data405_corrected,~] = polyval(p,tspan',s);
    data405=(data405-data405_corrected)*1;
%     data405=data405*(-1);

    % get fitted baseline
    fitidx=round(Event_start(1)/dt)-500:round(Event_start(1)/dt-300);
    [p,S]=polyfit(data405(fitidx),data(fitidx),1);
    [Y_Fit,~] = polyval(p,data405,S);
    delta=mean(Y_Fit(fitidx))-mean(data405(fitidx));
    Y_Fit=data405+delta;
    
    
    %                  [p,S]=polyfit(data405,data,1);
    %                  [Y_Fit,~] = polyval(p,data405,S);
    %
    figure(1),clf
    
    tiledlayout(3,1)
    ax1 = nexttile;
    plot(tspan,data405),hold on
    plot(tspan,Y_Fit)
    plot(tspan,data)
    box off
    title(filename,'Interpreter', 'none')
    
    DeltaData=((data-Y_Fit)./Y_Fit)*100;
%     DeltaData=DeltaData-mean(DeltaData(round(Event_start(1)/dt)-100:round(Event_start(1)/dt)));
    ax2 = nexttile;
    plot(tspan,DeltaData)
    ylabel('% \Delta F/F')
    xlabel('Time (Seconds)')
    box off
    linkaxes([ax1 ax2 ],'x')
    
%     pause
    %% save matfile
   
   save(['DATA_',filename],"DeltaData","dt","Event","Event_start","Event_end")
%    pause
end


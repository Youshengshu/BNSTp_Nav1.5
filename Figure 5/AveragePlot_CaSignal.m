clear all;clc
close all;

opts = spreadsheetImportOptions;  
opts.VariableNames ={'Filename','Timeoffset','Gender','Group','label','Batch','Number','intruder','PostDay','Note'};
opts.VariableTypes  = {'string','single','string','string','string','string','double','string','single','string'} ;
DataIndex=readtable('Timeoffset_MeApVSBNSTp.xlsx',opts);
                            
Genderidx=["female","male"];%按记录小鼠的性别分类
intruder=["female","male","pup","object","female_urine","male_urine"];

colormap=[ 0     0    0;%black
    1     0    0;%red
    0    0.807     0.819;%gray
    1    0.5       0.31];%orange
%% 将同一个trial多个intruder进行拆分
subject=[];
for i=1:size(DataIndex(:,5),1)
    str=strsplit(cell2mat(DataIndex.intruder(i)));
    if length(str)>1
        str=strjoin(str,', ');
    end
    subject=[subject,str];
end
DataIndex.intruder=subject';


for k=2%按记录小鼠的性别分类
    for kk=1:size(intruder,2) %按intruder类型分类
        Delta470_Record={};
        Delta470_average=[];
        miceIndex=[];
        RecordmiceIndex=unique(DataIndex.Number);
        for kkk=3%:length(RecordmiceIndex)%按小鼠编号进行分类
            filename=[];
            idx=[];
            timeoffset=[];
            Group=[];
            PostDay=[];
            
            idx=find(DataIndex.Number==RecordmiceIndex(kkk)&...
                strcmp(DataIndex.Gender,Genderidx(k))&...
                strcmp(DataIndex.intruder,intruder(kk)));
            if ~isempty(idx)
                miceIndex=[miceIndex;RecordmiceIndex(kkk)];
            end
            
            filename=DataIndex.Filename(idx);
            timeoffset=DataIndex.Timeoffset(idx);
            Group=DataIndex.Group(idx);
            PostDay=DataIndex.PostDay(idx);
            Gender=DataIndex.Gender(idx);
            Batch=DataIndex.Batch(idx);
            
            for n=1:length(filename)
                ans=exist(['DATA_',cell2mat(filename(n)),'.mat']);
                if ans==0
                    continue
                else
                    load(['DATA_',cell2mat(filename(n)),'.mat'])
                    disp(strcat(num2str(n),'/',num2str(length(filename)),'--',cell2mat(filename(n))));
                end
                %% show behavior annotator time stamp
                behaviorType=Event.Var3;
                unique_behaviorType=["Agentialsniff","investagation","mount","intruderIn"];
                
                Pretime=50;
                Posttime=100;
%                 Posttime=length(DeltaData)*dt-Event_start(1);
                %                 Delta470=zscore(Delta470);
                dataidx=round((Event_start(1)-Pretime)/dt):round((Event_start(1)+Posttime)/dt);
                DeltaData_truncated=DeltaData(dataidx);
                ttspan=linspace(-Pretime,Posttime,length(DeltaData_truncated));
                
                figure(1),clf
                plot(ttspan,DeltaData_truncated),hold on
                ylabel('Normalized \Delta F/F')
                xlabel('Time (Seconds)')
                box off
                %         set(gca,'XLim',[-50 150])
                
                for i=1:size(Event,1)
                    x= [Event_start(i) Event_start(i) Event_end(i) Event_end(i)]-Event_start(1);
                    y= [10 11 11 10];
                    isset=1;
                    while ~strcmp(Event.Var3(i),unique_behaviorType(isset))
                        isset=isset+1;
                    end
                    patch(x,y,colormap(isset,:),'FaceAlpha',0.6,'EdgeColor','none');
                end
                
                %% summarize all data from one mice
                figure(kk*100)
                
                inform=['# ',num2str(RecordmiceIndex(kkk)),'--',filename{n}];
                %                 plot(ttspan,DeltaData_truncated+(length(miceIndex)-1)*30),hold on
                %                 text(20,(length(miceIndex)-1)*30,inform,'Interpreter', 'none');
                plot(ttspan,DeltaData_truncated+n*30),hold on
                text(20,n*30,inform,'Interpreter', 'none');
                %                 ylabel('Normalized \Delta F/F')
                %                 xlabel('Time (Seconds)')
                box off
                set(gca,'XLim',[-20 150])
                
                for i=1:size(Event,1)
                    x= [Event_start(i) Event_start(i) Event_end(i) Event_end(i)]-Event_start(1);
                    y= [10 11 11 10]+(length(miceIndex)-1)*30;
                    isset=1;
                    while ~strcmp(Event.Var3(i),unique_behaviorType(isset))
                        isset=isset+1;
                    end
                    patch(x,y,colormap(isset,:),'FaceAlpha',0.6,'EdgeColor','none');
                end
                %% save matfile
                if ~isempty(n)
                    group=Group(n);
                    postDay=PostDay(n);
                    intruderType=intruder(kk);
                    thisfile=filename{n};
                    gender=Gender(n);
                    str=[Batch(n),num2str(kkk)];
                    batch=join(str,'-');
                    
                    save(['G:\Behavior_backup\fiber_photomytry\MeApd and BNSTp\Data analysis\',...
                        'DATA_',filename{n},'_forAverage.mat'],...
                        "DeltaData_truncated","dt","group","postDay","intruderType","thisfile","gender","batch");
                end
            end
        end
        
        %% segmentation by behaviorType
        %         pretime=10;
        %         postime=50;
        %         dataidx=[];
        %
        %         for m=1:length(miceIndex)
        %             %                     for i=1:length(unique_behaviorType)
        %             stridx=strfind(behaviorType,'intruderIn');
        %             idx=find( ~cellfun(@isempty, stridx)==1);
        %             for ii=1:length(idx)
        %                 TimeStart(ii)=Event_start(idx(ii));
        %                 %                             TimeEnd(ii)=Event_end(idx(ii));
        %                 dataidx=round((TimeStart(ii)-pretime)/dt):round((TimeStart(ii)+postime)/dt);
        %                 Delta470_Record{m}(n,:)=DeltaData(dataidx);
        %                 Delta470_average=[Delta470_average,DeltaData(dataidx)];
        %                 tttspan=linspace(-pretime,postime,size(Delta470_average,1));
        %             end
        %             %                     end
        %             figure(m)
        %             signal=mean(Delta470_Record{m},1);
        %             ttspan=linspace(-pretime,postime,size(signal,2));
        %             tiledlayout(2,1)
        %             nexttile
        %             plot(ttspan,Delta470_Record{m})
        %             nexttile
        %             clims = [1 5];
        %             imagesc(Delta470_Record{m},clims)
        %             colorbar
        %         end
        %
        %         figure(5)
        %         iset=0;
        %         iset=iset+1;
        %         H(iset)=subplot(2,6,6*(k-1)+kk);
        %         sem=std(Delta470_average,0,2)./sqrt(size(Delta470_average,2));
        %         shadedErrorBar(tttspan,mean(Delta470_average,2),sem,'r',0.2);
        %         ylim([-2 60])
        %         box off
        %         ylabel('Normalized \Delta F/F')
        %         xlabel('Time (Seconds)')
        %         title(strcat(Genderidx(k), '_vs_' ,intruder(kk)),'Interpreter', 'none')
        %         pause
        
    end
    
end
%% Z score
%Z score = (x-mean)/std, x = ΔF/F.
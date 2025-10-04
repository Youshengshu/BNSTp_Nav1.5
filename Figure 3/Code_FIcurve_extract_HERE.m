% Note: threshold设置为10 mV/ms
clear all;clc
% Fidx{1}=dir('20220304_S2C6_control shRNA.mat');
Fidx{2}=dir('20220713_S1C1_shRNA.mat');

%%
for kk=1:length(Fidx)
    for k=1:length(Fidx{kk})
        %% loading data
        filename=Fidx{kk}(k).name;
        load(filename)
        disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename])
        %% ------------- reading data ---------------------------
        clear(('*Ch31*'));
        varia=who('*Ch*');
        
        for i=1:length(varia)
            if isfield(eval(varia{i}),'units')
                str=eval([varia{i},'.units']);
                
                if ismember('pA',str)
                    Im=eval([varia{i} '.values']);
                    dtI=eval([varia{i} '.interval']);
                end
                
                if ismember('mV',str)
                    Vm=eval([varia{i} '.values']);
                    dtV=eval([varia{i} '.interval']);
                end
            end
        end
        
        % 插值至50K Hz采样率
        if round(1/(dtI*1000))==25
            tspan=linspace(1,size(Im,1)*dtI,size(Im,1));
            ttspan=linspace(1,size(Im,1)*dtI,2*size(Im,1));
            Im=interp1(tspan,Im,ttspan,'spline');
            Im=Im';
            dtI=dtI/2;
        end
        if round(1/(dtV*1000))==25
            tspan=linspace(1,size(Vm,1)*dtV,size(Vm,1));
            ttspan=linspace(1,size(Vm,1)*dtV,2*size(Vm,1));
            Vm= interp1(tspan,Vm,ttspan,'spline');
            Vm=Vm';
            dtV=dtV/2;
        end
        
        clear (varia{:})
        %%  finding key time point
        TimeStim = eventedgefinder(Im,5,1/dtI,0.3,0.5,1,0).*dtI;%holding 情况下找的，只能找到Im大于0的stim 
        Dura=round(range(TimeStim,2)*100)./100;
        TimeStim=TimeStim(:,1);
        disp(length(TimeStim))
        
        %% waveform extract
        pretime=0.1;
        postime=0.8;
        
        waveformV=[];
        waveformI=[];
        Vrest=[];
        Ihold=[];
        for i=1:length(TimeStim)
            baseidxI=round(TimeStim(i)/dtI-pretime/dtI:TimeStim(i)/dtI);
            Ihold=[Ihold,mean(Im(baseidxI))];
        end        
        TimeStim_hold= eventedgefinder(Im-min(Ihold),5,1/dtI,0.3,0.5,1,0).*dtI;%去掉holding current找stim
        TimeStim=unique(roundn(union(TimeStim,TimeStim_hold(:,1)),-3));  %去掉holding current找到的stim和不去掉找到的stim求并集
        TimeStim(find(TimeStim==0))=[];
        Ihold=[];

        for i=1:length(TimeStim)
            dataidxV=round(TimeStim(i)/dtV-pretime/dtV:TimeStim(i)/dtV+postime/dtV);
            baseidxV=round(TimeStim(i)/dtV-pretime/dtV:TimeStim(i)/dtV);
            dataidxI=round(TimeStim(i)/dtI-pretime/dtI:TimeStim(i)/dtI+postime/dtI);
            baseidxI=round(TimeStim(i)/dtI-pretime/dtI:TimeStim(i)/dtI);
            
            Vrest=[Vrest,mean(Vm(baseidxV))];
            Ihold=[Ihold,mean(Im(baseidxI))];
            waveformV=[waveformV,Vm(dataidxV)];
            %             waveformI=[waveformI,Im(dataidxI)-mean(Im(baseidxI))];
            waveformI=[waveformI,Im(dataidxI)];
        end
        tspanV=linspace(-pretime,postime,size(waveformV,1));
        tspanI=linspace(-pretime,postime,size(waveformI,1));
        
        wrongidx=[];
        %         temp=mean(waveformV(tspanV<0|(tspanV>0.6&tspanV<1),:),1);
        %         wrongidx=[wrongidx;find(temp>-60)'];%%排除RMP比较去极化的串刺激
        temp=min(waveformI(tspanI<0.1|tspanI>0.6,:),[],1);
        wrongidx=[wrongidx;find(temp<-200)'];       
%         temp=round(mean(waveformI(tspanI>0.6,:))-mean(waveformI(tspanI>0.1&tspanI<0.6,:)));
%         wrongidx=[wrongidx;find(temp==0)'];%%排除注入holding的TimeStim
        
        waveformI(:,wrongidx)=[];
        waveformV(:,wrongidx)=[];
        Vrest(wrongidx)=[];
        Ihold(wrongidx)=[];
        TimeStim(wrongidx)=[];
%         Dura(wrongidx)=[];       
        
       %% make same necessary Tag
        % spk shape
        spkFreq=[];
        spkTime=[];
        rheobase=[];
        
        for i=1:size(waveformV,2)
            peaktime=peakfinder(waveformV(:,i)-Vrest(i),10,10, 1, 0).*dtV;
            wrongidx=[];
            for j=1:length(peaktime)
                idx=round(peaktime(j)/dtV-0.01/dtV:peaktime(j)/dtV);
                temp=min(waveformV(idx,i));
                if temp>waveformV(idx(end),i)-18;
                    wrongidx=[wrongidx;j];
                end                
                if waveformV(idx(end),i)<-20&peaktime(j)>0.5+pretime;
                    wrongidx=[wrongidx;j];
                end                
            end
            peaktime(wrongidx)=[];
            
            if ~isempty(peaktime);peaktime(peaktime>0.51+pretime|peaktime<pretime+0.0005)=[];end
            %             idx=find(diff(peaktime)>0.001);
            %             idx=[1;idx(:)+1];
            %             peaktime=peaktime(idx);
            
            %             StimAmp=mean(waveformI(tspanI>0.1&tspanI<0.4,:))-mean(waveformI(tspanI<0,:));
            StimAmp=round(mean(waveformI(tspanI>0.1&tspanI<0.4,:))./10)*10;%%不考虑holding current
            spkFreq=[spkFreq;length(peaktime)/0.5];
            spkTime{i}=peaktime;
            
            figure(1),clf
            plot(tspanV,waveformV(:,i)),hold on
            %             plot(tspanI,waveformI(:,i)),hold on
            plot(tspanV(round(peaktime/dtV)),waveformV(round(peaktime/dtV),i),'ro')
            drawnow
            % pause
        end
        
        temp=waveformV-repmat(Vrest,size(waveformV,1),1);
        VAHP=trapz(temp(tspanV>0.51&tspanV<0.8,:),1);
        % %
        %         Vposi=mean(waveformV(tspanV>0.4&tspanV<Dura,:))-mean(waveformV(tspanV<0,:));
        %         Vposi(spkFreq~=0)=nan;
        
        % rheobase
        Idx=find(spkFreq>0);
        rheobase=min(StimAmp(Idx));
        
        save(['DATA_FIcurve_',filename],'tspanV','tspanI','waveformV','waveformI','TimeStim','Dura',...
            'Vrest','Ihold','VAHP','spkFreq','spkTime','StimAmp','rheobase','pretime','postime')
                pause
        
        %         figure(1),clf
        %         plot(StimAmp,VAHP,'ro')
        %         drawnow
    end
    
end

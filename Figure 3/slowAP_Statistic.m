function [spkwaveform,ttspan,...
    HW, AHP, Threshold, Amp,max_slope,min_slope,...
    HWidx,AHPidx, Thresholdidx,max_slopeidx,min_slopeidx] = slowAP_Statistic(data,peaktime,tspan,Goodidx)
% peaktime=spkTime{Wantidx(jj)};
% tspan=tspanV;
% Goodidx=1:min(Num);
%INPUT
% data :   a vector
% tspan:  a vector,have the same elememt with data
% NumSpk: successive number of spike to be analized
%%
dt=tspan(end)-tspan(end-1);
spktime=peaktime(Goodidx);
pretime=0.015;%0.012可以找到很慢的AP的threshold，但高频发放的AP HWidx易出错
postime=0.012;%0.015 for fAHP and 0.05 for sAHP
shiftpoint=round(pretime/dt*0.7);% pretime太长而APfrequency太高则会导致一个time window中出现多个AP，需要挑出当前AP去找各个idx

spkwaveform=[];
basewaveform=[];
for i=1:length(spktime)
    baseidx=round(spktime(i)/dt-pretime/dt:spktime(i)/dt-pretime/dt+100);
    idx=round(spktime(i)/dt-pretime/dt:spktime(i)/dt+postime/dt);
    ttspan=linspace(-pretime,postime,numel(idx));
    spkwaveform=[spkwaveform,data(idx)];
    basewaveform=[basewaveform,data(baseidx)];
end
%%
for i=1:length(spktime)
    Data=spkwaveform(:,i);
    basedata=basewaveform(:,i);
    slope=diff(Data)/(dt*1000);
    slope=[slope(1);slope];
    baseslope=diff(basedata)/(dt*1000);
    baseslope=[baseslope(1);baseslope];

    if max(slope(shiftpoint:shiftpoint+250))>20;
       idxA=eventedgefinder(slope(shiftpoint:shiftpoint+250),20,1/dt,0.0001,0.0001,1,1);
%         idxA=eventedgefinder(slope(shiftpoint:end),(max(slope(shiftpoint:end))-mean(baseslope))*0.02,1/dt,0.0001,0.0001,1,1);    
        idxA=idxA+shiftpoint;   
    else
%         idxA=find(slope==max(slope)*0.5);
        [~,idxA]=max(slope(shiftpoint:end-shiftpoint));
        idxA=idxA+shiftpoint-80;
    end
    
    idxB=find(Data(:)>-60);
    idxC=intersect(idxA(:),idxB(:));
    if ~isempty(idxC);
        Thresholdidx(i)=idxC(1);
        Threshold(i)=Data(Thresholdidx(i));
        Amp(i)=max(Data(Thresholdidx(i):end))-Data(Thresholdidx(i));
        idx = eventedgefinder(Data,Data(Thresholdidx(i))+Amp(i)/2,1/dt,0.0001,0.0001,1,0);
        [~,num]=min(abs(idx(:,1)-pretime/dt));%pretime太长可能会找到前一个AP的HW,挑出距离peak最近的HWidx
        HWidx(i,:)= idx(num,:);
        HW(i)=(HWidx(i,2)-HWidx(i,1))*dt*1000;
        if ~isnan(HWidx(i,:))&HWidx(i,2)<length(Data);  %APtrain最后一个AP可能不完整导致找不到HWidx
            [~,AHPidx(i)]=min(Data(HWidx(i,2):end-20));
            AHPidx(i)=AHPidx(i)+HWidx(i,2);
            AHP(i)=Data(Thresholdidx(i))-Data(AHPidx(i));
            
            [~,max_slopeidx(i)]=max(slope(Thresholdidx(i):AHPidx(i)));
            max_slopeidx(i)=max_slopeidx(i)+Thresholdidx(i);
            max_slope(i)=slope(max_slopeidx(i));
            [~,min_slopeidx(i)]=min(slope(Thresholdidx(i):AHPidx(i)));
            min_slopeidx(i)=min_slopeidx(i)+Thresholdidx(i);
            min_slope(i)=slope(min_slopeidx(i));
        else
            AHPidx(i)=nan;
            max_slopeidx(i)=nan;
            max_slope(i)=nan;
            min_slopeidx(i)=nan;
            min_slope(i)=nan;        
        end        
        
        
    else
        Thresholdidx(i)=nan;
        Threshold(i)=nan;
        AHPidx(i)=nan;
        AHP(i)=nan;
        Amp(i)=nan;
        HWidx(i,:)=nan;
        HW(i)=nan;
    end
    
end

end

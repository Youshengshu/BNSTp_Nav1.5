% Note:AP threshold不是固定的值，而是找slope的拐点

clear all;close all;clc
dbstop if error
% dbstop at 53 in AP_Statistic
Fidx{1}=dir('DATA_FIcurve*_control*.mat');
Fidx{2}=dir('DATA_FIcurve*_shRNA.mat');

GroupName={'WT','shRNA'};
WantState=1;%1/2：分析with/without holding状态下的数据
theAP=1;
% colorma=distinguishable_colors(length(Fidx));
colormap=[0.5,0.54,0.53
    1,0.38,0];
%Binwidth=10;
Binwidth=10;
BinL=0:Binwidth:100-Binwidth;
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

paraRecord={};
%% binFrequency_firing pattern
for kk=1:length(Fidx)
    for k=1:length(Fidx{kk})
        filename=Fidx{kk}(k).name;
        load(filename)
        dt=tspanV(2)-tspanV(1);
        % for 50K Hz sampling rate data, downsample to 25K Hz
        %         if round(1/dt)==50000
        %             waveformV=downsample(waveformV,2);
        %             waveformI=downsample(waveformI,2);
        %             tspanI=downsample(tspanI,2);
        %             tspanV=downsample(tspanV,2);
        %         end
        disp([num2str(k),'/',num2str(length(Fidx{kk})),'--',num2str(kk),'/',num2str(length(Fidx)),'--',filename])
        FilenameRecord{kk}{k,1}=filename;
        FilenameRecord_row{kk}{1,k}=filename;

        stateIdx{1}=find(round(Vrest)<=-60);%筛选Vrest<-60mV的trial
        stateIdx{2}=find(round(Vrest)>-60);%筛选without holding的trial
        spkFreqIdx=spkFreq(stateIdx{WantState});
        spkFreqIdx(find(spkFreqIdx==0))=[];

        OnsetLatency=NaN(1,size(spkFreq,1));
        AP_Freq1st=NaN(1,size(spkFreq,1));
        Amp_1st=NaN(1,size(spkFreq,1));
        Amp_Adap=NaN(1,size(spkFreq,1));
        Fre_Adap=NaN(1,size(spkFreq,1));
        HW_Adap=NaN(1,size(spkFreq,1));
        Threshold_Adap=NaN(1,size(spkFreq,1));
        AHP_Adap=NaN(1,size(spkFreq,1));
        maxSlope_Adap=NaN(1,size(spkFreq,1));
        minSlope_Adap=NaN(1,size(spkFreq,1));
        %         [AP_Delay,AP_Freq1st,Amp_1st,Amp_Adap,Fre_Adap,HW_Adap,...
        %             Threshold_Adap,AHP_Adap,maxSlope_Adap,minSlope_Adap]=NaN(1,size(spkFreq,1));

        %% extract each AP waveform to calculate HW AHP slope change within a AP train
        [idx,~]=find(spkFreq>2);
        wantidx=intersect(stateIdx{WantState},idx);
        for i=1:length(wantidx)
            pretime=0.1;
            spktime=spkTime{wantidx(i)};
            OnsetLatency(i)=spktime(1)-pretime;
            AP_Freq1st(i)=1./(spktime(2)-spktime(1));
            Fre_Adap(i)=(1./(spktime(end)-spktime(end-1)))./AP_Freq1st(i);

            data=waveformV(:,wantidx(i));
            [spkwaveform,ttspanspk,HW, AHP, Threshold, Amp,max_slope,min_slope,...
                HWidx,AHPidx, Thresholdidx,max_slopeidx,min_slopeidx] = slowAP_Statistic(data,spktime,tspanV,1:length(spktime));
            spkwaveform_temp{i}=spkwaveform;
            AHP=AHP(~isnan(AHP));
            AHP(find(AHP==0))=[];
            HW=HW(~isnan(HW));
            Threshold=Threshold(~isnan(Threshold));
            max_slope=max_slope(~isnan(max_slope));
            min_slope=min_slope(~isnan(min_slope));
            Amp=Amp(~isnan(Amp));

            HW_Adap(i)=HW(end)./HW(1);
                        % Threshold_Adap(i)=Threshold(2)./Threshold(1);
                        % AHP_Adap(i)=(AHP(end-1)-AHP(1))/AHP(1);
            Threshold_Adap(i)=Threshold(1);
            AHP_Adap(i)=AHP(1);

            maxSlope_Adap(i)=max_slope(end)./max_slope(1);
            minSlope_Adap(i)=min_slope(end)./min_slope(1);
            Amp_Adap(i)=Amp(end)./Amp(1);
            Amp_1st(i)=Amp(1);

            figure(1),clf
            for jj=1:size(spkwaveform,2)
                plot(tspanV,data),hold on
                if ~isnan(HWidx(jj,:))
                    plot(ttspanspk(HWidx(jj,:))+spktime(jj)-pretime,spkwaveform(HWidx(jj,:),jj),'ro')
                end
                if ~isnan(AHPidx(jj))
                    plot(ttspanspk(AHPidx(jj))+spktime(jj)-pretime,spkwaveform(AHPidx(jj),jj),'ko')
                    plot(ttspanspk(Thresholdidx(jj))+spktime(jj)-pretime,spkwaveform(Thresholdidx(jj),jj),'co')
                    slope=[nan;diff(waveformV(:,wantidx(i)))/(dt*1000)];
                    plot(tspanV,slope','DisplayName','waveformV')
                end
                axis tight
                box off

            end
            %              pause
        end

        paranameRecord={'OnsetLatency','AP_Freq1st','Amp_1st','Amp_Adap','Fre_Adap','HW_Adap',...
            'Threshold_Adap','AHP_Adap','maxSlope_Adap','minSlope_Adap'};
        figure(2)
        for m=1:length(paranameRecord)
            subplot(5,2,m)
            plot(eval(paranameRecord{m}),'r-'),hold on
            ylabel(paranameRecord{m})
            axis tight
            box off
        end
        %% bin_Frequency
        BinFre_width=4;
        BinL=0:BinFre_width:20-BinFre_width;
        BinR=BinL+BinFre_width;
        BinsFreS=[BinL',BinR'];

        BinFre_width=10;
        BinL=20:BinFre_width:50-BinFre_width;
        BinR=BinL+BinFre_width;
        BinsFreL=[BinL',BinR'];
        BinsFre=[BinsFreS;BinsFreL];

        for ii=1:size(BinsFre,1)
            idx=[];
            idx=find(spkFreq(wantidx)>=BinsFre(ii,1)&spkFreq(wantidx)<BinsFre(ii,2));
            [~,iidx]=min(StimAmp(idx));
            idx=idx(iidx);
            if ~isempty(idx)
                paraRecord{kk}{1}(k,ii)=mean(OnsetLatency(idx));
                paraRecord{kk}{2}(k,ii)=mean(AP_Freq1st(idx));
                paraRecord{kk}{3}(k,ii)=mean(Amp_1st(idx));
                paraRecord{kk}{4}(k,ii)=mean(Amp_Adap(idx));
                paraRecord{kk}{5}(k,ii)=mean(Fre_Adap(idx));

                paraRecord{kk}{6}(k,ii)=mean(HW_Adap(idx));
                paraRecord{kk}{7}(k,ii)=mean(Threshold_Adap(idx));
                paraRecord{kk}{8}(k,ii)=mean(AHP_Adap(idx));
                paraRecord{kk}{9}(k,ii)=mean(maxSlope_Adap(idx));
                paraRecord{kk}{10}(k,ii)=mean(minSlope_Adap(idx));
            else
                paraRecord{kk}{1}(k,ii)=nan ;
                paraRecord{kk}{2}(k,ii)=nan ;
                paraRecord{kk}{3}(k,ii)=nan ;
                paraRecord{kk}{4}(k,ii)=nan ;
                paraRecord{kk}{5}(k,ii)=nan ;
                paraRecord{kk}{6}(k,ii)=nan ;
                paraRecord{kk}{7}(k,ii)=nan ;
                paraRecord{kk}{8}(k,ii)=nan ;
                paraRecord{kk}{9}(k,ii)=nan ;
                paraRecord{kk}{10}(k,ii)=nan ;
            end

        end
        %         pause
    end
end

%% bin_plot
Lable={'OnsetLatency','AP Freq1st','Amp 1st','Amp Adap','Fre Adap','HW Adap',...
    'Thre','AHP','maxSlope Adap','minSlope Adap'};
figure(3),clf
color={'-b','-r'};


for kk=1:length(Fidx)
    for n=1:length(paranameRecord)
        subplot(5,2,n)
        x=mean(BinsFre,2);
        y=paraRecord{kk}{n}(:,:);
        y(find(y==0))=nan;
        sem=nanstd(y,0,1)./sqrt(size(y,1));
        plot(x,nanmean(y)),hold on
        shadedErrorBar(x,nanmean(y),sem,'lineProps',color{kk},'patchSaturation',0.2)
        ylabel(Lable{n})
        axis tight
        box off
    end
    xlabel('AP_Frequency')
end

%% Statistics
plotidx=1:8;
for i=1:length(paranameRecord)
    for ii=plotidx
        A=paraRecord{1}{i}(:,ii);A=A(~isnan(A));
        B=paraRecord{2}{i}(:,ii);B=B(~isnan(B));
        if ~isempty(A)&~isempty(B)
            if swtest(A,0.05)==0&swtest(B,0.05)==0
                [~,p]=ttest2(A,B);
            else
                [p,~]=ranksum(A,B);% or Mann-Whitney U-test
            end

            figure(3)
            subplot(5,2,i)
            if p<0.05&p>=0.01;
                text(x(ii),nanmean(A)*1.05,'*','fontsize',15);
            elseif p<0.01&p>=0.001;
                text(x(ii),nanmean(A)*1.05,'**','fontsize',15);
            elseif p<0.001
                text(x(ii),nanmean(A)*1.05,'***','fontsize',15);
            end

        end

    end
    %     pause
end








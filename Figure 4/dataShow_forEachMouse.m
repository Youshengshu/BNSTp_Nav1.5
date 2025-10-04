%% show data for each mice in each Batch
clear all;close all;clc
colormap={[1,0.87,0.68]; [0.75,0.75,0.75]};% female 橙色；male 灰色

Path = 'G:\Behavior_backup\C57 MALE_shRNA\Data anlysis\Social interaction\Data anlysis_2023 data'; 
File = dir(fullfile(Path, '*.txt' ));
FileNames ={ File.name};
mouseIdx=unique(extractBefore(FileNames,17));
iset=0;
iiset=0;
for n=1:length(mouseIdx)
    idx=contains(FileNames,mouseIdx(n));
    if ~isempty(idx)
        mousefile{n}=FileNames(idx);
    end
    figure(500), hold on
    if contains(mouseIdx(n),"contr")
        iset=iset+1;
        subplot(round(length(mouseIdx)/2),2,2*iset-1)
    else
        iiset=iiset+1;
        subplot(round(length(mouseIdx)/2),2,2*iiset)        
    end
    for m=1:length(mousefile{n}) 
        load([mousefile{n}{m}(1:end-4),'.mat'])
        plot(time_odd,cumsum(duration),'linewidth',1);
        hold on
        box off
        ylim([0,200])
        title(mouseIdx(n),"Interpreter", "none");
    end
end
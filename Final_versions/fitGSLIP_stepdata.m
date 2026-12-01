close all, clear all
tic
flynums=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynums=flynums(3:end);
% flynum=["042_h_25_7mg"]
kslim=[];
kalim=[];
flynum=[];
% filenum=extractAfter(extractBefore(flynum,"mg"),"h_");
for tt=1:length(flynums)
    flynum=[flynum,convertCharsToStrings(flynums(tt).name)];

    filenum=extractAfter(extractBefore(flynum(tt),"mg"),"h_");
    leglen=readtable("D:\PaulB\PaulB\Stick insect fits\mean_leg_segment_lengths_by_run_all.csv");
    midlen=sum(table2array(leglen([5*tt-4:5*tt],"mid_mean_mm")))*10^(-3);
    mass=str2double(replace(filenum,"_","."))*10^(-6);
    g=9.81;
    ksmax=50;
    flym=2e-6;
    flyr=1e-3;

    kslim=[kslim, (50*flyr*mass)/(midlen*flym)];
    kalim=[kalim,(50*mass*midlen)/(flym*flyr)];
    % if str2num(extractBefore(flynum(tt),"_h"))<12
    %     continue
    % end
    filenum=extractAfter(extractBefore(flynum(tt),"mg"),"h_");
    load("D:\PaulB\PaulB\fitteddata\"+flynum(tt)+"\stepDataGlobalAligned_v4.mat");
    stepData=stepData(~cellfun(@isempty, stepData));
    stepData2=stepData;
    stepData3=stepData;
    % if tt<29
    %     continue
    % end



     for st = 1:length(stepData)
        if stepData{1,st}.pcttri<=0.25
            continue
        else
                stepFit = stepData{1,st};
                stepFit = fitGSLIP_v2(stepFit,st,mass,midlen,10*kslim(tt),10*kalim(tt)); %
                stepData{1,st} = stepFit;
                % stepFit2 = stepData2{1,st};
                % stepFit2 = fitGSLIP_2(stepFit2,st,mass,midlen,10*kslim(tt),10*kalim(tt));
                % stepData2{1,st} = stepFit2;
                % stepFit3 = stepData3{1,st};
                % stepFit3 = fitGSLIP_3(stepFit3,st,mass,midlen,10*kslim(tt),10*kalim(tt));
                % stepData3{1,st} = stepFit3;
        end
    end
% 
% stepFit = stepData{1,1};
% stepFit=fitARSLIP_Paul(stepFit,1,mass);
% stepData{1,1} = stepFit;

    % 
    mkdir("D:\PaulB\PaulB\fitteddata\"+flynum(tt)+"\fitted")
    save("D:\PaulB\PaulB\fitteddata\"+flynum(tt)+"\fitted\stepFitGlobalGSLIP_New_eq_v1.mat","stepData",'-mat');
% save("D:\PaulB\PaulB\fitteddata\"+flynum(tt)+"\fitted\stepFitGlobalGSLIP_mid_init_con.mat","stepData3",'-mat');
% save("D:\PaulB\PaulB\fitteddata\"+flynum(tt)+"\fitted\stepFitGlobalGSLIP_high_init_con.mat","stepData2",'-mat');
end
elapsedtime=toc
disp([num2str(elapsedtime),"seconds"])
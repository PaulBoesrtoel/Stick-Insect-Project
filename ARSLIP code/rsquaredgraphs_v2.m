clear all, close all
filenums=["29_8";"31_8";"25_7"];
for z=1:length(filenums)
    filenum=filenums(z)
    load("D:\PaulB\PaulB\fitteddata\"+filenum+"\fitted\stepFitGlobalARSLIP_v4.mat");
    f=figure
    hold on
    r2=[]
    Ks=[];
    Ka=[];
    Ro=[];
    Rn=[];
    avgVel=[];
    for i=1:length(stepData)
        try
    
            temp=stepData{1,i};
            results=corrcoef(temp.height,temp.ARSLIP.ysim(:,2));
            r2=[r2, results(1,2)^2];
            Ks=[Ks, stepData{1,i}.ARSLIP.Ks];
            Ka=[Ka, stepData{1,i}.ARSLIP.Ka];
            Ro=[Ro, stepData{1,i}.ARSLIP.R0];
            Rn=[Rn, stepData{1,i}.ARSLIP.Rnat];
            avgVel=[avgVel,temp.avgVel];
    
        end
    end
    subplot(2,2,1)
    scatter(Ka,r2)
    xlabel("Ka (N*m/rad)")
    ylabel("r squared")
    
    subplot(2,2,2)
    scatter(Ks, r2)
    xlabel("Ks (N/m)")
    ylabel("r squared")
    
    subplot(2,2,3)
    scatter(Ro,r2)
    xlabel("R0 (mm)")
    ylabel("r squared")
    
    % subplot(2,2,4)
    % scatter(avgVel,r2)
    % xlabel("Average Velocity (mm/s)")
    % ylabel("r squared")
    % hold off
    
    subplot(2,2,4)
    scatter(Rn,r2)
    xlabel("R Natural (mm)")
    ylabel("r squared")
    hold off
    
    % saveas(f,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+filenum+"\Rsquared_"+filenum+".png")
    psFile="D:\PaulB\PaulB\fitting_graphs\fitgraph\"+filenum+"\"+filenum+"_rsquared_v2.ps"
    pdfFile="D:\PaulB\PaulB\fitting_graphs\fitgraph\"+filenum+"\"+filenum+"_rsquared_v2.pdf"
    print('-dpsc', psFile);
    ps2pdf('psfile',convertStringsToChars(psFile),'pdffile',convertStringsToChars(pdfFile),'gscommand','C:\Program Files\gs\gs10.07.1\bin\gswin64.exe')
end
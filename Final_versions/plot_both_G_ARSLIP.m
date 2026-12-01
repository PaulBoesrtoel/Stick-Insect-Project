close all, clear all
flynums=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynums=flynums(3:end);
% filenums=["29_8";"31_8";"25_7"];
% filenums=["29_8"];
for z=1:length(flynums)
    vrmsear=[];
    hrmsear=[];
    vrmseg=[];
    hrmseg=[];
    trmsear=[];
    trmseg=[];
    flynum=flynums(z).name;
    filenum=extractAfter(extractBefore(convertCharsToStrings(flynum),"mg"),"_h_");
    
    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalGSLIP_v5.mat");
    datum=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalGSLIP_v5.mat");
    step2=datum.stepData;
    datum2=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat");
    ARstep=datum2.stepData
    mkdir("D:\PaulB\PaulB\fitting_graphs\"+flynum)
    psFile="D:\PaulB\PaulB\fitting_graphs\"+flynum+"\"+flynum+"_comp_graphs_v4.ps"
    pdfFile="D:\PaulB\PaulB\fitting_graphs\"+flynum+"\"+flynum+"_comp_graphs_v4.pdf"
    % Create UIFigure
    % fig = uifigure('Name', 'Subplots in UIFigure', 'Position', [100, 100, 800, 600]);
    % 
    % % Create Panels for Subplots
    % panel1 = uipanel(fig, 'Position', [10, 310, 380, 280]);
    % panel2 = uipanel(fig, 'Position', [410, 310, 380, 280]);
    % panel3 = uipanel(fig, 'Position', [10, 10, 380, 280]);
    % panel4 = uipanel(fig, 'Position', [410, 10, 380, 280]);
    % 
    % % Add UIAxes to Panels
    % ax1 = uiaxes(panel1);
    % ax2 = uiaxes(panel2);
    % ax3 = uiaxes(panel3);
    % ax4 = uiaxes(panel4);

    pct2=[];
    pcttri=[];
    for i=1:length(stepData)
    pcttri=[pcttri, stepData{1,i}.pcttri];
    pct2=[pct2,step2{1,i}.pcttri];
    if isfield(stepData{1,i},'GSLIP') & isfield(ARstep{1,i},'ARSLIP')
    vrmseg=[vrmseg,rmse(stepData{1,i}.GSLIP.ysim(:,2),stepData{1,i}.com(:,2))];
    hrmseg=[hrmseg,rmse(stepData{1,i}.GSLIP.ysim(:,1),stepData{1,i}.com(:,1))];
    % trmseg=[trmseg,rmse(stepData{1,i}.GSLIP.ysim,stepData{1,i}.com)];

    vrmsear=[vrmsear,rmse(ARstep{1,i}.ARSLIP.ysim(:,2),ARstep{1,i}.com(:,2))];
    hrmsear=[hrmsear,rmse(ARstep{1,i}.ARSLIP.ysim(:,1),ARstep{1,i}.com(:,1))];
    % trmsear=[trmsear,rmse(ARstep{1,i}.ARSLIP.ysim,ARstep{1,i}.com)];
    else
    vrmseg=[vrmseg,10000];
    hrmseg=[hrmseg,10000];
    % trmseg=[trmseg,10000];

    vrmsear=[vrmsear,1];
    hrmsear=[hrmsear,1];
    % trmsear=[trmsear,1];
    end
    
    
    end
    trmseg=sqrt(vrmseg.^2+hrmseg.^2);
    trmsear=sqrt(vrmsear.^2+hrmsear.^2);
    rmserat=trmseg./trmsear;
    [rmserat,idx3]=sort(rmserat,'descend');
    [pcttri,idx]=sort(pcttri);
    [pct2,idx2]=sort(pct2);
    stepData=stepData(idx3);
    step2=step2(idx3);
    ARstep=ARstep(idx3);
    r2=[];
    filter1cut=0;
    filter2cut=0;
    f=figure;
    for j = 1:length(stepData)
    % for j = 220:220
        
    
            try
                if stepData{1,j}.pcttri<=0.25 %max(vecnorm(stepData{1,j}.GSLIP.ysim-stepData{1,j}.com,2,2))>=2 | 
                    filter1cut=filter1cut+1;
                    continue
                % elseif max(vecnorm(stepData{1,j}.GSLIP.ysim-stepData{1,j}.com,2,2))>=0.5
                % elseif max(vecnorm(stepData{1,j}.GSLIP.ysim-stepData{1,j}.com,2,2))>=0.5
                %     filter2cut=filter2cut+1;
                %     continue
                elseif ~isfield(stepData{1,j},'GSLIP') | ~isfield(ARstep{1,j},'ARSLIP')
                    continue
                else
                toutext=step2{1,j}.toutext;
                APpct = ARstep{1,j}.ARSLIP.APpct;
                tiledlayout(3,1);
                temp=stepData{1,j};
                results=corrcoef(temp.height,temp.GSLIP.ysim(:,2));
                r2=[r2, results(1,2)^2];
                time=stepData{1,j}.time;
                period=time(end)-time(1);
                APpoint=time(1)+APpct/100*period;
                arvel=[];
                arvel2=[];
                for i=1:length(stepData{1,j}.GSLIP.ysim)-1
                    arvel=[arvel, norm(stepData{1,j}.GSLIP.ysim(i+1,:)-stepData{1,j}.GSLIP.ysim(i,:))/(stepData{1,j}.time(i+1)-stepData{1,j}.time(i))];
                    arvel2=[arvel2, norm(ARstep{1,j}.ARSLIP.ysim(i+1,:)-ARstep{1,j}.ARSLIP.ysim(i,:))/(stepData{1,j}.time(i+1)-stepData{1,j}.time(i))];
                end
                dist=vecnorm([stepData{1,j}.com(:,1),stepData{1,j}.height]-[stepData{1,j}.com(1,1),stepData{1,j}.height(1)],2,2);
                distar=vecnorm(stepData{1,j}.GSLIP.ysim-stepData{1,j}.GSLIP.ysim(1,:),2,2);
                distar2=vecnorm(ARstep{1,j}.ARSLIP.ysim-ARstep{1,j}.ARSLIP.ysim(1,:),2,2);
                
                nexttile
                hold on
                plot(time,stepData{1,j}.com(:,2))
                plot(time,stepData{1,j}.GSLIP.ysim(:,2),"red","LineStyle","--")
                plot(time,ARstep{1,j}.ARSLIP.ysim(:,2),'green','LineStyle',"-.")
                xline(APpoint)

                ylabel("Height (mm)")
                if j==48
                    display("48")
                end
                if j == length(pcttri(pcttri<=0.25))+1
                    text(min(toutext),max(stepData{1,j}.com(:,2)),"Number of steps filtered by Tripod Percentage> 0.25: " + num2str(length(pcttri(pcttri<=0.25)) + "/"+ num2str(length(pcttri))))
                end
                if j==length(stepData)
                    text(min(toutext),max(stepData{1,j}.com(:,2)),"Number of steps filtered by Max deviation < 0.5 mm: " + num2str(filter2cut) + "/"+ num2str(length(pcttri)))
                end
            
            
    
    
                legsextstruct=step2{1,j}.legext;
                legsext=[legsextstruct.R1,legsextstruct.R2,legsextstruct.R3,legsextstruct.L1,legsextstruct.L2,legsextstruct.L3];
                legsext=(legsext-1)*(-1);
                legsext(:,1) = legsext(:,1)*1.8125; %R1
                legsext(:,2) = legsext(:,2)*1.5625; %R2
                legsext(:,3) = legsext(:,3)*1.6875; %R3
                legsext(:,4) = legsext(:,4)*1.625; %L1
                legsext(:,5) = legsext(:,5)*1.75; %L2
                legsext(:,6) = legsext(:,6)*1.5; %L3
                legsext=legsext/2;
                legsext(legsext==0)=NaN;
                legsext=legsext-1+min(stepData{1,j}.com(:,2));

                lw = 0.5;
                for k = 1:6
                    % plot(t,legs(j,:),'k','linewidth',lw)
                    plot(toutext,legsext(:,k), 'linewidth',lw,"Color","black")
                end
    
                hold off
                legend("Empirical data","GSLIP","ARSLIP",'','','','','','','','Location','west')
                text(median(toutext),min(stepData{1,j}.com(:,2)),"total rmse ratio: " + num2str(rmserat(j)))
                xlim([min(toutext),max(toutext)]);
                xticks([])
                % ylim([5.25,7]);
                % yticks([4,5.5,7])
                nexttile
                hold on
                plot(time,dist)
                plot(time,distar,"red","LineStyle","--")
                plot(time,distar2,'green','LineStyle',"-.")
                ylabel("distance (mm)")
                xline(APpoint)
                hold off
                xlim([min(toutext),max(toutext)]);
                xticks([])
                text(min(toutext)-.03*min(toutext),max(distar)-.1*(max(distar)-min(distar)),"Ka (10^{-9} Nm/rad): " + num2str(ARstep{1,j}.ARSLIP.Ka), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max(distar)-.366*(max(distar)-min(distar)),"Ks (10^{-3} N/m): " + num2str(ARstep{1,j}.ARSLIP.Ks), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max(distar)-.633*(max(distar)-min(distar)),"Anchor Point (mm): " + num2str(ARstep{1,j}.ARSLIP.AP), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max(distar)-.9*(max(distar)-min(distar)),"R0 (mm):" +num2str(ARstep{1,j}.ARSLIP.R0), 'FontSize',14)
                nexttile
                hold on
                vel3D=stepData{1,j}.vel3D([1:length(arvel)-1]);
                plot(time(1:length(arvel)-1),vel3D)
                plot(time(1:length(arvel)),arvel,"red","LineStyle","--")
                plot(time(1:length(arvel)),arvel2,'green','LineStyle',"-.")
                ylabel("Velocity (mm/s)")
                xlabel("Time (s)")
                xline(APpoint)
                % hold off
                xlim([min(toutext),max(toutext)]);
                xticks([-0.1,0,0.1])
                fullvellist=[arvel,arvel2,vel3D];
                text(min(toutext)-.03*min(toutext),max(fullvellist)-.0*(max(fullvellist)-min(fullvellist)),"Ka (10^{-9} Nm/rad): " + num2str(stepData{1,j}.GSLIP.Ka), 'FontSize',12)
                text(min(toutext)-.03*min(toutext),max(fullvellist)-.24*(max(fullvellist)-min(fullvellist)),"Ks (10^{-3} N/m): " + num2str(stepData{1,j}.GSLIP.Ks), 'FontSize',12)
                text(min(toutext)-.03*min(toutext),max(fullvellist)-.46*(max(fullvellist)-min(fullvellist)),"Kc (10^{-6} N/rad): " + num2str(stepData{1,j}.GSLIP.Kc), 'FontSize',12)
                text(min(toutext)-.03*min(toutext),max(fullvellist)-.68*(max(fullvellist)-min(fullvellist)),"Anchor Point (mm): " + num2str(stepData{1,j}.GSLIP.AP), 'FontSize',12)
                text(min(toutext)-.03*min(toutext),max(fullvellist)-.9*(max(fullvellist)-min(fullvellist)),"Req (mm):" +num2str(stepData{1,j}.GSLIP.Req), 'FontSize',12)
                % exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\onefitGSLIP.pdf')
                set(gcf,'visible','off')
                % f.Position(3:4)=[150,450]
                % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\25_7\trial"+num2str(j)+"Aligned.png")
                % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\singlefit.png")
                % Save to PostScript file
                if j == length(pcttri(pcttri<=0.25))+1
                % First figure: create new file
                hold off
                print('-dpsc', psFile,'-r300', '-fillpage');
                else
                % Subsequent figures: append to existing file
                hold off
                print('-dpsc', psFile, '-append','-r300', '-fillpage');
                end
                close all
            end
        end
    close all

    
    end

    ps2pdf('psfile',convertStringsToChars(psFile),'pdffile',convertStringsToChars(pdfFile),'gscommand','C:\Program Files\gs\gs10.07.1\bin\gswin64.exe')
end
disp(filter1cut)
disp(filter2cut)
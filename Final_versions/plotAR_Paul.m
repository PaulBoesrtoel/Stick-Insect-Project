close all, clear all
flynums=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynums=flynums(3:end);
% filenums=["29_8";"31_8";"25_7"];
% filenums=["29_8"];
for z=1:1%length(flynums)
    flynum=flynums(z).name;
    filenum=extractAfter(extractBefore(convertCharsToStrings(flynum),"mg"),"_h_");

    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat");
    datum=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat");
    step2=datum.stepData;
    mkdir("D:\PaulB\PaulB\fitting_graphs\"+flynum)
    psFile="D:\PaulB\PaulB\fitting_graphs\"+flynum+"\"+flynum+"_multigraph_v12.ps"
    pdfFile="D:\PaulB\PaulB\fitting_graphs\"+flynum+"\"+flynum+"_multigraph_v12.pdf"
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
    
    
    
    end
    [pcttri,idx]=sort(pcttri);
    [pct2,idx2]=sort(pct2);
    stepData=stepData(idx);
    step2=step2(idx2);
    r2=[];
    filter1cut=0;
    filter2cut=0;
    f=figure;
    for j = 1:length(stepData)
    % for j = 220:220
        
    
            try
                if stepData{1,j}.pcttri<=0.25 %max(vecnorm(stepData{1,j}.ARSLIP.ysim-stepData{1,j}.com,2,2))>=2 | 
                    filter1cut=filter1cut+1;
                    continue
                elseif max(vecnorm(stepData{1,j}.ARSLIP.ysim-stepData{1,j}.com,2,2))>=0.5
                    filter2cut=filter2cut+1;
                    continue
                else
                toutext=step2{1,j}.toutext;

                tiledlayout(3,1);
                temp=stepData{1,j};
                results=corrcoef(temp.height,temp.ARSLIP.ysim(:,2));
                r2=[r2, results(1,2)^2];
                time=stepData{1,j}.time;
                arvel=[];
                for i=1:length(stepData{1,j}.ARSLIP.ysim)-1
                    arvel=[arvel, norm(stepData{1,j}.ARSLIP.ysim(i+1,:)-stepData{1,j}.ARSLIP.ysim(i,:))/(stepData{1,j}.time(i+1)-stepData{1,j}.time(i))];
                end
                dist=vecnorm([stepData{1,j}.com(:,1),stepData{1,j}.height]-[stepData{1,j}.com(1,1),stepData{1,j}.height(1)],2,2);
                distar=vecnorm(stepData{1,j}.ARSLIP.ysim-stepData{1,j}.ARSLIP.ysim(1,:),2,2);
                
                nexttile
                hold on
                plot(time,stepData{1,j}.com(:,2))
                plot(time,stepData{1,j}.ARSLIP.ysim(:,2),"red","LineStyle","--")
                ylabel("Height (mm)")
                if j==48
                    display("48")
                end
                % if j == length(pcttri(pcttri<=0.25))+1
                %     text(min(toutext),max(stepData{1,j}.com(:,2)),"Number of steps filtered by Tripod Percentage> 0.25: " + num2str(length(pcttri(pcttri<=0.25)) + "/"+ num2str(length(pcttri))))
                % end
                % if j==length(stepData)
                %     text(min(toutext),max(stepData{1,j}.com(:,2)),"Number of steps filtered by Max deviation < 0.5 mm: " + num2str(filter2cut) + "/"+ num2str(length(pcttri)))
                % end
            
            
    
    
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
                xlim([min(toutext),max(toutext)]);
                xticks([])
                % ylim([5.25,7]);
                % yticks([4,5.5,7])
                nexttile
                hold on
                plot(time,dist)
                plot(time,distar,"red","LineStyle","--")
                ylabel("distance (mm)")
                hold off
                xlim([min(toutext),max(toutext)]);
                xticks([])
                nexttile
                hold on
                vel3D=stepData{1,j}.vel3D([1:length(arvel)-1]);
                plot(time(1:length(arvel)-1),vel3D)
                plot(time(1:length(arvel)),arvel,"red","LineStyle","--")
                ylabel("Velocity (mm/s)")
                xlabel("Time (s)")
                % hold off
                xlim([min(toutext),max(toutext)]);
                xticks([-0.1,0,0.1])
                % text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.1*(max([arvel,vel3D])-min([arvel,vel3D])),"Ka (10^{-9} Nm/rad): " + num2str(stepData{1,j}.ARSLIP.Ka), 'FontSize',14)
                % text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.366*(max([arvel,vel3D])-min([arvel,vel3D])),"Ks (10^{-3} N/m): " + num2str(stepData{1,j}.ARSLIP.Ks), 'FontSize',14)
                % text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.633*(max([arvel,vel3D])-min([arvel,vel3D])),"r^2:" +num2str(r2(end)), 'FontSize',14)
                % text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.9*(max([arvel,vel3D])-min([arvel,vel3D])),"R_0 (mm): " + num2str(stepData{1,j}.ARSLIP.R0), 'FontSize',14)
                
                set(gcf,'visible','off')
                % continue
                exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\onefit_resize.pdf')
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
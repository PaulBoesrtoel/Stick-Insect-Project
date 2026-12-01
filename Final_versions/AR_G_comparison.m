close all, clear all
% load("D:\PaulB\PaulB\Stick insect fits\Code from Chun et. al. 2021\Data\StepData\proper_fit\StepData2.mat");
% filenums=["29_8";"31_8";"25_7"];
% filenums=["25_7"]
flynumid=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynumid=flynumid(3:end);
compgraphs=0;
            count=0;
Ks=[];
Ka=[];
Ks2=[];
Ka2=[];
kc=[];
Ro=[];
Omega=[];
Rnat=[];
Req=[];
Gammas=[];
Gammaa=[];
avgVel=[];
valid=[];
expR0=[];
lproj=[];
lvec=[];
Rhat=[];
L=[];
LR=[];
FM=[];
MH=[];
FMdist=[];
MHdist=[];
globga=[];
globgs=[];
vrmsear=[];
hrmsear=[];
vrmseg=[];
hrmseg=[];
trmsear=[];
trmseg=[];
% for z=1:length(filenums)
%     filenum=filenums(z)
for z=1:35%length(flynumid)
    flynum=flynumid(z).name;
    filenum=extractAfter(extractBefore(flynum,"mg"),"h_");
    % Ks=[]; %comment these out for global graphs
    % Ka=[];
    % Ro=[];
    % Omega=[];
    % Rnat=[];
    % Gammas=[];
    % Gammaa=[];
    % avgVel=[];
    % valid=[];
    % expR0=[];
    % lproj=[];
    % lvec=[];
    % Rhat=[];
    % L=[];
    % LR=[];
    % FM=[];
    % MH=[];
    % FMdist=[];
    % MHdist=[];
    % vrmsear=[];
    % hrmsear=[];
    % vrmseg=[];
    % hrmseg=[];
    % trmsear=[];
    % trmseg=[];
    % Ks2=[];
    % Ka2=[]; 
    % Req=[];
    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat")
    data2=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalGSLIP_v3.mat");
    % data2=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v6.mat");
    gstep=data2.stepData;
    % step1=load("D:\PaulB\PaulB\fitteddata\"+filenum+"\stepDataGlobalAligned_test_v3.mat")
    for j = 1:length(stepData)
        close all

            % if stepData{1,j}.pcttri<=0.25 | max(abs(vecnorm(stepData{1,j}.ARSLIP.ysim-stepData{1,j}.com,2,2)))>=.20*max(abs(vecnorm(stepData{1,j}.com,2,2))) 
            %     continue
            % elseif max(abs(vecnorm(gstep{1,j}.GSLIP.ysim-gstep{1,j}.com,2,2)))>=.20*max(abs(vecnorm(gstep{1,j}.com,2,2))) 
            %     continue
            if ~isfield(stepData{1,j},'ARSLIP') | ~isfield(gstep{1,j},'GSLIP') 
                continue
            else
            diff=stepData{1,j}.com-stepData{1,j}.ARSLIP.ysim;
            Ks=[Ks, stepData{1,j}.ARSLIP.Ks];
            Ka=[Ka, stepData{1,j}.ARSLIP.Ka];
            Ks2=[Ks2,gstep{1,j}.GSLIP.Ks];
            Ka2=[Ka2,gstep{1,j}.GSLIP.Ka];
            if abs(gstep{1,j}.GSLIP.Ks-7.147)<0.1
                1+1;
            end
            kc=[kc,gstep{1,j}.GSLIP.Kc];
            Ro=[Ro, stepData{1,j}.ARSLIP.R0];
            Req=[Req,gstep{1,j}.GSLIP.Req];
            Omega=[Omega, stepData{1,j}.ARSLIP.omega];
            Rnat=[Rnat, stepData{1,j}.ARSLIP.Rnat];
            Gammas=[Gammas,Ks(end)*10^(-3)*Rnat(end)*10^(-3)*(1/(9807e-3*25.7e-6))];
            Gammaa=[Gammaa,Ka(end)*10^(-9)*(1/(Rnat(end)*10^(-3)*9807e-3*25.7e-6))];
            avgVel=[avgVel,stepData{1,j}.avgVel];
            expR0=[expR0,max(stepData{1,j}.height)];
            step2=stepData{1,j};
            % Rhat=[Rhat; step2.com_raw(end,:)-step2.com_raw(1,:)]; %SWITCH BACK TO com_raw FOR INSECTS
            Rhat=[Rhat; step2.com_raw(end,[1:2])-step2.com_raw(1,[1:2])]; %SWITCH BACK TO com_raw FOR INSECTS
            % % step2.rawleg=step2.leg.rawLegPos;
            vrmsear=[vrmsear,rmse(stepData{1,j}.ARSLIP.ysim(:,2),stepData{1,j}.com(:,2))];
            hrmsear=[hrmsear,rmse(stepData{1,j}.ARSLIP.ysim(:,1),stepData{1,j}.com(:,1))];
            % trmsear=[trmsear,rmse(stepData{1,j}.ARSLIP.ysim,stepData{1,j}.com)];

            vrmseg=[vrmseg,rmse(gstep{1,j}.GSLIP.ysim(:,2),gstep{1,j}.com(:,2))];
            hrmseg=[hrmseg,rmse(gstep{1,j}.GSLIP.ysim(:,1),gstep{1,j}.com(:,1))];
            % trmseg=[trmseg,rmse(gstep{1,j}.GSLIP.ysim,stepData{1,j}.com)];
            if length(vrmseg)==2600
                1+1;
            end

            if stepData{1,j}.leg.R1(1)==0
                %lvec=[lvec; step2.rawleg.R1(1,:)-step2.rawleg.R3(1,:)];
                lvec=[lvec; step2.rawleg.R1(1,[1:2])-step2.rawleg.R3(1,[1:2])];
                lproj=[lproj;(dot(lvec(end,:),Rhat(end,:))/(norm(Rhat(end,:))^2))*Rhat(end,:)];
                FM=[FM; (step2.rawleg.R1(1,:)-step2.rawleg.L2(1,:))];
                MH=[MH; (step2.rawleg.L2(1,:)-step2.rawleg.R3(1,:))];
            elseif stepData{1,j}.leg.L1(1)==0
                % lvec=[lvec; step2.rawleg.L1(1,:)-step2.rawleg.L3(1,:)];
                lvec=[lvec; step2.rawleg.L1(1,[1:2])-step2.rawleg.L3(1,[1:2])];
                lproj=[lproj;(dot(lvec(end,:),Rhat(end,:))/(norm(Rhat(end,:))^2))*Rhat(end,:)];
                FM=[FM; (step2.rawleg.L1(1,:)-step2.rawleg.R2(1,:))];
                MH=[MH; (step2.rawleg.R2(1,:)-step2.rawleg.L3(1,:))];
            else
                display("something weird happened")
            end
            L=[L,vecnorm(lproj(end,:),2,2)/2];
            LR=[LR, L(end)/Ro(end)];
            % FMdist=[FMdist;(dot(FM(end,:),Rhat(end,:))/dot(Rhat(end,:),Rhat(end,:)))*Rhat(end,:)];
            % MHdist=[MHdist;(dot(MH(end,:),Rhat(end,:))/dot(Rhat(end,:),Rhat(end,:)))*Rhat(end,:)];
            FMdist=[FMdist;(dot(FM(end,[1:2]),Rhat(end,:))/dot(Rhat(end,:),Rhat(end,:)))*Rhat(end,:)];
            MHdist=[MHdist;(dot(MH(end,[1:2]),Rhat(end,:))/dot(Rhat(end,:),Rhat(end,:)))*Rhat(end,:)];
            % mkdir(['D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\examplefits\' flynum])
            if 1==0%vrmsear(end)/vrmseg(end)>12 & compgraphs==1
                toutext=gstep{1,j}.toutext;
                figure
                % tiledlayout(3,1);
                subplot(3,1,1)
                temp=gstep{1,j};
                results=corrcoef(temp.height,temp.GSLIP.ysim(:,2));
                time=gstep{1,j}.time;
                arvel=[];
                for i=1:length(gstep{1,j}.GSLIP.ysim)-1
                    arvel=[arvel, norm(gstep{1,j}.GSLIP.ysim(i+1,:)-gstep{1,j}.GSLIP.ysim(i,:))/(gstep{1,j}.time(i+1)-gstep{1,j}.time(i))];
                end
                dist=vecnorm([gstep{1,j}.com(:,1),gstep{1,j}.height]-[gstep{1,j}.com(1,1),gstep{1,j}.height(1)],2,2);
                distar=vecnorm(gstep{1,j}.ARSLIP.ysim-gstep{1,j}.ARSLIP.ysim(1,:),2,2);
                

                hold on
                plot(time,gstep{1,j}.com(:,2))
                plot(time,gstep{1,j}.GSLIP.ysim(:,2),"red","LineStyle","--")
                text(min(toutext)-.03*min(toutext),max(gstep{1,j}.com(:,2))-0.5*(max(gstep{1,j}.com(:,2))-min(gstep{1,j}.com(:,2))),"rmse: " + num2str(vrmseg(end)), 'FontSize',14)
                ylabel("Height (mm)")
                if j==48
                    display("48")
                end


                legsextstruct=gstep{1,j}.legext;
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
                legsext=legsext-1+min(gstep{1,j}.com(:,2));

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
                subplot(3,1,2)
                hold on
                plot(time,dist)
                plot(time,distar,"red","LineStyle","--")
                ylabel("distance (mm)")
                hold off
                xlim([min(toutext),max(toutext)]);
                xticks([])
                subplot(3,1,3)
                hold on
                vel3D=gstep{1,j}.vel3D([1:length(arvel)-1]);
                plot(time(1:length(arvel)-1),vel3D)
                plot(time(1:length(arvel)),arvel,"red","LineStyle","--")
                ylabel("Velocity (mm/s)")
                xlabel("Time (s)")
                % hold off
                xlim([min(toutext),max(toutext)]);
                xticks([-0.1,0,0.1])
                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-0*(max([arvel,vel3D])-min([arvel,vel3D])),"Ka (10^{-9} Nm/rad): " + num2str(gstep{1,j}.GSLIP.Ka), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.3*(max([arvel,vel3D])-min([arvel,vel3D])),"Ks (10^{-3} N/m): " + num2str(gstep{1,j}.GSLIP.Ks), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.7*(max([arvel,vel3D])-min([arvel,vel3D])),"R_{eq}:" +num2str(gstep{1,j}.GSLIP.Req), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-1*(max([arvel,vel3D])-min([arvel,vel3D])),"Kc: (10^{-6} N/rad)" + num2str(gstep{1,j}.GSLIP.Kc), 'FontSize',14)
                % exportgraphics(gcf,['D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\examplefits\' flynum '\GSLIP_Step_'  num2str(j)  '.pdf'], 'ContentType', 'vector')

                toutext=stepData{1,j}.toutext;


                temp=stepData{1,j};
                results=corrcoef(temp.height,temp.ARSLIP.ysim(:,2));
                time=stepData{1,j}.time;
                arvel=[];
                for i=1:length(stepData{1,j}.ARSLIP.ysim)-1
                    arvel=[arvel, norm(stepData{1,j}.ARSLIP.ysim(i+1,:)-stepData{1,j}.ARSLIP.ysim(i,:))/(stepData{1,j}.time(i+1)-stepData{1,j}.time(i))];
                end
                dist=vecnorm([stepData{1,j}.com(:,1),stepData{1,j}.height]-[stepData{1,j}.com(1,1),stepData{1,j}.height(1)],2,2);
                distar=vecnorm(stepData{1,j}.ARSLIP.ysim-stepData{1,j}.ARSLIP.ysim(1,:),2,2);
                f=figure;
                subplot(3,1,1)
                hold on
                plot(time,stepData{1,j}.com(:,2))
                plot(time,stepData{1,j}.ARSLIP.ysim(:,2),"red","LineStyle","--")
                                text(min(toutext)-.03*min(toutext),max(stepData{1,j}.com(:,2))-0.5*(max(stepData{1,j}.com(:,2))-min(stepData{1,j}.com(:,2))),"rmse: " + num2str(vrmsear(end)), 'FontSize',14)
                ylabel("Height (mm)")
                if j==48
                    display("48")
                end


                legsextstruct=stepData{1,j}.legext;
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
                subplot(3,1,2)
                hold on
                plot(time,dist)
                plot(time,distar,"red","LineStyle","--")
                ylabel("distance (mm)")
                hold off
                xlim([min(toutext),max(toutext)]);
                xticks([])
                subplot(3,1,3)
                hold on
                vel3D=stepData{1,j}.vel3D([1:length(arvel)-1]);
                plot(time(1:length(arvel)-1),vel3D)
                plot(time(1:length(arvel)),arvel,"red","LineStyle","--")
                ylabel("Velocity (mm/s)")
                xlabel("Time (s)")
                % hold off
                xlim([min(toutext),max(toutext)]);
                xticks([-0.1,0,0.1])
                                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-0*(max([arvel,vel3D])-min([arvel,vel3D])),"Ka (10^{-9} Nm/rad): " + num2str(stepData{1,j}.ARSLIP.Ka), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.3*(max([arvel,vel3D])-min([arvel,vel3D])),"Ks (10^{-3} N/m): " + num2str(stepData{1,j}.ARSLIP.Ks), 'FontSize',14)
                text(min(toutext)-.03*min(toutext),max([arvel,vel3D])-.7*(max([arvel,vel3D])-min([arvel,vel3D])),"R_0:" +num2str(stepData{1,j}.ARSLIP.R0), 'FontSize',14)
                count=count+1;
                % exportgraphics(gcf,['D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\examplefits\' flynum '\ARSLIP_Step_'  num2str(j)  '.pdf'], 'ContentType', 'vector')


                end




            end


    end
    % FMdist=vecnorm(FMdist,2,2);
    % MHdist=vecnorm(MHdist,2,2);
    % L=L; %/1000 FOR FLIES
    % FMdist=FMdist;
    % MHdist=MHdist;
end %comment this out for individual graphs. Leave uncommented for overall graphs
    FMdist=vecnorm(FMdist,2,2);
    MHdist=vecnorm(MHdist,2,2);
    trmsear=sqrt(vrmsear.^2+hrmsear.^2);
    trmseg=sqrt(vrmseg.^2+hrmseg.^2);

% kccont=abs(kc./sqrt(Ka2.*Ks2));
% 
% figure
% scatter(kccont,trmsear./trmseg)
% set(gca, 'YScale', 'log')
% set(gca, 'XScale', 'log')
% xlabel("non-dimensional k_c contribution")
% ylabel("rmse ratio (ARSLIP/GSLIP)")
% exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\kc_comp_Reqfits_v2.pdf', 'ContentType', 'vector')

    X=rand([1,length(Ka)]);
    figure
    subplot(1,2,1)
    hold on
    scatter(X+1,hrmsear)
    scatter(X+3,hrmseg)
    ax=gca;
    set(ax,'XColor',"None")
    set(gca, 'YScale', 'log')
    ylabel('horizontal rmse (mm)')
    % ylim([0,0.4])
    title("medians:  " +num2str(round(median(hrmsear),4))+ "  "+ num2str(round(median(hrmseg),4)))
    % xlabel("ARSLIP     GSLIP")

    hold off
    subplot(1,2,2)
    scatter(X+1,vrmsear)
    hold on
    scatter(X+3,vrmseg)
    ax=gca;
    set(ax,'XColor',"None")
    set(gca, 'YScale', 'log')
    ylabel('vertical rmse (mm)')
    % ylim([0,0.4])
    title("medians:  " +num2str(round(median(vrmsear),4))+ "  "+num2str(round(median(vrmseg),4)))
    % exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\final_overall_rmse_v2.pdf', 'ContentType', 'vector')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\"+flynum+"\rmse_v2.pdf")
    
    f=figure;
    subplot(1,2,1)
    scatter(Ks/10,Ks2/10,'black')
    hold on
    plot(Ks/10,Ks/10,'Color',[0.7,0.7,0.7])
    ylabel("ARSLIP higher bound k_s (10^-2 N/m)")
    xlabel("ARSLIP k_s (10^-3 N/m)")
    hold off

    subplot(1,2,2)
    scatter(Ka/1000,Ka2/1000,'black')
    hold on
    plot(Ka/1000,Ka/1000,'Color',[0.7,0.7,0.7])
    hold off
    ylabel("ARSLIP higher bound k_a (10^-6 Nm/rad)")
    xlabel("ARSLIP k_a (10^-6 Nm/rad)")
    f.Position(3:4)=[1000,450];
    % exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\k_comp_GSLIP_v2.pdf', 'ContentType', 'vector')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\"+flynum+"\k_comp_GSLIP_v2.png")

    f=figure;
    % tiledlayout('horizontal')
    size=10
    X=rand([1,length(Ka)]);
    


    % nexttile
    subplot(1,4,1)
    scatter(X,Ka2/1000,size,'black')
    hold on
    yline(median(Ka/1000),'blue','LineWidth',3)
    title("Ka: Median="+num2str(median(Ka)/1000))
    ylabel('10^{-6} Nm/rad')
    ax=gca;
    set(ax,'XColor',"None")
    hold off

    hold on
    subplot(1,4,2)
    % nexttile
    scatter(X,Ks2/10,size,'black')
    yline(median(Ks/10),'blue','LineWidth',3)
    title("Ks: Median="+num2str(median(Ks)/10))
    ylabel('10^{-2} N/m')
    ax=gca;
    set(ax,'XColor',"None")
    hold off

    % hold on
    % % nexttile
    % subplot(1,4,1)
    % scatter(X,Gammaa,size,'black')
    % yline(median(Gammaa),'blue','LineWidth',3)
    % title("\gamma_a: Median="+num2str(median(Gammaa)))
    % ax=gca;
    % set(ax,'XColor',"None")
    % hold off
    % 
    % hold on
    % subplot(1,4,2)
    % % nexttile
    % scatter(X,Gammas,size,'black')
    % yline(median(Gammas),'blue','LineWidth',3)
    % title("\gamma_s: Median="+num2str(median(Gammas)))
    % ax=gca;
    % set(ax,'XColor',"None")
    % hold off

    hold on
    subplot(1,4,3)
    % nexttile
    scatter(X,Omega, size,'black')
    yline(median(Omega),'blue','LineWidth',3)
    title("\omega: Median="+num2str(median(Omega)))
    ylabel("rad/s")
    ax=gca;
    set(ax,'XColor',"None")
    hold off

    hold on
    subplot(1,4,4)
    % nexttile
    scatter(X,Ro, size,'black')
    yline(median(Ro),'blue','LineWidth',3)
    title("R_{0}: Median="+num2str(median(Ro)))
    ylabel("mm")
    hold off
    ax=gca;
    set(ax,'XColor',"None")
    f.Position(3:4)=[500,600];

    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\"+flynum+"\"+flynum+"_fit_params_overall_v10.png")
    % exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\final_overall_params_v2.pdf', 'ContentType', 'vector')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\"+flynum+"\gammas_"+flynum+"_fit_params_overall_v9.png")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\global_gamma_fit_params_overall.png")
    f=figure;
    subplot(1,3,1)
    scatter(vrmsear,vrmseg,'black')
    xlabel("ARSLIP vertical rmse (mm)")
    ylabel("GSLIP vertical rmse (mm)")
    hold on
    plot(vrmsear,vrmsear,'Color',[0.7,0.7,0.7],'LineWidth',2)
    hold off
    xlim([10e-5,10e1])
    ylim([10e-5,10e1])
    set(gca, 'YScale', 'log')
    set(gca, 'XScale', 'log')
    subplot(1,3,2)
    scatter(hrmsear,hrmseg,'black')
    xlabel("ARSLIP horizontal rmse (mm)")
    ylabel("GSLIP horizontal rmse (mm)")
    hold on
    plot(hrmsear,hrmsear,'Color',[0.7,0.7,0.7],'LineWidth',2)
    hold off
    xlim([10e-5,10e1])
    ylim([10e-5,10e1])
    set(gca, 'YScale', 'log')
    set(gca, 'XScale', 'log')
    subplot(1,3,3)
    scatter(sqrt(hrmsear.^2+vrmsear.^2),sqrt(hrmseg.^2+vrmseg.^2),'black')
    xlabel("ARSLIP total rmse (mm)")
    ylabel("GSLIP total rmse (mm)")
    hold on
    plot(sqrt(hrmsear.^2+vrmsear.^2),sqrt(hrmsear.^2+vrmsear.^2),'Color',[0.7,0.7,0.7],'LineWidth',2)
    hold off
    xlim([10e-5,10e1])
    ylim([10e-5,10e1])
    set(gca, 'YScale', 'log')
    set(gca, 'XScale', 'log')
    f.Position(3:4)=[1500,450];


    % exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\rmse_comps_v3.pdf', 'ContentType', 'vector')
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\rmse_comps_G_true_v1.png")
% end %leave commented for overall graphs, uncomment for individual graphs


close all, clear all
% load("D:\PaulB\PaulB\Stick insect fits\Code from Chun et. al. 2021\Data\StepData\proper_fit\StepData2.mat");
% filenums=["29_8";"31_8";"25_7"];
% filenums=["25_7"]
flynumid=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynumid=flynumid(3:end);
Req=[];
Ks=[];
Ka=[];
Ro=[];
Omega=[];
Rnat=[];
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
AP=[];
gAP=[];
% for z=1:length(filenums)
%     filenum=filenums(z)
for z=1:5%length(flynumid)
    flynum=flynumid(z).name;
    filenum=extractAfter(extractBefore(flynum,"mg"),"h_");
    mass=str2num(strrep(filenum,'_','.'))*10^(-6);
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
    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat")
    data2=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalGSLIP_v3.mat");
    gstep=data2.stepData;
    % step1=load("D:\PaulB\PaulB\fitteddata\"+filenum+"\stepDataGlobalAligned_test_v3.mat")
    for j = 1:length(stepData)
        close all
        % try
            if stepData{1,j}.pcttri<=0.25 | ~isfield(stepData{1,j},'ARSLIP') | ~isfield(gstep{1,j},'GSLIP') %| max(vecnorm(stepData{1,j}.ARSLIP.ysim-stepData{1,j}.com,2,2))>=0.5 | max(vecnorm(gstep{1,j}.GSLIP.ysim-stepData{1,j}.com,2,2))>=0.5
                continue
            else
                if gstep{1,j}.GSLIP.Ks<0.1
                    1+1;
                end
            appct=stepData{1,j}.ARSLIP.APpct;
            apx=round(appct/100*length(stepData{1,j}.height),0);
            if apx<=0 | stepData{1,j}.ARSLIP.APpct>100
                AP=[AP,NaN];
            else
                AP=[AP,stepData{1,j}.height(apx)];
            end
            appct=gstep{1,j}.GSLIP.APpct;
            apx=round(appct/100*length(gstep{1,j}.height),0);
            if apx<=0 | gstep{1,j}.GSLIP.APpct>100
                gAP=[gAP,NaN];
            else
                gAP=[gAP,gstep{1,j}.height(apx)];
            end

            diff=stepData{1,j}.com-stepData{1,j}.ARSLIP.ysim;
            Ks=[Ks, stepData{1,j}.ARSLIP.Ks];
            Ka=[Ka, stepData{1,j}.ARSLIP.Ka];
            Rnat=[Rnat, stepData{1,j}.ARSLIP.Rnat];
            % Ks=[Ks, gstep{1,j}.GSLIP.Ks];
            % Ka=[Ka, gstep{1,j}.GSLIP.Ka];
            % Rnat=[Rnat, gstep{1,j}.GSLIP.Rnat];
            Ro=[Ro, stepData{1,j}.ARSLIP.R0];
            Req=[Req,gstep{1,j}.GSLIP.Req];
            Omega=[Omega, stepData{1,j}.ARSLIP.omega];

            Gammas=[Gammas,Ks(end)*10^(-3)*Rnat(end)*10^(-3)*(1/(9807e-3*mass))];
            Gammaa=[Gammaa,Ka(end)*10^(-9)*(1/(Rnat(end)*10^(-3)*9807e-3*mass))];
            avgVel=[avgVel,stepData{1,j}.avgVel];
            expR0=[expR0,max(stepData{1,j}.height)];
            step2=stepData{1,j};
            % Rhat=[Rhat; step2.com_raw(end,:)-step2.com_raw(1,:)]; %SWITCH BACK TO com_raw FOR INSECTS
            Rhat=[Rhat; step2.com_raw(end,[1:2])-step2.com_raw(1,[1:2])]; %SWITCH BACK TO com_raw FOR INSECTS
            % % step2.rawleg=step2.leg.rawLegPos;
            vrmsear=[vrmsear,rmse(stepData{1,j}.ARSLIP.ysim(:,2),stepData{1,j}.com(:,2))];
            hrmsear=[hrmsear,rmse(stepData{1,j}.ARSLIP.ysim(:,1),stepData{1,j}.com(:,1))];
            if isfield(gstep{1,j},'GSLIP')
            vrmseg=[vrmseg,rmse(gstep{1,j}.GSLIP.ysim(:,2),gstep{1,j}.com(:,2))];
            hrmseg=[hrmseg,rmse(gstep{1,j}.GSLIP.ysim(:,1),gstep{1,j}.com(:,1))];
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
            end

        % end
    end
    % FMdist=vecnorm(FMdist,2,2);
    % MHdist=vecnorm(MHdist,2,2);
    % L=L; %/1000 FOR FLIES
    % FMdist=FMdist;
    % MHdist=MHdist;
end %comment this out for individual graphs. Leave uncommented for overall graphs
    FMdist=vecnorm(FMdist,2,2);
    MHdist=vecnorm(MHdist,2,2);
% plots for gamma_0
[results,pval]=moodsMedianTest([gAP(~isnan(gAP))./Rnat(~isnan(gAP)),1-1./Gammas(~isnan(gAP))],[zeros(1,length(gAP(~isnan(gAP))))+1,zeros(1,length(gAP(~isnan(gAP))))+2])

%%
[results,pval]=moodsMedianTest([Gammaa,0.74-Gammaa],[zeros(1,length(Gammaa(~isnan(Gammaa))))+1,zeros(1,length(Gammaa(~isnan(Gammaa))))+2])
%%

figure
scatter(expR0./Rnat,1-1./Gammas,'black')
xlabel("(experimental) R_0/R_{nat}")
ylabel("\gamma_0")
hold on
plot(expR0./Rnat,expR0./Rnat,'Color',[0.7,0.7,0.7],'LineWidth',2)
hold off
ylim([0,1])
[b,stats]=robustfit(expR0./Rnat,1-1./Gammas);
text(min(gAP./Rnat),max(1-1./Gammas(Gammas>0.2)),[num2str(b(1)) ' + ' num2str(b(2)) 'x'])
% exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\exp_gamma0.pdf', 'ContentType', 'vector')



    % %This is just because trial 6 is strange in my case
    % disclist=[];
    % for n=1:length(Ks)
    %     if Ks(n)-10*median(Ks)>0
    %         disclist=[disclist,n];
    %     end
    %     if Ks(n)-median(Ks)/10<0
    %         disclist=[disclist,n];
    %     end
    %     if Ka(n)-10*median(Ka)>0
    %         disclist=[disclist,n];
    %     end
    %     if Ka(n)-median(Ka)/10<0
    %         disclist=[disclist,n];
    %     endtitle
    % end
    % disclist=unique(disclist);
    % 
    % Ks(disclist)=[];
    % Ka(disclist)=[];
    % Ro(disclist)=[];
    % Omega(disclist)=[];
    % Gammas(disclist)=[];
    % Gammaa(disclist)=[];
    % Rnat(disclist)=[];
    % X=rand([1,length(Ka)]);
    % figure
    % subplot(1,2,1)
    % hold on
    % scatter(X+1,hrmsear)
    % scatter(X+3,hrmseg)
    % ax=gca;
    % set(ax,'XColor',"None")
    % ylabel('horizontal rmse (mm)')
    % ylim([0,0.4])
    % title("medians:  " +num2str(round(median(hrmsear),4))+ "  "+ num2str(round(median(hrmseg),4)))
    % xlabel("ARSLIP     GSLIP")
    % 
    % hold off
    % subplot(1,2,2)
    % scatter(X+1,vrmsear)
    % hold on
    % scatter(X+3,vrmseg)
    % ax=gca;
    % set(ax,'XColor',"None")
    % ylabel('vertical rmse (mm)')
    % ylim([0,0.4])
    % title("medians:  " +num2str(round(median(vrmsear),4))+ "  "+num2str(round(median(vrmseg),4)))
    % exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\final_overall_rmse.pdf', 'ContentType', 'vector')


    f=figure;
    % tiledlayout('horizontal')
    size=10
    X=rand([1,length(Ka)]);
    


    % nexttile
    subplot(1,4,1)
    scatter(X,Ka/1000,size,'black')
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
    scatter(X,Ks/10,size,'black')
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

    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\"+flynum+"_fit_params_overall_v9.png")
    exportgraphics(gcf,'D:\PaulB\PaulB\fitting_graphs\FinalFigureGraphs\final_overall_params_ARSLIP.pdf', 'ContentType', 'vector')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\gammas_"+flynum+"_fit_params_overall_v9.png")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\global_gamma_fit_params_overall.png")
    % 
    f=figure;
    tiledlayout('horizontal')
    nexttile
    % subplot(1,3,1)
    scatter(avgVel,Ka/1000,size,'filled','black')
    hold on
    ylabel('K_a (10^{-6} Nm/rad)','FontSize',14)
    xlabel("Average Speed (mm/s)",'FontSize',14)
    temp=corrcoef(avgVel,Ka/1000);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,Ka/1000);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;

    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    hold off
    
    nexttile
    % subplot(1,3,2)
    scatter(avgVel,Ks/10,size,'filled','black')
    hold on
    temp=corrcoef(avgVel,Ks/10);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,Ks/10);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    ylabel('K_s (10^{-2} N/m)','FontSize',14)
    xlabel("Average Speed (mm/s)",'FontSize',14)
    
    hold off
    nexttile
    % subplot(1,3,3)
    scatter(avgVel,Omega.*Ro, size,'filled','black')
    hold on
    temp=corrcoef(avgVel,Omega.*Ro);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,Omega.*Ro);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    plot(avgVel,avgVel,"red","LineStyle","--")
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    ylabel("Initial speed m/s",'FontSize',14)
    xlabel("Average Speed (mm/s)",'FontSize',14)
    
    hold off
    f.Position(3:4) = [1500, 400]; % Width x Height in pixels
    % 
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\vs_speed_"+flynum+"_v9.png")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\global_vs_speed_v6.png")
    f=figure
    tiledlayout('horizontal')
    nexttile
    scatter(avgVel,Ro, size,'filled','black') 
    hold on
    temp=corrcoef(avgVel,Ro);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,Ro);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    ylabel("R_{0} fitted (mm)",'FontSize',14)
    xlabel("Average Speed (mm/s)",'FontSize',14)
    hold off
    
    % figure
    nexttile
    % subplot(1,3,2)
    scatter(avgVel,expR0, size,'filled','black')
    hold on
    temp=corrcoef(avgVel,expR0);
    r2=temp(1,2)^2;
    y=fitlm(avgVel(expR0<1.5*median(expR0)),expR0(expR0<1.5*median(expR0)));
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("Average Speed (mm/s)",'FontSize',14)
    ylabel("R_{0} experimental (mm)",'FontSize',14)
    hold off


    nexttile
    % subplot(1,3,3)
    scatter(avgVel,L, size,'filled','black')
    hold on
    temp=corrcoef(avgVel,L);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,L);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("Average Speed (mm/s)",'FontSize',14)
    ylabel("L experimental (mm)",'FontSize',14)
    hold off
    f.Position(3:4) = [1500, 400]; % Width x Height in pixels
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\LR_vs_speed_"+flynum+"_v9.png")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\global_LR_vs_speed_v6.png")
    
    % nexttile([3 3])
    % scatter(L,FMdist, size,'filled','black')
    % hold on
    % temp=corrcoef(L,FMdist);
    % r2=temp(1,2)^2;
    % y=fitlm(L,FMdist);
    % a=y.Coefficients.Estimate;
    % b=y.Coefficients.pValue;
    % plot(L,a(1)+a(2)*L,'black','LineWidth',3)
    % title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    % xlabel("L (mm)")
    % ylabel("Front-middle distance (mm)")
    % hold off
    
    
    set(gcf,'visible','off')
    % % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\Globalparams"+flynum+"_v3.png")
    % psFile="D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\"+flynum+"_fit_params_v3.ps";
    % pdfFile="D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\"+flynum+"_fit_params_v3.pdf";
    % print('-dpsc', psFile,'-r300', '-bestfit');
    % ps2pdf('psfile',convertStringsToChars(psFile),'pdffile',convertStringsToChars(pdfFile),'gscommand','C:\Program Files\gs\gs10.07.1\bin\gswin64.exe')
    % % append_pdfs("D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\" +flynum+"multigraph_v7-3.pdf","D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\" +flynum+"multigraph_v7.pdf", pdfFile)

    % 
    f=figure
    tiledlayout('horizontal')
    nexttile
    scatter(L,FMdist, size,'filled','black')
    hold on
    temp=corrcoef(L,FMdist);
    r2=temp(1,2)^2;
    y=fitlm(L,FMdist);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(L,a(1)+a(2)*L,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("L (mm)")
    ylabel("F-M distance (mm)")
    hold off

    nexttile
    scatter(L,MHdist, size,'filled','black')
    hold on
    temp=corrcoef(L,MHdist);
    r2=temp(1,2)^2;
    y=fitlm(L,MHdist);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(L,a(1)+a(2)*L,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("L (mm)")
    ylabel("M-R distance (mm)")
    hold off

    nexttile
    scatter(FMdist,MHdist, size,'filled','black')
    hold on
    % temp=corrcoef(L,MHdist);
    % r2=temp(1,2)^2;
    y=fitlm(FMdist,MHdist);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(FMdist,a(1)+a(2)*FMdist,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("F-M Distance (mm)")
    ylabel("M-R distance (mm)")
    hold off
    f.Position(3:4)=[1400,400];
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\L_MH_graphs_"+flynum+"_v9.png")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\global_L_MH_graphs_v6.png")

    f=figure
    tiledlayout('horizontal')
    nexttile
    scatter(avgVel,FMdist, size,'filled','black')
    hold on
    temp=corrcoef(avgVel,FMdist);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,FMdist);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("Average Speed (mm/s)")
    ylabel("F-M distance (mm)")
    hold off

    nexttile
    scatter(avgVel,MHdist, size,'filled','black')
    hold on
    temp=corrcoef(avgVel,MHdist);
    r2=temp(1,2)^2;
    y=fitlm(avgVel,MHdist);
    a=y.Coefficients.Estimate;
    b=y.Coefficients.pValue;
    plot(avgVel,a(1)+a(2)*avgVel,'black','LineWidth',3)
    title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    xlabel("Average Speed (mm/s)")
    ylabel("M-R distance (mm)")
    hold off

    nexttile
    tempv=FMdist./MHdist;
    scatter(avgVel,tempv, size,'filled','black')
    hold on

    yline(1)
    xlabel("Average Speed (mm/s)")
    ylabel("Symmetry Ratio")
    hold off
    f.Position(3:4)=[1400,400];
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\MR_FM_vsspeed_"+flynum+"_v9.png")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\global_MR_FM_vsspeed_v6.png")
    


    % nexttile
    % scatter(2*L,FMdist+MHdist, size,'filled','black')
    % hold on
    % % temp=corrcoef(2*L,FMdist+MHdist);
    % % r2=temp(1,2)^2;
    % % y=fitlm(2*L,FMdist+MHdist);
    % % a=y.Coefficients.Estimate;
    % % b=y.Coefficients.pValue;
    % % plot(L,a(1)+a(2)*L,'black','LineWidth',3)
    % % title(num2str(round(a(1),3)) + " + " + num2str(round(a(2),3,"significant")) + "*x : p=" + num2str(round(b(2),3,"significant")))
    % plot(2*L,2*L)
    % xlabel("2L (mm)")
    % ylabel("M-R + F-M distance (mm)")
    % hold off
    % f.Position(3:4) = [800, 900]; % Width x Height in pixels
    % 
    % 
    % psFile="D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\"+flynum+"_Lgraphs_v3.ps";
    % pdfFile="D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\"+flynum+"_Lgraphs_v3.pdf";
    % print('-dpsc', psFile,'-r300', '-bestfit');
    % ps2pdf('psfile',convertStringsToChars(psFile),'pdffile',convertStringsToChars(pdfFile),'gscommand','C:\Program Files\gs\gs10.07.1\bin\gswin64.exe')
    disp(flynum)
    disp("gamma a"), disp(median(Gammaa))
    disp("gamma s"), disp(median(Gammas))
    globga=[globga,Gammaa];
    globgs=[globgs,Gammas];
% end %leave commented for overall graphs, uncomment for individual graphs

disp("global"), disp(median(globga)),disp(median(globgs))



function [results,pval]=moodsMedianTest(data, group)
% moodsMedianTest - Perform Mood's Median Test for k independent samples
%
% Syntax:
%   moodsMedianTest(data, group)
%
% Inputs:
%   data  - Numeric vector of observations
%   group - Categorical, string, or numeric vector indicating group membership
%
% Example:
%   data  = [5 7 8 6 9 4 3 2 10 12 11 13];
%   group = [1 1 1 1 1 2 2 2 2 2 3 3];
%   moodsMedianTest(data, group);

    % Validate inputs
    if ~isvector(data) || ~isvector(group) || length(data) ~= length(group)
        error('Data and group must be vectors of the same length.');
    end
    if ~isnumeric(data)
        error('Data must be numeric.');
    end

    % Convert group to categorical for processing
    group = categorical(group);

    % Step 1: Compute overall median
    overallMedian = median(data);

    if isnan(overallMedian)
        1+1;
    end

    % Step 2: Count above/below median for each group
    groups = categories(group);
    k = numel(groups);
    counts = zeros(k, 2); % col1: below/equal, col2: above

    for i = 1:k
        gData = data(group == groups{i});
        counts(i, 1) = sum(gData <= overallMedian);
        counts(i, 2) = sum(gData > overallMedian);
    end

    % Step 3: Chi-square test
    totalCounts = sum(counts, 1);
    expected = (sum(counts, 2) * totalCounts) / sum(totalCounts);
    chi2stat = sum((counts - expected).^2 ./ expected, 'all');

    % Degrees of freedom
    df = (k - 1);

    % p-value
    p = 1 - chi2cdf(chi2stat, df);

    % Step 4: Display results
    fprintf('Mood''s Median Test Results:\n');
    fprintf('Overall Median: %.4f\n', overallMedian);
    disp('Contingency Table (Rows: Groups, Col1: <= Median, Col2: > Median):');
    disp(counts);
    fprintf('Chi-square Statistic: %.4f\n', chi2stat);
    fprintf('Degrees of Freedom: %d\n', df);
    fprintf('p-value: %.4f\n', p);

    if p < 0.05
        fprintf('Result: Reject the null hypothesis (medians differ).\n');
        results=1;
        pval=p;
    else
        fprintf('Result: Fail to reject the null hypothesis (no significant difference).\n');
        results=0;
        pval=p;
    end
end


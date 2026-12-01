% This code finds the best fitting K (springy tripod's
% spring constant) to individual flies (NOT to steps). Check if leg spread
% alone can explain change in gammaA and gammaS as predicted by optimal
% fits.
%
% Figure 7C, 8
%
% @Chanwoo Chun, Jan. 31, 2021, <cc2465@cornell.edu>

% pathToMatlab = strcat(extractBefore(pwd,'MATLAB'),'MATLAB');
% addpath(genpath(pathToMatlab));
close all, clear all
% filenums=["29_8";"31_8";"25_7"];
flynumid=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynumid=flynumid(3:end);
% filenums=["31_8"];
gaglobe=[];
gsglobe=[];
diffglobes=[];
diffglobea=[];
for z=1:length(flynumid)
    flynum=flynumid(z).name;
    filenum=convertStringsToChars(extractAfter(extractBefore(convertCharsToStrings(flynum),"mg"),"_h_"));
    filepath = ['D:\PaulB\PaulB\fitteddata\' flynum '\fitted\'];
    load([filepath 'stepFitGlobalARSLIP_v5.mat']);
    
    leglen=readtable("D:\PaulB\PaulB\Stick insect fits\mean_leg_segment_lengths_by_run_all.csv");
    midlen=sum(table2array(leglen([5*z-4:5*z],"mid_mean_mm")))
    mass=str2double(replace(filenum,"_","."))*10^(-3);
    
    avgVel=[];
    valid=[];
    expR0=[];
    lproj=[];
    lvec=[];
    Rhat=[];
    Lval=[];
    LR=[];
    FM=[];
    MH=[];
    FMdist=[];
    MHdist=[];
    
    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat")
    % step1=load("D:\PaulB\PaulB\fitteddata\"+filenum+"\stepDataGlobalAligned_test_v3.mat")
    for j = 1:length(stepData)
        close all
        try
            
            avgVel=[avgVel,stepData{1,j}.avgVel];
            expR0=[expR0,max(stepData{1,j}.height)];
            step2=stepData{1,j};
            Rhat=[Rhat; step2.com_raw(end,:)-step2.com_raw(1,:)];
            if stepData{1,j}.leg.R1==0
                lvec=[lvec; step2.rawleg.R1(1,:)-step2.rawleg.R3(1,:)];
                lproj=[lproj;(dot(lvec(end,:),Rhat(end,:))/(norm(Rhat(end,:))^2))*Rhat(end,:)];
                FM=[FM; (step2.rawleg.R1(1,:)-step2.rawleg.L2(1,:))];
                MH=[MH; (step2.rawleg.L2(1,:)-step2.rawleg.R3(1,:))];
            elseif stepData{1,j}.leg.L1==0
                lvec=[lvec; step2.rawleg.L1(1,:)-step2.rawleg.L3(1,:)];
                lproj=[lproj;(dot(lvec(end,:),Rhat(end,:))/(norm(Rhat(end,:))^2))*Rhat(end,:)];
                FM=[FM; (step2.rawleg.L1(1,:)-step2.rawleg.R2(1,:))];
                MH=[MH; (step2.rawleg.R2(1,:)-step2.rawleg.L3(1,:))];
            else
                display("something weird happened")
            end
            Lval=[Lval,vecnorm(lproj(end,:),2,2)/2];
            % LR=[LR, Lval(end)/Ro(end)];
            FMdist=[FMdist;(dot(FM(end,:),Rhat(end,:))/dot(Rhat(end,:),Rhat(end,:)))*Rhat(end,:)];
            MHdist=[MHdist;(dot(MH(end,:),Rhat(end,:))/dot(Rhat(end,:),Rhat(end,:)))*Rhat(end,:)];
            

        end
    end
    FMdist=vecnorm(FMdist,2,2);
    MHdist=vecnorm(MHdist,2,2);
    
    data=stepData;
    
    
    % filepath = ['..' filesep '..' filesep 'Data' filesep 'StepData' filesep 'proper_fit' filesep];
    % load([filepath 'stepData2.mat']);
    % datak=stepData;
    
    g = 9807;
    omitThis = zeros(1,10000);
    Midx=1;
    Nidx=1;
    omitI=1;
    ka=nan(1,length(data)); ks=ka; Ra=ka; R=ka; m=ka; L=ka; flynums=ka; rm=ka; R3=ka; RAR=ka;
    indexing = ka;
    for i=1:length(data)
        l=Lval(i); %data{i}.tripod.L;
        comz=data{i}.tripod.yMid;
        if isnan(comz) || isnan(l) || ~isfield(data{i},'ARSLIP')
           continue
        end
        
        flynums(i) = 1;
        L(i)=l;
        m(i)=mass;
        R(i)=midlen;
        Ra(i)=data{i}.ARSLIP.Rnat;
        ka(i)=data{i}.ARSLIP.Ka;
        ks(i)=data{i}.ARSLIP.Ks;
        rm(i)=comz;
        RAR(i)=data{i}.ARSLIP.R0;
        indexing(i)=i;
    %     if  data{i}.PTR <25
    %         omitThis(omitI) = i;
    %         omitI = omitI+1;
    %     end
    end
    
    kscale=(3-(2*max(L)^2*max(rm)/(max(L)^2+max(rm)^2)^(3/2)));
    wildFlynums = flynums;
    uniqueWild = unique(flynums);
    kaE = cell(1,length(uniqueWild));
    ksE = cell(1,length(uniqueWild));
    gaE = cell(1,length(uniqueWild));
    gsE = cell(1,length(uniqueWild));
    RaE = cell(1,length(uniqueWild));
    IDX = cell(1,length(uniqueWild));
    Kcell = cell(1,length(uniqueWild));
    Rcell = cell(1,length(uniqueWild));
    gammaCell = cell(1,length(uniqueWild));
    LRCell = cell(1,length(uniqueWild)); 
    parpool('local',4);
    for j=1:length(uniqueWild)
        oneFly = wildFlynums==uniqueWild(j);
        L7=L(oneFly); ka7=ka(oneFly); ks7=ks(oneFly); Ra7=Ra(oneFly); rm7=rm(oneFly); indexing7=indexing(oneFly);
        
        R7=R(oneFly); R7=unique(R7); %this actual leg length will be used as an initial searching point.
        m7=m(oneFly); m7=unique(m7);  R3=R3(oneFly); RAR=RAR(oneFly); 
        if j==1
        FMdist=FMdist(oneFly);
        MHdist=MHdist(oneFly);
        end
        if j==1
            avgVel=avgVel(oneFly);
        end
        
        if length(find(oneFly)) < 6
           continue 
        end
        
        L7t=L7; ka7t=ka7; ks7t=ks7; Ra7t=Ra7; rm7t = rm7;
        L7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        ka7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        ks7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        Ra7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        rm7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        indexing7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        R3(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        RAR(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        
        disp([num2str(length(find(oneFly))) ' ' num2str(j/length(uniqueWild)*100)])
        
        objective = @(X) objectiveFunc(X,m7,L7,ka7,ks7,Ra7,rm7);
        k0 = 20;
        R0 = R7;
        init = [k0, R0];
        lb = [(min(ks)-20)/kscale, R0*1/5];
        ub = [10*max(ks)/kscale, midlen];
        options = optimoptions('fmincon','Algorithm','interior-point','Display','iter', ...
            'GradObj','off');
        problem = createOptimProblem('fmincon','x0',init,'objective',objective,...
            'lb',lb,'ub',ub,'options',options);
        gs7 = GlobalSearch('NumTrialPoints', 200);
        [reconstructed, f] = run(gs7, problem);
        Kselected = reconstructed(1);
        Rselected = reconstructed(2);
        Kbest(j)    = Kselected;
        Rbest(j)    = Rselected;
        RMSE(j)     = f;
        massUnq(j)     = m7;
        RUnq(j)        = R7;
        
        % for z2=1:length(L7t)
        %     % R3(z2) = Kselected/ks7(z2)*(Ra7(z2)-rm7(z2)*(3-2*Ra7(z2)/((L7(z2)^2+rm7(z2)^2)^(1/2))))+rm7(z2);
        %     tempx=sqrt(L7(z2)^2+rm7(z2)^2);
        %     R3(z2) = (3*Ra7(z2)*tempx^(3))/(2*L7(z2)^(2)*(Ra7(z2)-rm7(z2)) + tempx^(2)*(tempx+2*rm7(z2)));
        %     % R3(z2) = (3*RAR(z2)*tempx^(3))/(2*L7(z2)^(2)*(RAR(z2)-rm7(z2)) + tempx^(2)*(tempx+2));
        % end
        % 
        ksExpect = NaN(1,length(L7));
        kaExpect = NaN(1,length(L7));
        RaExpect = NaN(1,length(L7));
        gsExpect = NaN(1,length(L7));
        gaExpect = NaN(1,length(L7));
        gs7 = NaN(1,length(L7));
        ga7 = NaN(1,length(L7));
        for i = 1:length(L7)
            % [~,~,Raetemp]=solveForARSLIP(rm7(i),L7(i),Rselected,Kselected); %Rselected
            % tempx=sqrt(L7(i)^2+rm7(i)^2);
            % R3(i) = (3*Raetemp*tempx^(3))/(2*L7(i)^(2)*(Raetemp-rm7(i)) + tempx^(2)*(tempx+2*rm7(i)));
            [kae,kse,Rae]=solveForARSLIP(rm7(i),L7(i),Rselected,Kselected); %Rselected
            ksExpect(i) = kse;
            kaExpect(i) = kae;
            RaExpect(i) = Rae;
            gsExpect(i) = kse*Rae/(m7*g);
            gaExpect(i) = kae/(m7*g*Rae);
            gs7(i) = ks7(i)*Ra7(i)/(m7*g);
            ga7(i) = ka7(i)/(m7*g*Ra7(i));
            %for new graphs
            gaglobe=[gaglobe,kae/(m7*g*Rae)];
            gsglobe=[gsglobe,kse*Rae/(m7*g)];
            diffglobes=[diffglobes,abs(gsExpect(i)-gs7(i))];
            diffglobea=[diffglobea,abs(gaExpect(i)-ga7(i))];
        end
        ksE{j} = [ks7;ksExpect];
        kaE{j} = [ka7;kaExpect];
        gsE{j} = [gs7;gsExpect];
        gaE{j} = [ga7;gaExpect];
        RaE{j} = [Ra7;RaExpect];
        IDX{j} = indexing7;
        Kcell{j} = Kselected*ones(1,length(ks7));
        Rcell{j} = Rselected*ones(1,length(ks7));
        
        gammaCell{j} = Kselected*Rselected/(m7*g)*ones(1,length(ks7));
        LRCell{j} = [L7; rm7];
        
        disp(num2str(Kbest))
    end
    kaEM=cell2mat(kaE);
    ksEM=cell2mat(ksE);
    gaEM=cell2mat(gaE);
    gsEM=cell2mat(gsE);
    RaEM=cell2mat(RaE);
    IDXM=cell2mat(IDX);
    KM=cell2mat(Kcell);
    RM=cell2mat(Rcell);
    gc_exp=cell2mat(gammaCell);
    lr_exp=cell2mat(LRCell);
    
    %%
    mkdir("D:\PaulB\PaulB\fitting_graphs\fitgraph\tripodgraphs")
    foldertri="D:\PaulB\PaulB\fitting_graphs\fitgraph\tripodgraphs"
    figure
    subplot(3,1,1)
    hold on
    scatter(gaEM(1,:),gaEM(2,:),'k','filled')
    plot([min(gaEM) max(gaEM)],[min(gaEM) max(gaEM)],'r')
    hold off
    pbaspect([1 1 1])
    outdiff=abs(gaEM(1,:)'-gaEM(2,:)');
    Ra = corrcoef(gaEM(1,:)',gaEM(2,:)');
    R2a = Ra(1,2)^2;
    xlabel('gammaA ARSLIP fit')
    ylabel('gammaA predicted')
    title(['R2=' num2str(R2a)])
    
    subplot(3,1,2)
    hold on
    scatter(gsEM(1,:),gsEM(2,:),'k','filled')
    plot([min(gsEM) max(gsEM)],[min(gsEM) max(gsEM)],'r')
    hold off
    pbaspect([1 1 1])
    Rs = corrcoef(gsEM(1,:)',gsEM(2,:)');
    R2s = Rs(1,2)^2;
    title(['R2=' num2str(R2s) ' n=' num2str(length(gaEM)) ' k=' num2str(Kbest)])
    xlabel('gammaS ARSLIP fit')
    ylabel('gammaS predicted')
    set(gcf, 'Position', [400 100 500 1000], 'Visible', 'on')
    
    subplot(3,1,3)
    hold on
    scatter(RaEM(1,:),RaEM(2,:),'k','filled')
    plot([min(RaEM) max(RaEM)],[min(RaEM) max(RaEM)],'r')
    hold off
    pbaspect([1 1 1])
    Rr = corrcoef(RaEM(1,:)',RaEM(2,:)');
    R2r = Rr(1,2)^2;
    title(['R2=' num2str(R2r) ' Rnat=' num2str(midlen) ' Rfit=' num2str(Rselected)])
    xlabel('Ra ARSLIP fit')
    ylabel('Ra predicted')
    set(gcf, 'Position', [400 100 500 1000], 'Visible', 'on')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\tripod_fits_"+flynum+"_v5.png")
    % saveas(gcf,foldertri + "\tripod_fits_"+flynum+"_v7.png")
    
    % figure
    % subplot(1,2,1)
    % scatter(avgVel,gaEM(2,:))
    % xlabel("Average speed (mm/s)")
    % ylabel("gamma a predicted")
    % subplot(1,2,2)
    % scatter(avgVel,gsEM(2,:))
    % xlabel("Average speed (mm/s)")
    % ylabel("gamma s predicted")
    % saveas(gcf,foldertri + "\gamma_vs_speed_"+flynum+"_v7.png")

    figure
    x=(1-1./gsEM(1,:)).*RaEM(1,:);
    y=(1-1./gsEM(2,:)).*RaEM(2,:);
    hold on
    scatter(x,y,'k','filled')
    plot([min([x y]) max([x y])],[min([x y]) max([x y])],'r')
    hold off
    pbaspect([1 1 1])
    Rrf = corrcoef(x',y');
    R2rf = Rrf(1,2)^2;
    title(['R2=' num2str(R2rf)])
    xlabel('Rf ARSLIP fit')
    ylabel('Rf predicted')
    set(gcf, 'Position', [400 100 500 1000], 'Visible', 'on')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\tripod_rn_"+flynum+"_v7.png")

    figure
    subplot(1,2,1)
    scatter(L7t./rm7t,gaExpect)
    xlabel("L/R")
    ylabel("\gamma_{a}")
    subplot(1,2,2)
    scatter(L7t./rm7t,gsExpect)
    xlabel("L/R")
    ylabel("\gamma_{s}")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\gamma_vs_LR_"+flynum+"_v7.png")

    lambda=MHdist./FMdist;

    figure
    scatter(lambda,abs(gsEM(1,:)-gsEM(2,:))./gsExpect*100)
    xlabel("Asymmetry")
    ylabel("percent difference between predicted and fitted parameter")
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\asym"+flynum+"_v7.png")
    
    
    %%
    minV = 0.5;
    maxV = 10;%3.5
    n=linspace(minV,maxV,100);
    gc = solveGc(n);
    n_exp = lr_exp(1,:)./lr_exp(2,:); 
    figure
    hold on
    plot(n,gc,'b','linewidth',2)
    %plot([minV maxV],[gamma gamma])
    scatter(n_exp,gc_exp,15,'k','filled');
    [f,xi] = ksdensity(n_exp); 
    plot(xi,f/8+1,'r','linewidth',2);
    
    hold off
    ylabel('equ D.21')
    xlabel('L/H')
    title(['horizontal line is gamma. n=' num2str(length(n_exp))])
    
    %%
    
    delete(gcp);
end



% figure
% subplot(1,2,1)
% scatter(gsglobe,diffglobes./gsglobe*100)
% xlabel("gamma s for all insects")
% ylabel("percent difference between predicted and fitted parameter")
% ylim([0 50])
% subplot(1,2,2)
% scatter(gaglobe,diffglobea./gaglobe*100)
% ylim([0 50])
% xlabel("gamma a for all insects")
% ylabel("percent difference between predicted and fitted parameter")
% saveas(gcf,foldertri + "\global_diff_graph.png")

function f=objectiveFunc(toBeFitted,m,L,ka,ks,Ra,rm)
g = 9807;
k=toBeFitted(1);
R=toBeFitted(2);
ksExpect = NaN(1,length(L));
kaExpect = NaN(1,length(L));
gsExpect = NaN(1,length(L));
gaExpect = NaN(1,length(L));
RaExpect = NaN(1,length(L));
gs = NaN(1,length(L));
ga = NaN(1,length(L));
parfor i = 1:length(L)
[kae,kse,Rae]=solveForARSLIP(rm(i),L(i),R,k)
ksExpect(i) = kse;
kaExpect(i) = kae;
RaExpect(i) = Rae;
gsExpect(i) = kse*Rae/(m*g);
gaExpect(i) = kae/(m*g*Rae);
gs(i) = ks(i)*Ra(i)/(m*g);
ga(i) = ka(i)/(m*g*Ra(i));

end
slopeS = mean(abs(gsExpect./gs-1));
slopeA = mean(abs(gaExpect./ga-1));
slopeR = mean(abs(RaExpect./Ra-1));
f=slopeS+slopeA+slopeR;

% Rs = corrcoef(gs',gsExpect'); R2s = Rs(1,2)^2;
% Ra = corrcoef(ga',gaExpect'); R2a = Ra(1,2)^2;
% f = -(R2s+R2a);
end


function [ka,ks,Ra]=solveForARSLIP(rm,L_mine,R,k)
% L=2*L_mine;
% 
% ka=4*k*L^2*rm^2*R/(L^2+4*rm^2)^(3/2);
% ks=k*(3-4*L^2*R/(L^2+4*rm^2)^(3/2));
% Ra=k/ks*(R-rm*(3-4*R/(L^2+4*rm^2)^(1/2)))+rm;
% % one R value for all k's
% H=rm;
% L=L_mine;
% ka = k*L^2*H^2*2*R/((L^2+H^2)^(3/2));
% ks = k*(3-2*L^2*R/((L^2+H^2)^(3/2)));
% Ra = k/ks*(R-H*(3-2*R/((L^2+H^2)^(1/2))))+rm;
% end

H=rm;
L=L_mine;

ka = k*L^2*H^2*2*R/((L^2+H^2)^(3/2));
ks = k*(3-2*L^2*R/((L^2+H^2)^(3/2)));
Ra = k/ks*(R-H*(3-2*R/((L^2+H^2)^(1/2))))+rm;

end

function gc = solveGc(n)
gc=((n.^2+1).^(3/2))./(2*n.^2);
end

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
gcglobe=[];
diffglobes=[];
diffglobea=[];
diffglobec=[];
gaglobefit=[];
gsglobefit=[];
gcglobefit=[];
k1list=[]; k2list=[]; k3list=[];
for z=1:28%length(flynumid)
    flynum=flynumid(z).name;
    filenum=convertStringsToChars(extractAfter(extractBefore(convertCharsToStrings(flynum),"mg"),"_h_"));
    filepath = ['D:\PaulB\PaulB\fitteddata\' flynum '\fitted\'];
    load([filepath 'stepFitGlobalARSLIP_v5.mat']);
    
    leglen=readtable("D:\PaulB\PaulB\Stick insect fits\mean_leg_segment_lengths_by_run_all.csv");
    midlen=sum(table2array(leglen([5*z-4:5*z],"mid_mean_mm")));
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
    



    
    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalGSLIP_v5.mat")

    % step1=load("D:\PaulB\PaulB\fitteddata\"+filenum+"\stepDataGlobalAligned_test_v3.mat")

    
    data=stepData;
    coxadata=load("D:\PaulB\PaulB\fitteddata\"+flynum+"\stepDataGlobalAligned_coxa_v3.mat");
    stepcoxa=coxadata.stepData;


    xeq=[];
    xf=[];
    xm=[];
    xh=[];
    xftemp=[];
    xmtemp=[];
    xhtemp=[];
    Req=[];
    epsf=[];
    epsm=[];
    epsh=[];
    Rf=[];
    Rm=[];
    Rh=[];
    distf=[];
    distm=[];
    disth=[];
    coxaf=[];
    coxam=[];
    coxah=[];
    for j3 = 1:length(stepData)

        leglen=readtable("D:\PaulB\PaulB\Stick insect fits\mean_leg_segment_lengths_by_run_all.csv");
        midlen=sum(table2array(leglen([5*z-4:5*z],"mid_mean_mm")));
        frontlen=sum(table2array(leglen([5*z-4:5*z],"front_mean_mm")));
        hindlen=sum(table2array(leglen([5*z-4:5*z],"hind_mean_mm")));
        Vs=stepData{1,j3}.vel; %might change to vel3D
        [~,eqidx]=max(stepData{1,j3}.height);
        Req=[Req,stepData{1,j3}.height(eqidx)];
        xeq=[xeq;stepData{1,j3}.com_raw(eqidx,:)];
        Rhat=[Rhat; stepData{1,j3}.com_raw(end,[1,2])-stepData{1,j3}.com_raw(1,[1,2])];
        if stepData{1,j3}.leg.R1(1)==0
            xftemp=[xftemp;xeq(j3,:)-stepData{1,j3}.rawleg.R1(eqidx,:)];
            xmtemp=[xmtemp;xeq(j3,:)-stepData{1,j3}.rawleg.L2(eqidx,:)];
            xhtemp=[xhtemp;xeq(j3,:)-stepData{1,j3}.rawleg.R3(eqidx,:)];

            coxaf=[coxaf;xeq(j3,:)-stepcoxa{1,j3}.rawcoxa.R1(eqidx,:)];
            coxam=[coxam;xeq(j3,:)-stepcoxa{1,j3}.rawcoxa.L2(eqidx,:)];
            coxah=[coxah;xeq(j3,:)-stepcoxa{1,j3}.rawcoxa.R3(eqidx,:)];

            distf=[distf,norm(stepData{1,j3}.com_raw(eqidx,:)-stepData{1,j3}.rawleg.R1(eqidx,:))];
            distm=[distm,norm(stepData{1,j3}.com_raw(eqidx,:)-stepData{1,j3}.rawleg.L2(eqidx,:))];
            disth=[disth,norm(stepData{1,j3}.com_raw(eqidx,:)-stepData{1,j3}.rawleg.R3(eqidx,:))];

        elseif stepData{1,j3}.leg.L1(1)==0
            xftemp=[xftemp;xeq(j3,:)-stepData{1,j3}.rawleg.L1(eqidx,:)];
            xmtemp=[xmtemp;xeq(j3,:)-stepData{1,j3}.rawleg.R2(eqidx,:)];
            xhtemp=[xhtemp;xeq(j3,:)-stepData{1,j3}.rawleg.L3(eqidx,:)];

            coxaf=[coxaf;xeq(j3,:)-stepcoxa{1,j3}.rawcoxa.L1(eqidx,:)];
            coxam=[coxam;xeq(j3,:)-stepcoxa{1,j3}.rawcoxa.R2(eqidx,:)];
            coxah=[coxah;xeq(j3,:)-stepcoxa{1,j3}.rawcoxa.L3(eqidx,:)];

            distf=[distf,norm(stepData{1,j3}.com_raw(eqidx,:)-stepData{1,j3}.rawleg.L1(eqidx,:))];
            distm=[distm,norm(stepData{1,j3}.com_raw(eqidx,:)-stepData{1,j3}.rawleg.R2(eqidx,:))];
            disth=[disth,norm(stepData{1,j3}.com_raw(eqidx,:)-stepData{1,j3}.rawleg.L3(eqidx,:))];
        else
            disp("weird happenings")
        end
        tempf=(dot(xftemp(j3,[1,2]),Rhat(j3,[1,2]))/dot(Rhat(j3,[1,2]),Rhat(j3,[1,2])))*Rhat(j3,[1,2]);
        tempm=(dot(xmtemp(j3,[1,2]),Rhat(j3,[1,2]))/dot(Rhat(j3,[1,2]),Rhat(j3,[1,2])))*Rhat(j3,[1,2]);
        temph=(dot(xhtemp(j3,[1,2]),Rhat(j3,[1,2]))/dot(Rhat(j3,[1,2]),Rhat(j3,[1,2])))*Rhat(j3,[1,2]);
        tempcf=(dot(coxaf(j3,[1,2]),Rhat(j3,[1,2]))/dot(Rhat(j3,[1,2]),Rhat(j3,[1,2])))*Rhat(j3,[1,2]);
        tempcm=(dot(coxam(j3,[1,2]),Rhat(j3,[1,2]))/dot(Rhat(j3,[1,2]),Rhat(j3,[1,2])))*Rhat(j3,[1,2]);
        tempch=(dot(coxah(j3,[1,2]),Rhat(j3,[1,2]))/dot(Rhat(j3,[1,2]),Rhat(j3,[1,2])))*Rhat(j3,[1,2]);

        xf=[xf;norm(tempf-tempcf)*(tempf(1)-tempcf(1))/norm(tempf(1)-tempcf(1))];
        xm=[xm;norm(tempm-tempcm)*(tempm(1)-tempcm(1))/norm(tempm(1)-tempcm(1))];
        xh=[xh;norm(temph-tempch)*(temph(1)-tempch(1))/norm(temph(1)-tempch(1))];
        Rf=[Rf,norm([0,Req(j3)]-[xf(j3),0])/Req(j3)];
        Rm=[Rm,norm([0,Req(j3)]-[xm(j3),0])/Req(j3)];
        Rh=[Rh,norm([0,Req(j3)]-[xh(j3),0])/Req(j3)];
        epsf=[epsf,(frontlen/Req(j3))/sqrt(1+xf(j3)^2)-1];
        epsm=[epsm,(midlen/Req(j3))/sqrt(1+xm(j3)^2)-1];
        epsh=[epsh,(hindlen/Req(j3))/sqrt(1+xh(j3)^2)-1];


        try
            
            avgVel=[avgVel,stepData{1,j3}.avgVel];
            expR0=[expR0,max(stepData{1,j3}.height)];
            step2=stepData{1,j3};

            if stepData{1,j3}.leg.R1==0
                lvec=[lvec; step2.rawleg.R1(eqidx,[1,2])-step2.rawleg.R3(eqidx,[1,2])];
                lproj=[lproj;(dot(lvec(end,[1,2]),Rhat(end,[1,2]))/(norm(Rhat(end,[1,2]))^2))*Rhat(end,[1,2])];
                FM=[FM; (step2.rawleg.R1(eqidx,[1,2])-step2.rawleg.L2(eqidx,[1,2]))];
                MH=[MH; (step2.rawleg.L2(eqidx,[1,2])-step2.rawleg.R3(eqidx,[1,2]))];
            elseif stepData{1,j3}.leg.L1==0
                lvec=[lvec; step2.rawleg.L1(eqidx,[1,2])-step2.rawleg.L3(eqidx,[1,2])];
                lproj=[lproj;(dot(lvec(end,[1,2]),Rhat(end,[1,2]))/(norm(Rhat(end,[1,2]))^2))*Rhat(end,[1,2])];
                FM=[FM; (step2.rawleg.L1(eqidx,[1,2])-step2.rawleg.R2(eqidx,[1,2]))];
                MH=[MH; (step2.rawleg.R2(eqidx,[1,2])-step2.rawleg.L3(eqidx,[1,2]))];
            else
                display("something weird happened")
            end
            Lval=[Lval,vecnorm(lproj(end,[1,2]),2,2)/2];
            LR=[LR, Lval(end)/expR0(end)];
            FMdist=[FMdist;(dot(FM(end,[1,2]),Rhat(end,[1,2]))/dot(Rhat(end,[1,2]),Rhat(end,[1,2])))*Rhat(end,[1,2])];
            MHdist=[MHdist;(dot(MH(end,[1,2]),Rhat(end,[1,2]))/dot(Rhat(end,[1,2]),Rhat(end,[1,2])))*Rhat(end,[1,2])];
            

        end
        if j==70
            1+1;
        end



    end
    lambda=xh./xf;

        
    FMdist=vecnorm(FMdist,2,2);
    MHdist=vecnorm(MHdist,2,2);

    
    % filepath = ['..' filesep '..' filesep 'Data' filesep 'StepData' filesep 'proper_fit' filesep];
    % load([filepath 'stepData2.mat']);
    % datak=stepData;
    
    g = 9807;
    omitThis = zeros(1,10000);
    Midx=1;
    Nidx=1;
    omitI=1;
    ka=nan(1,length(data)); ks=ka; Ra=ka; R=ka; m=ka; L=ka; flynums=ka; rm=ka; R3=ka; RAR=ka; kc=ka; Req=ka;
    indexing = ka; 
    for i=1:length(data)
        l=Lval(i); %data{i}.tripod.L;
        comz=data{i}.tripod.yMid;
        if isnan(comz) || isnan(l) || ~isfield(data{i},'GSLIP')
           continue
        end
        
        flynums(i) = 1;
        L(i)=l;
        m(i)=mass;
        R(i)=midlen;
        Ra(i)=data{i}.GSLIP.Rnat;
        Req(i)=data{i}.GSLIP.Req;
        ka(i)=data{i}.GSLIP.Ka;
        ks(i)=data{i}.GSLIP.Ks;
        kc(i)=data{i}.GSLIP.Kc;
        rm(i)=comz;
        % RAR(i)=data{i}.GSLIP.R0;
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
    kcE = cell(1,length(uniqueWild));
    gaE = cell(1,length(uniqueWild));
    gsE = cell(1,length(uniqueWild));
    gcE = cell(1,length(uniqueWild));
    RaE = cell(1,length(uniqueWild));
    IDX = cell(1,length(uniqueWild));
    Kcell = cell(1,length(uniqueWild));
    Rcell = cell(1,length(uniqueWild));
    gammaCell = cell(1,length(uniqueWild));
    LRCell = cell(1,length(uniqueWild)); 
    parpool('local',4);
    for j=1:length(uniqueWild)
        oneFly = wildFlynums==uniqueWild(j);
        L7=L(oneFly); ka7=ka(oneFly); ks7=ks(oneFly); kc7=kc(oneFly); Ra7=Ra(oneFly); rm7=rm(oneFly); indexing7=indexing(oneFly);
        % Req7=Req(oneFly);
        
        R7=R(oneFly); R7=unique(R7); %this actual leg length will be used as an initial searching point.
        m7=m(oneFly); m7=unique(m7);  R3=R3(oneFly); RAR=RAR(oneFly); 

        if j==1
            avgVel=avgVel(oneFly);
            xh=xh(oneFly); Rh=Rh(oneFly); epsh=epsh(oneFly);
            xf=xf(oneFly); 
            Rf=Rf(oneFly); 
            epsf=epsf(oneFly);
            xm=xm(oneFly); Rm=Rm(oneFly); epsm=epsm(oneFly);
            lambda=lambda(oneFly);
            Req7=Req(oneFly);
        end
        
        if length(find(oneFly)) < 6
           continue 
        end
        
        L7t=L7; ka7t=ka7; ks7t=ks7; Ra7t=Ra7; rm7t = rm7;
        L7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        ka7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        ks7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        kc7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        Ra7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        Req(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        rm7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        indexing7(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        R3(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];
        RAR(isnan(L7t+ka7t+ks7t+Ra7t+rm7t))=[];

        
        disp([num2str(length(find(oneFly))) ' ' num2str(j/length(uniqueWild)*100)])
        x1=xf(1);x2=xm(1);x3=xh(1);Req1=Req7(1);
        objective = @(X) objectiveFunc(X,m7,L7,ka7,ks7,Ra7,kc7,x1,x2,x3,Req1);
        %X is going to be many more variables now. Instead of one gamma,
        %there's 3, one per leg. Rnats are also individual. We're fitting
        %Req too. Finally, we're fitting xeq
        % init = [k1,k2,k3,R1,R2,R3,Req,xmid];
        init = [9,11,1,10,9.5,11];
        lb = [0, 0, 0, frontlen*.9,midlen*.9,hindlen*.9];
        ub = [100, 100,100,frontlen*1.1,midlen*1.1,hindlen*1.1];
        % ignore this: apparently there's supposed to be 5 params, the gammas plus Req
        %and xmid. I suppose Rnats are from empirical then. 
        options = optimoptions('fmincon','Algorithm','interior-point','Display','iter', ...
            'GradObj','off');
        problem = createOptimProblem('fmincon','x0',init,'objective',objective,...
            'lb',lb,'ub',ub,'options',options);
        gs7 = GlobalSearch('NumTrialPoints', 200);
        [reconstructed, f] = run(gs7, problem);
        k1selected = reconstructed(1);
        k2selected = reconstructed(2);
        k3selected = reconstructed(3);
        R1selected = reconstructed(4);
        R2selected = reconstructed(5);
        R3selected = reconstructed(6);
        % Reqselected = reconstructed(7);
        k1list   = [k1list,k1selected];
        k2list    = [k2list,k2selected];
        k3list    = [k3list,k3selected];
        Rbest(j)    = R2selected;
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
        gcExpect = NaN(1,length(L7));
        gsExpect = NaN(1,length(L7));
        gaExpect = NaN(1,length(L7));
        RaExpect = NaN(1,length(L7));
        gs7 = NaN(1,length(L7));
        ga7 = NaN(1,length(L7));
        gc7 = NaN(1,length(L7));
        for i = 1:length(L7)
            % [~,~,Raetemp]=solveForARSLIP(rm7(i),L7(i),Rselected,Kselected); %Rselected
            % tempx=sqrt(L7(i)^2+rm7(i)^2);
            % R3(i) = (3*Raetemp*tempx^(3))/(2*L7(i)^(2)*(Raetemp-rm7(i)) + tempx^(2)*(tempx+2*rm7(i)));
            x1=xf(i);
            x2=xm(i);
            x3=xh(i);
            Req1=Req7(i);
            [gae,gse,gce,Rae]=solveForARSLIP(k1selected,k2selected,k3selected,R1selected,R2selected,R3selected,Req1,x1,x2,x3); %Rselected
            gsExpect(i) = gse*Rae/(m7*g);
            gaExpect(i) = gae/(Rae*m7*g);
            gcExpect(i) = gce/(m7*g);
            RaExpect(i) = Rae;
            gs7(i) = ks7(i)*Ra7(i)/(m7*g);
            ga7(i) = ka7(i)/(m7*g*Ra7(i));
            gc7(i) = kc7(i)/(m7*g);
            %for new graphs
            gaglobe=[gaglobe,gaExpect(i)];
            gsglobe=[gsglobe,gsExpect(i)];
            gcglobe=[gcglobe,gcExpect(i)];
            diffglobes=[diffglobes,abs(gsExpect(i)-gs7(i))];
            diffglobea=[diffglobea,abs(gaExpect(i)-ga7(i))];
            diffglobec=[diffglobec,abs(gcExpect(i)-gc7(i))];
            gaglobefit=[gaglobefit,ga7(i)];
            gsglobefit=[gsglobefit,gs7(i)];
            gcglobefit=[gcglobefit,gc7(i)];
        end
        gsE{j} = [gs7;gsExpect];
        gaE{j} = [ga7;gaExpect];
        gcE{j} = [gc7;gcExpect];
        RaE{j} = [Ra7;RaExpect];
        IDX{j} = indexing7;
        Kcell{j} = k2selected*ones(1,length(ks7));
        Rcell{j} = R2selected*ones(1,length(ks7));
        
        gammaCell{j} = k2selected*R2selected/(m7*g)*ones(1,length(gs7));
        LRCell{j} = [L7; rm7];
        
        % disp(num2str(kbest))
    end
    kaEM=cell2mat(kaE);
    ksEM=cell2mat(ksE);
    kcEM=cell2mat(kcE);
    gaEM=cell2mat(gaE);
    gsEM=cell2mat(gsE);
    gcEM=cell2mat(gcE);
    RaEM=cell2mat(RaE);
    IDXM=cell2mat(IDX);
    KM=cell2mat(Kcell);
    RM=cell2mat(Rcell);
    gc_exp=cell2mat(gammaCell);
    lr_exp=cell2mat(LRCell);
    
    %%
    mkdir("D:\PaulB\PaulB\fitting_graphs\fitgraph\tripodgraphs")
    mkdir("D:\PaulB\PaulB\fitting_graphs\tripodfits\GSLIP")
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
    xlabel('gammaA GSLIP fit')
    ylabel('gammaA predicted')
    xlim([0,median(gaEM(1,:)*3)])
    title(['R2=' num2str(R2a)])
    
    subplot(3,1,2)
    hold on
    scatter(gsEM(1,:),gsEM(2,:),'k','filled')
    plot([min(gsEM) max(gsEM)],[min(gsEM) max(gsEM)],'r')
    hold off
    pbaspect([1 1 1])
    Rs = corrcoef(gsEM(1,:)',gsEM(2,:)');
    R2s = Rs(1,2)^2;
    % title(['R2=' num2str(R2s) ' n=' num2str(length(gaEM)) ' k=' num2str(kbest)])
    xlabel('gammaS GSLIP fit')
    ylabel('gammaS predicted')
    % xlim([0,median(gsEM(1,:)*3)])
    set(gcf, 'Position', [400 100 500 1000], 'Visible', 'on')
    
    
    subplot(3,1,3)
    hold on
    scatter(RaEM(1,:),RaEM(2,:),'k','filled')
    plot([min(RaEM) max(RaEM)],[min(RaEM) max(RaEM)],'r')
    hold off
    pbaspect([1 1 1])
    Rr = corrcoef(RaEM(1,:)',RaEM(2,:)');
    R2r = Rr(1,2)^2;
    title(['R2=' num2str(R2r) ' Rnat=' num2str(midlen) ' Rfit=' num2str(R2selected)])
    xlabel('Ra GSLIP fit')
    ylabel('Ra predicted')
    set(gcf, 'Position', [400 100 500 1000], 'Visible', 'on')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\"+flynum+"\tripod_fits_"+flynum+"_v5.png")
    % saveas(gcf,foldertri + "\tripod_fits_"+flynum+"_v7.png")
    % exportgraphics(gcf,['D:\PaulB\PaulB\fitting_graphs\tripodfits\GSLIP\tripod_'  flynum  '_v4.pdf'], 'ContentType', 'vector')
    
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
    xlabel('Rf GSLIP fit')
    ylabel('Rf predicted')
    set(gcf, 'Position', [400 100 500 1000], 'Visible', 'on')
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\"+flynum+"\GSLIP_tripod_rn_"+flynum+"_v4.png")

    figure
    subplot(1,2,1)
    scatter(L7t./rm7t,gaExpect)
    xlabel("L/R")
    ylabel("\gamma_{a}")
    subplot(1,2,2)
    scatter(L7t./rm7t,gsExpect)
    xlabel("L/R")
    ylabel("\gamma_{s}")
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\"+flynum+"\GSLIP_gamma_vs_LR_"+flynum+"_v4.png")
    
    
    %%
    % minV = 0.5;
    % maxV = 10;%3.5
    % n=linspace(minV,maxV,100);
    % gc = solveGc(n);
    % n_exp = lr_exp(1,:)./lr_exp(2,:); 
    % figure
    % hold on
    % plot(n,gc,'b','linewidth',2)
    % %plot([minV maxV],[gamma gamma])
    % scatter(n_exp,gc_exp,15,'k','filled');
    % [f,xi] = ksdensity(n_exp); 
    % plot(xi,f/8+1,'r','linewidth',2);
    % 
    % hold off
    % ylabel('equ D.21')
    % xlabel('L/H')
    % title(['horizontal line is gamma. n=' num2str(length(n_exp))])
    
    %%
    
    delete(gcp);
    close all
end

% figure
% scatter(gsglobe,gsglobefit,'black')
% xlabel("predicted \gamma_s")
% ylabel("fitted \gamma_s")
% hold on
% plot(gsglobe,gsglobe,'Color',[0.7,0.7,0.7],'LineWidth',3)
% hold off
% ylim([0,5])
% xlim([0,5])
% exportgraphics(gcf,['D:\PaulB\PaulB\fitting_graphs\tripodfits\GSLIP\tripod_'  flynum  '.pdf'], 'ContentType', 'vector')

function f=objectiveFunc(toBeFitted,m,L,ka,ks,Ra,kc,x1,x2,x3,Req)
g = 9807;
gam1=toBeFitted(1);
gam2=toBeFitted(2);
gam3=toBeFitted(3);
R1=toBeFitted(4);
R2=toBeFitted(5);
R3=toBeFitted(6);
% Req=toBeFitted(7);
% xmid=toBeFitted(8);
gsExpect = NaN(1,length(L));
gaExpect = NaN(1,length(L));
gcExpect = NaN(1,length(L));
gs = NaN(1,length(L));
ga = NaN(1,length(L));
gc = NaN(1,length(L));
R = NaN(1,length(L));
parfor i = 1:length(L)
[kae,kse,kce,Rae]=solveForARSLIP(gam1,gam2,gam3,R1,R2,R3,Req,x1,x2,x3)
kcExpect(i) = kce;
ksExpect(i) = kse;
kaExpect(i) = kae;
gcExpect(i) = kce/(m*g);
gsExpect(i) = kse*Rae/(m*g);
gaExpect(i) = kae/(Rae*m*g);
RaExpect(i) = Rae;
gs(i) = ks(i)*Ra(i)/(m*g);
ga(i) = ka(i)/(m*g*Ra(i));
gc(i) = kc(i)/(m*g);
% gc(i) = 0;
% Ra(i) = Req*(kc(i)/(m*g))/(1-(kc(i)/(m*g))) %Genuinely no clue what I was
% doing here

end
slopeS = median(abs(gsExpect./gs-1));
slopeA = median(abs(gaExpect./ga-1));
slopeC = median(abs(gcExpect./gc-1));
slopeR = median(abs(RaExpect./Ra-1));
f=slopeS+slopeA+slopeR;%slopeC+slopeR;

% Rs = corrcoef(gs',gsExpect'); R2s = Rs(1,2)^2;
% Ra = corrcoef(ga',gaExpect'); R2a = Ra(1,2)^2;
% f = -(R2s+R2a);
end


function [ka,ks,kc,Ra]=solveForARSLIP(k1,k2,k3,R1,R2,R3,Req,x1,x2,x3)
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
% eps=R/sqrt(1+xf^2)-1;
% gs=1/eps + gamma*eps*(1/(1+lambda^2*xf^2) + lambda/(1+xf^2)-(1+lambda));
% ga=-1 + gamma*eps*(-1/(1+lambda^2*xf^2) - lambda/(1+xf^2)+1+lambda);
% gc=gamma*eps*lambda*xf*(1/(1+lambda^2*xf^2)-lambda/(1+xf^2));
ks=k1*(1-(R1*x1^2)/(Req^2+x1^2)^(3/2))+k2*(1-(R2*x2^2)/(Req^2+x2^2)^(3/2))+k3*(1-(R3*x3^2)/(Req^2+x3^2)^(3/2));
ka=k1*((R1*x1^2*Req^2)/(Req^2+x1^2)^(3/2))+k2*((R2*x2^2*Req^2)/(Req^2+x2^2)^(3/2))+k3*((R3*x3^2*Req^2)/(Req^2+x3^2)^(3/2));
kc=k1*x1*R1/(x1^2+Req^2)^(3/2) - k1*x1 -k3*x3*R3/(x3^2+Req^2)^(3/2) + k3*x3 + x2/abs(x2)*(k2*x2*R2/(x2^2+Req^2)^(3/2) - x2/abs(x2)*k2*x2);
% kc=0;
Ra=1/ks*((k1*Req*(R1-(Req^2+x1^2)^(1/2))/(Req^2+x1^2)^(1/2)) + (k2*Req*(R2-(Req^2+x2^2)^(1/2))/(Req^2+x2^2)^(1/2))+(k3*Req*(R3-(Req^2+x3^2)^(1/2))/(Req^2+x3^2)^(1/2)))+Req;

end

function gc = solveGc(n)
gc=((n.^2+1).^(3/2))./(2*n.^2);
end

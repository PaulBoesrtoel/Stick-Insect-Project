clear all, close all

% flynum="042_h_25_7mg"
flynumid=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal");
flynumid=flynumid(3:end);
for z=1:length(flynumid)
    close all
    flynum=flynumid(z).name;
    load("D:\PaulB\PaulB\fitteddata\"+flynum+"\fitted\stepFitGlobalARSLIP_v5.mat")

    % step1=load("D:\PaulB\PaulB\fitteddata\"+filenum+"\stepDataGlobalAligned_test_v4.mat")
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
    rsq=[];
    for j = 1:length(stepData)

        try
            rsqmat=corrcoef(stepData{1,j}.height,stepData{1,j}.ARSLIP.ysim(:,2));
            rsq=[rsq,rsqmat(1,2)^2];
            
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
    jsucc=1;
    for j = 1:length(stepData)
        try 
            corrcoef(stepData{1,j}.height,stepData{1,j}.ARSLIP.ysim(:,2));
        leglen=readtable("D:\PaulB\PaulB\Stick insect fits\mean_leg_segment_lengths_by_run_all.csv");
        midlen=sum(table2array(leglen([5*z-4:5*z],"mid_mean_mm")));
        frontlen=sum(table2array(leglen([5*z-4:5*z],"front_mean_mm")));
        hindlen=sum(table2array(leglen([5*z-4:5*z],"hind_mean_mm")));
        Vs=stepData{1,j}.vel; %might change to vel3D
        [~,eqidx]=max(stepData{1,j}.height);
        Req=[Req,stepData{1,j}.height(eqidx)];
        xeq=[xeq;stepData{1,j}.com_raw(eqidx,:)];
        if stepData{1,j}.leg.R1(1)==0
            xftemp=[xftemp;xeq(jsucc,:)-stepData{1,j}.rawleg.R1(eqidx,:)];
            xmtemp=[xmtemp;xeq(jsucc,:)-stepData{1,j}.rawleg.L2(eqidx,:)];
            xhtemp=[xhtemp;xeq(jsucc,:)-stepData{1,j}.rawleg.R3(eqidx,:)];

            distf=[distf,norm(stepData{1,j}.com_raw(eqidx,:)-stepData{1,j}.rawleg.R1(eqidx,:))];
            distm=[distm,norm(stepData{1,j}.com_raw(eqidx,:)-stepData{1,j}.rawleg.L2(eqidx,:))];
            disth=[disth,norm(stepData{1,j}.com_raw(eqidx,:)-stepData{1,j}.rawleg.R3(eqidx,:))];

        elseif stepData{1,j}.leg.L1(1)==0
            xftemp=[xftemp;xeq(jsucc,:)-stepData{1,j}.rawleg.L1(eqidx,:)];
            xmtemp=[xmtemp;xeq(jsucc,:)-stepData{1,j}.rawleg.R2(eqidx,:)];
            xhtemp=[xhtemp;xeq(jsucc,:)-stepData{1,j}.rawleg.L3(eqidx,:)];

            distf=[distf,norm(stepData{1,j}.com_raw(eqidx,:)-stepData{1,j}.rawleg.L1(eqidx,:))];
            distm=[distm,norm(stepData{1,j}.com_raw(eqidx,:)-stepData{1,j}.rawleg.R2(eqidx,:))];
            disth=[disth,norm(stepData{1,j}.com_raw(eqidx,:)-stepData{1,j}.rawleg.L3(eqidx,:))];
        else
            disp("weird happenings")
        end
        xf=[xf;norm((dot(xftemp(jsucc,:),Rhat(jsucc,:))/dot(Rhat(jsucc,:),Rhat(jsucc,:)))*Rhat(jsucc,:))];
        xm=[xm;norm((dot(xmtemp(jsucc,:),Rhat(jsucc,:))/dot(Rhat(jsucc,:),Rhat(jsucc,:)))*Rhat(jsucc,:))];
        xh=[xh;norm((dot(xhtemp(jsucc,:),Rhat(jsucc,:))/dot(Rhat(jsucc,:),Rhat(jsucc,:)))*Rhat(jsucc,:))];
        Rf=[Rf,norm([0,Req(jsucc)]-[xf(jsucc),0])];
        Rm=[Rm,norm([0,Req(jsucc)]-[xm(jsucc),0])];
        Rh=[Rh,norm([0,Req(jsucc)]-[xh(jsucc),0])];
        epsf=[epsf,(frontlen/Req(jsucc))/sqrt(1+xf(jsucc)^2)-1];  %TO BE CHANGED
        epsm=[epsm,(midlen/Req(jsucc))/sqrt(1+xm(jsucc)^2)-1];
        epsh=[epsh,(hindlen/Req(jsucc))/sqrt(1+xh(jsucc)^2)-1];
        jsucc=jsucc+1;
        end

    
    end
    lambda=xh./xf;
    figure
    scatter(lambda,rsq)
    xlabel("\lambda")
    ylabel("R^{2}")
    saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\Epsilon_graphs\" +flynum+ "_r_square_v4.png")



    % distf=(distf-min(distf))/frontlen;
    % distm=(distm-min(distm))/midlen;
    % disth=(disth-min(disth))/hindlen;
    % f=figure
    % subplot(1,3,1)
    % hold on
    % scatter(distm,distf)
    % plot(distm,distm)
    % xlabel("distance to middle")
    % ylabel("distance to front")
    % hold off
    % 
    % subplot(1,3,2)
    % hold on
    % scatter(distm,disth)
    % plot(distm,distm)
    % xlabel("distance to middle")
    % ylabel("distance to hind")
    % hold off
    % 
    % subplot(1,3,3)
    % hold on
    % scatter(distf,disth)
    % plot(distf,distf)
    % xlabel("distance to front")
    % ylabel("distance to hind")
    % hold off
    % f.Position(3:4) = [1500, 400]; % Width x Height in pixels
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\Epsilon_graphs\" +flynum+ "_raw_distance_v4.png")


    % f=figure
    % subplot(1,3,1)
    % hold on
    % scatter(epsm,epsf)
    % plot(epsm,epsm)
    % xlabel("\epsilon_m")
    % ylabel("\epsilon_f")
    % hold off
    % 
    % subplot(1,3,2)
    % hold on
    % scatter(epsm,epsh)
    % plot(epsm,epsm)
    % xlabel("\epsilon_m")
    % ylabel("\epsilon_h")
    % hold off
    % 
    % subplot(1,3,3)
    % hold on
    % scatter(epsf,epsh)
    % plot(epsf,epsf)
    % xlabel("\epsilon_f")
    % ylabel("\epsilon_h")
    % hold off
    % f.Position(3:4) = [1500, 400]; % Width x Height in pixels
    % saveas(gcf,"D:\PaulB\PaulB\fitting_graphs\fitgraph\Epsilon_graphs\" +flynum+ "_epsilons_v4.png")
end

close all, clear all
% flynum='042_h_25_7mg';
% flynums=["040_h_29_8mg";"041_h_31_8mg";"042_h_25_7mg"]
% flynums=["042_h_25_7mg"]
flynums=dir("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal_coxa");
flynums=flynums(3:end);

for z=1:length(flynums)
    stepData={}
    flynum=convertStringsToChars(flynums(z).name)
    csvpath=fullfile("D:\PaulB\PaulB\Stick insect fits\S_aeta_horizontal_coxa\"+ flynum +"\per_stride_timeseries_aligned","*.csv");
    files=dir(csvpath);
    meta=readtable(fullfile(files(end).folder,files(end).name));
    files=files(1:end-1);
    nums=[];
    for i=1:length(files)
        nums=[nums,str2double(extractBefore(extractAfter(fullfile(files(i).folder,files(i).name),"id_"),".csv"))];
    end
    [nums,idx]=sort(nums);
    files=files(idx);
    
    
    
    
    
    for kk=1:length(files)
        data=readtable(fullfile(files(kk).folder,files(kk).name));
        legs=table2array([data(:,"ssd_fr"),data(:,"ssd_mr"),data(:,"ssd_hr"),data(:,"ssd_fl"),data(:,"ssd_ml"),data(:,"ssd_hl")]);
        % legs=(legs-1)*-1;
        frames=table2array(data(:,"stride_pct"));
        
        %manual adjustment
        frames(1:100)=frames(1:100)*(table2array(meta(kk,"stride_duration"))/100);
        
        t=frames/75;
        heights=table2array(data(:,"com_z"));
        com=table2array(data(:,["com_x","com_z"]));
        com_raw=table2array(data(:,["com_x","com_y","com_z"]));
        rawlegsx=table2array(data(:,[5,8,11,14,17,20]));
        rawlegsy=table2array(data(:,[6,9,12,15,18,21]));
        rawlegsz=table2array(data(:,[7,10,13,16,19,22]));
        rawcoxax=table2array(data(:,["f_l_coxa_x","f_r_coxa_x","m_l_coxa_x","m_r_coxa_x","h_l_coxa_x","h_r_coxa_x"]));
        rawcoxay=table2array(data(:,["f_l_coxa_y","f_r_coxa_y","m_l_coxa_y","m_r_coxa_y","h_l_coxa_y","h_r_coxa_y"]));
        rawcoxaz=table2array(data(:,["f_l_coxa_z","f_r_coxa_z","m_l_coxa_z","m_r_coxa_z","h_l_coxa_z","h_r_coxa_z"]));
        RawcoxaR1=table2array(data(:,["f_r_coxa_x","f_r_coxa_y","f_r_coxa_z"]));
        RawcoxaR2=table2array(data(:,["m_r_coxa_x","m_r_coxa_y","m_r_coxa_z"]));
        RawcoxaR3=table2array(data(:,["h_r_coxa_x","h_r_coxa_y","h_r_coxa_z"]));
        RawcoxaL1=table2array(data(:,["f_l_coxa_x","f_l_coxa_y","f_l_coxa_z"]));
        RawcoxaL2=table2array(data(:,["m_l_coxa_x","m_l_coxa_y","m_l_coxa_z"]));
        RawcoxaL3=table2array(data(:,["h_l_coxa_x","h_l_coxa_y","h_l_coxa_z"]));

        RawR1=table2array(data(:,["f_r_claws_x","f_r_claws_y","f_r_claws_z"]));
        RawR2=table2array(data(:,["m_r_claws_x","m_r_claws_y","m_r_claws_z"]));
        RawR3=table2array(data(:,["h_r_claws_x","h_r_claws_y","h_r_claws_z"]));
        RawL1=table2array(data(:,["f_l_claws_x","f_l_claws_y","f_l_claws_z"]));
        RawL2=table2array(data(:,["m_l_claws_x","m_l_claws_y","m_l_claws_z"]));
        RawL3=table2array(data(:,["h_l_claws_x","h_l_claws_y","h_l_claws_z"]));
        heights=heights-min(min(rawlegsz));
        
        
        
        
        
        
        starts=[];
        if legs(1,1)==1
            starts=[starts,1];
        end
        if legs(1,4)==1
            starts=[starts,1];
        end
        for k = 1:height(legs)-1
            if legs(k+1,1)-legs(k,1)==1
                starts=[starts,k];
            end
            if legs(k+1,4)-legs(k,4)==1
                starts=[starts,k];
            end
        end
        starts=[starts,100];
        lens=[];
        puretri=zeros(length(starts)-1,1);
        triidx=[];
        for jj=1:length(starts)-1
            lens=[lens; starts(jj+1)-starts(jj)];
            for jjj=starts(jj):starts(jj+1)-1
                if (sum(legs(jjj,[1,3,5]))==3 & sum(legs(jjj,[2,4,6]))==0)|(sum(legs(jjj,[1,3,5]))==0 & sum(legs(jjj,[2,4,6]))==3) 
                    puretri(jj)=puretri(jj)+1;
                    triidx=[triidx,jjj];
                end
            end
        end
        % pcttri=puretri./lens;
        stends=[];
        try
            stends=[stends,triidx(1)];
        end
        for lw=1:length(triidx)-1
            if triidx(lw+1)-triidx(lw)~=1
                stends=[stends,triidx(lw),triidx(lw+1)];
            end
        end
        try
            stends=[stends,triidx(end)];
        end
        pcttri=[];
        triext=[];
        for z2=1:length(stends)/2
            bottom=0;
            if legs(stends(2*z2-1),1)==0
                if isempty(find(diff(legs([1:stends(2*z2-1)],1) ~= 0))) & legs(1,1)==0
                    triext=[triext,1];
                    triext=[triext,find(diff(legs([1:end],1) ~= 0))];
                    bottom=triext(end);
                end
                changeIdx = find(diff(legs([1:stends(2*z2-1)],1) ~= 0)) + 1;
                if ~isempty(changeIdx)
                    changeIdx=changeIdx(end);
                end
                temp=find(diff(legs([stends(2*z2-1):end],1) ~= 0)) + stends(2*z2-1);
                if ~isempty(temp)
                    changeIdx=[changeIdx,temp(1)];
                end

                triext=[triext,changeIdx(changeIdx~=bottom+1)];
                if legs(end,1)==0& isempty(find(diff(legs([stends(2*z2-1):end],1) ~= 0)))
                    triext=[triext,100];
                end
            elseif legs(stends(2*z2-1),4)==0
                if isempty(find(diff(legs([1:stends(2*z2-1)],4) ~= 0))) & legs(1,4)==0
                    triext=[triext,1];
                    triext=[triext,find(diff(legs([1:end],4) ~= 0))];
                    bottom=triext(end);
                end
                changeIdx = find(diff(legs([1:stends(2*z2-1)],4) ~= 0)) + 1;
                if ~isempty(changeIdx)
                    changeIdx=changeIdx(end);
                end
                temp=find(diff(legs([stends(2*z2-1):end],4) ~= 0)) + stends(2*z2-1);
                if ~isempty(temp)
                    changeIdx=[changeIdx,temp(1)];
                end

                triext=[triext,changeIdx(changeIdx~=bottom+1)];
                if legs(end,4)==0 & isempty(find(diff(legs([stends(2*z2-1):end],4) ~= 0)))
                    triext=[triext,100];
                end
            else
                display("something odd")
            end
            pcttri=[pcttri,(stends(2*z2)-stends(2*z2-1))/(triext(2*z2)-triext(2*z2-1))];
        end
        pureTriStarts=[];
        pureTriEnds=[];
        PTR=0;
        comVel=[];
        velz=[];
        comVely=[];
        for j=1:length(com(:,1))-1
            comVel=[comVel;norm(com(j+1,:)-com(j,:))/(t(j+1)-t(j))];
            velz=[velz;norm(heights(j+1,:)-heights(j,:))/(t(j+1)-t(j))];
        end
        comVel=[comVel; comVel(end)]; %duplicating last entry so the sizes line up. Will change this later
        velz=[velz;velz(end)]; %duplicating last entry so the sizes line up. Will change this later
        filenum=extractAfter(extractBefore(flynum,"mg"),"h_");
        % stends=[15,52,68,100,114,148,163,200,218,250,260,300,312,350,366,400,416,452,463,500];
        % stends=stends-1134;
        if length(stends)~=0
            for ii=0:(length(stends)/2)-1
                leg=struct;
                leg.R1=legs(stends(2*ii+1):stends(2*ii+2),1);
                leg.R2=legs(stends(2*ii+1):stends(2*ii+2),2);
                leg.R3=legs(stends(2*ii+1):stends(2*ii+2),3);
                leg.L1=legs(stends(2*ii+1):stends(2*ii+2),4);
                leg.L2=legs(stends(2*ii+1):stends(2*ii+2),5);
                leg.L3=legs(stends(2*ii+1):stends(2*ii+2),6);
                clawsrawleg=struct;
                rawleg.R1=RawR1(stends(2*ii+1):stends(2*ii+2),:);
                rawleg.R2=RawR2(stends(2*ii+1):stends(2*ii+2),:);
                rawleg.R3=RawR3(stends(2*ii+1):stends(2*ii+2),:);
                rawleg.L1=RawL1(stends(2*ii+1):stends(2*ii+2),:);
                rawleg.L2=RawL2(stends(2*ii+1):stends(2*ii+2),:);
                rawleg.L3=RawL3(stends(2*ii+1):stends(2*ii+2),:);

                rawlegext.R1=RawR1(triext(2*ii+1):triext(2*ii+2),:);
                rawlegext.R2=RawR2(triext(2*ii+1):triext(2*ii+2),:);
                rawlegext.R3=RawR3(triext(2*ii+1):triext(2*ii+2),:);
                rawlegext.L1=RawL1(triext(2*ii+1):triext(2*ii+2),:);
                rawlegext.L2=RawL2(triext(2*ii+1):triext(2*ii+2),:);
                rawlegext.L3=RawL3(triext(2*ii+1):triext(2*ii+2),:);


                rawcoxa.R1=RawcoxaR1(stends(2*ii+1):stends(2*ii+2),:);
                rawcoxa.R2=RawcoxaR2(stends(2*ii+1):stends(2*ii+2),:);
                rawcoxa.R3=RawcoxaR3(stends(2*ii+1):stends(2*ii+2),:);
                rawcoxa.L1=RawcoxaL1(stends(2*ii+1):stends(2*ii+2),:);
                rawcoxa.L2=RawcoxaL2(stends(2*ii+1):stends(2*ii+2),:);
                rawcoxa.L3=RawcoxaL3(stends(2*ii+1):stends(2*ii+2),:);

                tout=t(stends(2*ii+1):stends(2*ii+2));
                tmean=mean(tout);
                tout=tout-tmean;
                comsplit=com(stends(2*ii+1):stends(2*ii+2),:);
                comsplit(:,1)=(comsplit(:,1)-comsplit(1,1))*-1;
                comsplit(:,2)=comsplit(:,2)-min(min(rawlegsz));
                % com_y(:,1)=com_y(:,1)-min(min(com_y(:,1)));
                % com_y(:,2)=com_y(:,2)-min(min(rawlegsy));
                legext=struct;
                legext.R1=legs(triext(2*ii+1):triext(2*ii+2),1);
                legext.R2=legs(triext(2*ii+1):triext(2*ii+2),2);
                legext.R3=legs(triext(2*ii+1):triext(2*ii+2),3);
                legext.L1=legs(triext(2*ii+1):triext(2*ii+2),4);
                legext.L2=legs(triext(2*ii+1):triext(2*ii+2),5);
                legext.L3=legs(triext(2*ii+1):triext(2*ii+2),6);
                toutext=t(triext(2*ii+1):triext(2*ii+2));
                toutext=toutext-tmean;
                avgVel=mean(comVel(stends(2*ii+1):stends(2*ii+2)));
                % avgVel=vecnorm(comsplit(end,:)-comsplit(1,:),2,2)/(tout(end)-tout(1));
                outmat.height=heights(stends(2*ii+1):stends(2*ii+2));
                outmat.time=tout;
                outmat.com=comsplit;
                outmat.com_raw=com_raw(stends(2*ii+1):stends(2*ii+2),:);
                outmat.com_rawext=com_raw(triext(2*ii+1):triext(2*ii+2),:);
                outmat.avgVel=avgVel;
                outmat.vel=comVel(stends(2*ii+1):stends(2*ii+2));
                outmat.velext=comVel(triext(2*ii+1):triext(2*ii+2));
                outmat.vel3D=[comVel(stends(2*ii+1):stends(2*ii+2)),velz(stends(2*ii+1):stends(2*ii+2))];
                outmat.vel3Dext=[comVel(triext(2*ii+1):triext(2*ii+2)),velz(triext(2*ii+1):triext(2*ii+2))];
                outmat.pureTriStarts=pureTriStarts;
                outmat.pureTriEnds=pureTriEnds;
                outmat.PTR=PTR;
                outmat.leg=leg;
                outmat.legext=legext;
                outmat.toutext=toutext;
                outmat.rawleg=rawleg;
                outmat.rawlegext=rawlegext;
                outmat.rawcoxa=rawcoxa;
                outmat.len=lens(ii+1);
                outmat.pcttri=pcttri(ii+1);
                outmat.tripod=struct;
                outmat.tripod.yMid=heights(floor((stends(2*ii+1)+stends(2*ii+2))/2));
                outmat.tripod.L=heights(floor((stends(2*ii+1)+stends(2*ii+2))/2));
                outmat.stridenum=nums(kk);
                stepData{1,2*kk+ii-1}=outmat;
            end
        end
    end
    stepData = stepData(~cellfun('isempty', stepData));
    lvec=[];
    lproj=[];
    Rhat=[];
    L=[];
    LR=[];
    FM=[];
    MH=[];
    for j = 1:length(stepData)
    
        step2=stepData{1,j};
        Rhat=[Rhat; step2.com_raw(end,:)-step2.com_raw(1,:)];
    
        if step2.leg.R1(1)==1
            lvec=[lvec; step2.rawleg.R1(1,:)-step2.rawleg.R3(1,:)];
            lproj=[lproj;(dot(lvec(j,:),Rhat(j,:))/(norm(Rhat(j,:))^2))*Rhat(j,:)];
        end
        if step2.leg.L1(1)==1
            lvec=[lvec; step2.rawleg.L1(1,:)-step2.rawleg.L3(1,:)];
            lproj=[lproj;(dot(lvec(j,:),Rhat(j,:))/(norm(Rhat(j,:))^2))*Rhat(j,:)];
        end
        L=[L,norm(lproj(j,:))/2];
        stepData{1,j}.tripod.L=L(j);
    end
    mkdir("D:\PaulB\PaulB\fitteddata\"+flynum)
    save("D:\PaulB\PaulB\fitteddata\"+flynum+"\stepDataGlobalAligned_coxa_v3.mat",'stepData','-mat')
end
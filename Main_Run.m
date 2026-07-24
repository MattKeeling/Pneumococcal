%% SIMULATE THE DYNAMICS 2000-2023

clear 
load Main_Parameters.mat

% Note we do not have to load initial conditions but it makes the
% simulations way faster.
load InitialConditions.mat

[meanInf, ~] = RunForward(PopSizes, MixingMatrix, Beta, BetaA, BetaCOVID, omegaA*omega, OmegaA*Omega, GammaA*Gamma, RhoVT, RhoVT2, 0, Fitness, full(sparse(zx,zy,ZZ,26,26)), [191 7; 517+61+214 13], Initial_Conditions);    

% Scale to account for changing reporting, testing and population sizes
ScaledInf=meanInf(1:24,:).*Detection2(1:24,:);
UnScaledInf=meanInf(1:24,:);
% Include the action of PPV23 for the next 100 years
ScaledInf2=IncludePPV23(ScaledInf,[],[],2126,[]);  
UnScaledInf2=IncludePPV23(UnScaledInf,[],[],2126,[]);  

Yearly_Carriage=zeros(24,9,26);
for y=1:24, for i=1:26
        Yearly_Carriage(y,:,i)=squeeze(UnScaledInf2(y,9*i+[1:9]-9))';
end, end
EstimatedIPD=Get_IPD(ScaledInf2,CaseCarrier,CaseCarrierA,na,ns);

for a=1:9, for i=1:26
        EstimatedCAP(:,a,i)=Yearly_Carriage(:,a,i)*Ga(a)*gi(i);
end, end


figure(1); clf; set(gcf,'Position',[9 173 1955 1159]);
Col=jet(6); Col(5,:)=Col(6,:); Col(6,:)=[1 0 0];

PlotTypes=[1:26]; PlotTypes(2)=[]; % don't plot type 2
% First plot the legend
ages={'<2','2-4','5-14','15-44','45-64','65+'};
subplot(6,5,1);
for a=1:6
    h(a)=plot(0,a,'o','MarkerFaceColor',Col(a,:),'MarkerEdgeColor',0.7*Col(a,:),'MarkerSize',8); hold on
    text(1,a,['Age ' ages{a}],'HorizontalAlignment','left','VerticalAlignment','middle','FontSize',12);
end
hold off
axis([-2.5 5 0 7]); axis off;
% Plot the serotypes
for i=1:25
    subplot(6,5,i+1);
    % transform to same age-groups as UKHSA data
    Transformed=squeeze(EstimatedIPD(:,:,PlotTypes(i))); Transformed(:,1)=sum(Transformed(:,1:3),2); Transformed(:,8)=sum(Transformed(:,8:9),2); Transformed(:,[2 3 9])=0;
    for a=1:6
        semilogy([2000:2023],Transformed(:,a),'-','Color',Col(a,:),'LineWidth',2); hold on
    end
    Transformed=squeeze(Jittered_IPD(:,:,PlotTypes(i))); Transformed(:,1)=sum(Transformed(:,1:3),2); Transformed(:,8)=sum(Transformed(:,8:9),2); Transformed(:,[2 3 9])=0;
    for a=1:6
        semilogy([2000:2023],Transformed(:,a),'o','MarkerFaceColor',Col(a,:),'MarkerEdgeColor',0.8*Col(a,:));
    end
    text(2023,300,SeroTypeNames{i},'HorizontalAlignment','right','VerticalAlignment','top','FontSize',16);
    hold off
    xlim([1999.5 2023.5]); ylim([0.5 300]);
end
% Now plot the combinations
VT=[7 13 20 0]; VName={'PCV7','PCV13','PCV20','NVT'};
for i=1:4
    subplot(6,5,26+i);
    types=find(SeroTypeVacc==VT(i));
    Transformed=squeeze(sum(EstimatedIPD(:,:,types),3)); Transformed(:,1)=sum(Transformed(:,1:3),2); Transformed(:,8)=sum(Transformed(:,8:9),2); Transformed(:,[2 3 9])=0;
    for a=1:6
        semilogy([2000:2023],Transformed(:,a),'-','Color',Col(a,:),'LineWidth',2); hold on
    end
    Transformed=squeeze(sum(Jittered_IPD(:,:,types),3)); Transformed(:,1)=sum(Transformed(:,1:3),2); Transformed(:,8)=sum(Transformed(:,8:9),2); Transformed(:,[2 3 9])=0;
    for a=1:6
        semilogy([2000:2023],Transformed(:,a),'o','MarkerFaceColor',Col(a,:),'MarkerEdgeColor',0.8*Col(a,:));
    end
    text(2023,1,VName{i},'HorizontalAlignment','right','VerticalAlignment','bottom','FontSize',16);
    hold off
    xlim([1999.5 2023.5]); ylim([0.5 800]);
end
subplot(6,5,3); title('IPD Cases','FontSize',24);



%% NOW EXPLORE SOME DIFFERENT SCENARIOS AND COMPUTE THE WILLINGNESS TO PAY

clear 
load Main_Parameters.mat

% Note we do not have to load initial conditions but it makes the
% simulations way faster.
load InitialConditions.mat

% Run four strategies and calculate the discounted number of IPD and CAP
% cases.

for Q=1:4  %1:9 % Different scenarios.
    
    % Q=1 keep with PCV13 and PPV23
    if Q==1
        fprintf('Running PCV13 and PPV23\n');
        [meanInf, ~] = RunForward(PopSizes, MixingMatrix, Beta, BetaA, BetaCOVID, omegaA*omega, OmegaA*Omega, GammaA*Gamma, RhoVT, RhoVT2, 0, Fitness, full(sparse(zx,zy,ZZ,26,26)), [191 7; 517+61+214 13; 51*52 13], Initial_Conditions);    
    end
    
    % Q=2 keep with PPV23 but switch to PCV20 for infants
    if Q==2
        fprintf('Running PCV20 and PPV23\n');
        [meanInf, ~] = RunForward(PopSizes, MixingMatrix, Beta, BetaA, BetaCOVID, omegaA*omega, OmegaA*Omega, GammaA*Gamma, RhoVT, RhoVT2, 0, Fitness, full(sparse(zx,zy,ZZ,26,26)), [191 7; 517+61+214 13; 51*52 20], Initial_Conditions);    
    end
    
    % Q=3 keep with PCV13 but switch to PCV20 in the elderly at 72% uptake
    if Q==3
        fprintf('Running PCV13 and PCV20\n');
        [meanInf, ~] = RunForward(PopSizes, MixingMatrix, Beta, BetaA, BetaCOVID, omegaA*omega, OmegaA*Omega, GammaA*Gamma, RhoVT, RhoVT2, 0.72, Fitness, full(sparse(zx,zy,ZZ,26,26)), [191 7; 517+61+214 13; 51*52 13], Initial_Conditions);    
    end
    
    % Q=4 switch to PCV20 in both infants and elderly
    if Q==4
        fprintf('Running PCV20 and PCV20\n');
        [meanInf, ~] = RunForward(PopSizes, MixingMatrix, Beta, BetaA, BetaCOVID, omegaA*omega, OmegaA*Omega, GammaA*Gamma, RhoVT, RhoVT2, 0.72, Fitness, full(sparse(zx,zy,ZZ,26,26)), [191 7; 517+61+214 13; 51*52 20], Initial_Conditions);    
    end
      
    LT=size(meanInf,1);
    ScaledInf=meanInf.*DetectionL2(1:LT,:);
    UnScaledInf=meanInf;
    if Q==1 || Q==2 % Include the action of PPV23 for the next 100 years
        ScaledInf2=IncludePPV23(ScaledInf,[],[],2126,[]);
        UnScaledInf2=IncludePPV23(UnScaledInf,[],[],2126,[]);
    else  %otherwise stop in 2026
        ScaledInf2=IncludePPV23(ScaledInf,[],[],2026,[]);
        UnScaledInf2=IncludePPV23(UnScaledInf,[],[],2026,[]);
    end
    
    Yearly_Carriage=zeros(LT,9,26);
    for y=1:LT
        for i=1:26
            Yearly_Carriage(y,:,i)=squeeze(UnScaledInf2(y,9*i+[1:9]-9))';
        end
    end
    EstimatedIPD=Get_IPD(UnScaledInf2,CaseCarrier,CaseCarrierA,na,ns);
    
    for a=1:9
        for i=1:26
            EstimatedCAP(:,a,i)=Yearly_Carriage(:,a,i)*Ga(a)*gi(i);
        end
    end
    
    Horizon=[5 10 25 50];
    for H=1:4
        y=[1:Horizon(H)]; Discounting=(1-0.035).^(y-1)';
        for a=1:9
            DiscountedIPD(Q,a,H)=sum(Discounting.*squeeze(sum(EstimatedIPD(y+26,a,:),[2 3])));
            DiscountedCAP(Q,a,H)=sum(Discounting.*squeeze(sum(EstimatedCAP(y+26,a,:),[2 3])));
        end
        Num_Infant_Vacc(Q,H)=sum(Discounting.*2.*0.93.*Fpop(3,y+26)');
        Num_Elderly_Vacc(Q,H)=sum(Discounting.*0.72.*Fpop(7,y+26)'*52/1308.8);
    end
end

load Net_Monetary_Impact
%load Alternative_Net_Monetary_Impact

%WTP PCV13&PPV23 to PCV20&PPV23
WTP(1,:)=(NMI_IPD*squeeze(DiscountedIPD(1,:,:))+NMI_CAP*squeeze(DiscountedCAP(1,:,:))-NMI_IPD*squeeze(DiscountedIPD(2,:,:))-NMI_CAP*squeeze(DiscountedCAP(2,:,:)))./Num_Infant_Vacc(2,:);
%WTP PCV13&PPV23 to PCV13&PCV20
WTP(2,:)=(NMI_IPD*squeeze(DiscountedIPD(1,:,:))+NMI_CAP*squeeze(DiscountedCAP(1,:,:))-NMI_IPD*squeeze(DiscountedIPD(3,:,:))-NMI_CAP*squeeze(DiscountedCAP(3,:,:)))./Num_Elderly_Vacc(3,:);
%WTP PCV13&PPV23 to PCV20&PCV20
WTP(3,:)=(NMI_IPD*squeeze(DiscountedIPD(1,:,:))+NMI_CAP*squeeze(DiscountedCAP(1,:,:))-NMI_IPD*squeeze(DiscountedIPD(4,:,:))-NMI_CAP*squeeze(DiscountedCAP(4,:,:)))./(Num_Infant_Vacc(4,:)+Num_Elderly_Vacc(4,:));
%WTP PCV20&PPV23 to PCV20&PCV20
WTP(4,:)=(NMI_IPD*squeeze(DiscountedIPD(2,:,:))+NMI_CAP*squeeze(DiscountedCAP(2,:,:))-NMI_IPD*squeeze(DiscountedIPD(4,:,:))-NMI_CAP*squeeze(DiscountedCAP(4,:,:)))./Num_Elderly_Vacc(4,:);
%WTP PCV13&PPV20 to PCV20&PCV20
WTP(5,:)=(NMI_IPD*squeeze(DiscountedIPD(3,:,:))+NMI_CAP*squeeze(DiscountedCAP(3,:,:))-NMI_IPD*squeeze(DiscountedIPD(4,:,:))-NMI_CAP*squeeze(DiscountedCAP(4,:,:)))./Num_Infant_Vacc(4,:);

%%
figure(1); clf; set(gcf,'position',[356 303 1252 707]);
bar(WTP);
set(gca,'XTick',[1:5],'XTickLabel','','FontSize',14); Y=-1;
text(1,Y,{'{\bfPCV13} & PPV23','to','{\bfPCV20} & PPV23'},'HorizontalAlignment','center','VerticalAlignment','top','FontSize',16);
text(2,Y,{'PCV13 & {\bfPPV23}','to','PCV13 & {\bfPPV23}'},'HorizontalAlignment','center','VerticalAlignment','top','FontSize',16);
text(3,Y,{'{\bfPCV13} & {\bfPPV23}','to','{\bfPCV20} & {\bfPCV20}'},'HorizontalAlignment','center','VerticalAlignment','top','FontSize',16);
text(4,Y,{'PCV20 & {\bfPPV23}','to','PCV20 & {\bfPCV20}'},'HorizontalAlignment','center','VerticalAlignment','top','FontSize',16);
text(5,Y,{'{\bfPCV13} & PCV20','to','{\bfPCV20} & PCV20'},'HorizontalAlignment','center','VerticalAlignment','top','FontSize',16);
ylabel('Willingness to Pay Threshold per dose (£)','FontSize',18);

    
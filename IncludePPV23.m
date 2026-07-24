function [ScaledInf]=IncludePPV23(ScaledInf,Ages,Start,Finish, Uptake)

ye=size(ScaledInf,1);  % ye=1 = 2000
na=9;

if nargin<2 || isempty(Ages)
    Ages=[65 67 75];
end
if nargin<3 || isempty(Start)
    Start=[2006]+0*Ages;
end
if nargin<4 || isempty(Finish)
    Finish=(1999+ye+1)+0*Ages;
end
if nargin<5 || isempty(Uptake)
    Uptake=[0.3 0.35 0.2];
end

Start(Start>1999)=Start(Start>1999)-1999;
Finish(Finish>1999)=Finish(Finish>1999)-1999;
if length(Start)==1 & length(Ages)>1
    Start=Start+0*Ages;
end
if length(Finish)==1 & length(Ages)>1
    Finish=Finish+0*Ages;
end


%SeroTypeNames={'1','2','3','4','5','6A','6B','6C','7F','8','9N','9V','10A','11A','12F','14','15B','17F','18C','19A','19F','20','22F','23F','33F','Others'};

PPVSerotypes=ones(1,26); PPVSerotypes([6 8 26])=0;

Pop65plus=[603109 578012 553467 551880 539339 520910 520567 524680 533111 558468 599470 451879 430771 421021 380639 330970 286768 288665 275638 255632 230387 204960 181186 154369 133640 104070 104070 104070 104070 104070];

% See Djennad 2018 Effectiveness of 23-Valent Polysaccharide Pneumococcal Vaccine and Changes in Invasive Pneumococcal Disease Incidence from 2000 to 2017 in Those Aged 65 and Over in England and Wales
%Protection=[41 41 34 34 34 23 23 23 23 23 15 15 15 15 15 15 15 10 10 10 10 10 10 10 10 10 10 10 10 10]/100;
Protection=[41 41 34 34 34 23 23 23 23 23 20 20 20 20 20 20 20]/100;


num_protection=zeros(ye,length(Pop65plus));

tUptake=0.33*[32*3 39:7:62 64:2:72 73:85]/100; tAges=64+[1:length(tUptake)];

for a=1:length(tAges)
    for y=([2003:2005]-1999)
        for p=1:length(Protection)
            z=y+p-1;
            if z<=ye & tAges(a)+p-65<=length(Pop65plus)
                num_protection(z,tAges(a)+p-65)=num_protection(z,tAges(a)+p-65) + tUptake(a)*Pop65plus(tAges(a)+p-65)*Protection(p);
            end
        end
    end
end

    
for a=1:length(Ages)
    for y=Start(a):Finish(a)
        for p=1:length(Protection)
            z=y+p-1;
            if z<=ye & Ages(a)+p-65<=length(Pop65plus)
                 num_protection(z,Ages(a)+p-65)=num_protection(z,Ages(a)+p-65) + Uptake(a)*Pop65plus(Ages(a)+p-65)*Protection(p);
            end
        end
    end
end
  
a=8;
P=sum(num_protection(:,1:10),2)/sum(Pop65plus(1:10));
ScaledInf(1:ye,na*[0:25]+a)=ScaledInf(1:ye,na*[0:25]+a) .* (1-(P*PPVSerotypes));

a=9;
P=sum(num_protection(:,11:end),2)/sum(Pop65plus(11:end));
ScaledInf(1:ye,na*[0:25]+a)=ScaledInf(1:ye,na*[0:25]+a) .* (1-(P*PPVSerotypes));









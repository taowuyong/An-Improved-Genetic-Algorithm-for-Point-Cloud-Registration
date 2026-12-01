%GA-1PRANSAC
pr=0.49491739;
aa=0.7;       %% parameter
K1=10;   %% parameter
angle=0.1; %% parameter
distance=0.003; %% parameter
str1=strcat ('D:\code\data\UWA3M\parasaurolophus\chef_view1.ply');
str2=strcat ('D:\code\data\UWA3M\parasaurolophus\chef_view2.ply');
pcloud1=pcread(str1);
pcloud2=pcread(str2);
PC1=pcloud1.Location;
PC2=pcloud2.Location;
keypointcloud1 = pcdownsample(pcloud1,'gridAverage',7*pr);
keypoint1=keypointcloud1.Location;
[n1 m1]=size(keypoint1);
RR=15*pr;
[idx1,dist1]=rangesearch(PC1,keypoint1,RR);
MV1=[];
MDV1=[];
for i=1:n1
    KNN=PC1(idx1{i},:);
    d=dist1{i};
    [V] = LRF_TriLCI(KNN,RR,d,keypoint1(i,:));
    MV1=[MV1;V];
    [DV] = Tri_LCI(KNN,keypoint1(i,:),V,RR);
    MDV1=[MDV1;DV];
end
keypointcloud2 = pcdownsample(pcloud2,'gridAverage',7*pr);
keypoint2=keypointcloud2.Location;
[n2 m2]=size(keypoint2);
[idx2,dist2]=rangesearch(PC2,keypoint2,RR);
MV2=[];
MDV2=[];
for i=1:n2
    KNN=PC2(idx2{i},:);
    d=dist2{i};
    [V] = LRF_TriLCI(KNN,RR,d,keypoint2(i,:));
    MV2=[MV2;V];
    [DV] = Tri_LCI(KNN,keypoint2(i,:),V,RR);
    MDV2=[MDV2;DV];
end
[idxx distt]=knnsearch(MDV1,MDV2,'k',2);
Mmatch=[];
for i=1:n2
    if distt(i,1)/distt(i,2)<=0.9
        match=[idxx(i,1) i];
        Mmatch=[Mmatch;match];
    end
end
[n3 m3]=size(Mmatch);   %%Mmatch is the initial correspondence set. 
%GA-1PRANSAC begins
MT=[];
Mnoverlap=[];
for i=1:n3
    R=MV2(Mmatch(i,2)*3-2:Mmatch(i,2)*3,:)*MV1(Mmatch(i,1)*3-2:Mmatch(i,1)*3,:)';
    t=keypoint2(Mmatch(i,2),:)'-R*keypoint1(Mmatch(i,1),:)';
    keypoint1t=keypoint1*R'+ones(n1,1)*t';
    [idP1 distP1]=rangesearch(PC2,keypoint1t,3*pr);
    noverlap=0;
    for k=1:n1
        if length(idP1{k})>0
            noverlap=noverlap+1;
        end
    end
    Mnoverlap=[Mnoverlap noverlap];
    beta=asin(R(1,3));
    alpha=-atan2(R(2,3),R(3,3));
    gama=-atan2(R(1,2),R(1,1));
    T=[alpha beta gama t'];
    MT=[MT;T];
end
[MnoverlapS indMnoverlap]=sort(Mnoverlap,'descend');
BestMT=MT(indMnoverlap(1:K1),:);
for i=1:2000
    BestMTA=BestMT;
    for j=1:K1-1
        T1=BestMTA(j,:);
        for k=j+1:K1
            T2=BestMTA(k,:);
            C1=aa*T1+(1-aa)*T2;
            C2=aa*T2+(1-aa)*T1;
            BestMTA=[BestMTA;C1;C2];
        end
    end
    [n4 m4]=size(BestMTA);
    error=[random('norm',0,angle*pi/180,n4,3) random('norm',0,distance*pr,n4,3)];
    BestMTm=BestMTA+error;
    BestMnoverlap=[];
    for j=1:n4
        a=BestMTm(j,1);
        b=BestMTm(j,2);
        c=BestMTm(j,3);
        Rx=[1 0 0;0 cos(a) -sin(a);0 sin(a) cos(a)];
        Ry=[cos(b) 0 sin(b);0 1 0;-sin(b) 0 cos(b)];
        Rz=[cos(c) -sin(c) 0;sin(c) cos(c) 0;0 0 1];
        R=Rx*Ry*Rz;
        t=BestMTm(j,4:6);
        keypoint1t=keypoint1*R'+ones(n1,1)*t;
        [idP1 distP1]=rangesearch(PC2,keypoint1t,3*pr);
        noverlap=0;
        for k=1:n1
            if length(idP1{k})>0
                noverlap=noverlap+1;
            end
        end
        BestMnoverlap=[BestMnoverlap noverlap];
    end
    [BestMnoverlapS indBestMnoverlap]=sort(BestMnoverlap,'descend');
    BestMTC=BestMTm(indBestMnoverlap(1:K1),:);
    if norm(mean(BestMTC)-mean(BestMT))<0.01
        break
    end
    BestMT=BestMTC;
end
T=BestMT(1,:);
a=T(1);
b=T(2);
c=T(3);
Rx=[1 0 0;0 cos(a) -sin(a);0 sin(a) cos(a)];
Ry=[cos(b) 0 sin(b);0 1 0;-sin(b) 0 cos(b)];
Rz=[cos(c) -sin(c) 0;sin(c) cos(c) 0;0 0 1];
RR=Rx*Ry*Rz;   %%RR is the rotation matrix
tt=T(4:6);     %%tt is the translation vector
%GA-1PRANSAC ends
[n m]=size(PC1);
PC1t=PC1*RR'+ones(n,1)*tt;
plot3(PC1t(:,1),PC1t(:,2),PC1t(:,3),'.b','MarkerSize',1);
hold on;
plot3(PC2(:,1),PC2(:,2),PC2(:,3),'.g','MarkerSize',1);
set(gca,'DataAspectRatio',[1 1 1]);
axis off

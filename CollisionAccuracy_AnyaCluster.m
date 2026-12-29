function [focal,CloudIncluing,indexdatacloud,t,node, jointrule_coll] = CollisionAccuracy_AnyaCluster(AimCollisionTime, x)  

%%
[~,KK]=size(x);

CloudIncluing = {};

k=1;
node=1;
M(node,1)=1;
localmean(:,node)=x(:,k);
localvar(node,1)=norm(x(:,k))^2;

or=0.5;
rou(node,1)=or;
globalmean=x(:,k);
globalvar=norm(x(:,k))^2;
globalgama=1;
globalgamastar(node,1)=globalgama;
focal(:,node)=x(:,k);
CloudIncluing{node,1} = k;


for k=2:KK
    
    dist=pdist2(x(:,k)',focal','euclidean').^2;
    [deltamin,dl]=min(dist);

    globalmean=(k-1)/k*globalmean+1/k*x(:,k);
    globalvar=(k-1)/k*globalvar+1/k*norm(x(:,k))^2;
    temp3=localmean-repmat(globalmean,1,node);
    temp4=globalvar-norm(globalmean)^2;
    globalgamastar=(temp4)./(sum(temp3.^2,1)'+temp4);
    globalgama=(temp4)/(norm((x(:,k)-globalmean))^2+temp4);

    if ((globalgama>max(globalgamastar)) || (globalgama<min(globalgamastar))) && (rou(dl)<sqrt(deltamin))
        node=node+1;
        CloudIncluing{node,1} = k;
        focal(:,node)=x(:,k);
        M(node,1)=1;
        globalgamastar(node,1)=globalgama;
        localmean(:,node)=x(:,k);
        localvar(node,1)=norm(x(:,k))^2;
        rou(node,1)=or;
    else
        CloudIncluing{dl,1} = [CloudIncluing{dl,1};k];
        M(dl,1)=M(dl,1)+1;
        localmean(:,dl)=(M(dl,1)-1)/M(dl,1)*localmean(:,dl)+1/M(dl,1)*x(:,k);
        localvar(dl,1)=(M(dl,1)-1)/M(dl,1)*localvar(dl,1)+1/M(dl,1)*norm(x(:,k))^2;
        rou(dl,1)=0.5*(rou(dl,1)+sqrt(localvar(dl,1)-norm(localmean(:,dl))^2));

    end
end
%% 拆分数据云
%碰撞的时刻
AimCollisionTime_train = AimCollisionTime(AimCollisionTime<=34560);
%不碰撞的时刻
AimCollisionTime_test = AimCollisionTime(AimCollisionTime>34560);

% 生成逻辑向量（标记每个数组是否包含目标数）
isMemberVec = cellfun(@(z) ismember(AimCollisionTime_train, z), CloudIncluing, 'UniformOutput', false);

% 找出需要分裂的数据云
matrixData = cell2mat(isMemberVec');
[rowIndex, cloudIndex] = find(matrixData);
indexdatacloud = zeros(length(AimCollisionTime_train),1);
indexdatacloud(rowIndex) = cloudIndex;


alreadycloud = [];
t = 0;
alreadyrule = [];
for s = length(indexdatacloud):-1:1
    aimCloudIncluing = CloudIncluing{indexdatacloud(s,1),1};
    val_index = find(aimCloudIncluing == AimCollisionTime_train(s,1));

    if ismember(indexdatacloud(s,1),alreadycloud)  
        alreadyindex = find(alreadycloud==indexdatacloud(s,1));
        CloudIncluing{node+alreadyindex,1} = [CloudIncluing{node+alreadyindex,1};AimCollisionTime_train(s,1)];    % 成员
        alreadyrule = [alreadyrule;alreadyindex];
    else
        t = t+1;
        %建立新的数据云
        CloudIncluing{node+t,1} = AimCollisionTime_train(s,1);    % 成员
        alreadycloud = [alreadycloud,indexdatacloud(s,1)];
        alreadyrule = [alreadyrule;t];
    end
    aimCloudIncluing(val_index)=[]; % 清除需要分裂的样本点
    CloudIncluing{indexdatacloud(s,1),1} = aimCloudIncluing;
end

% 更新需要分裂数据云的中心
indexunique = unique(indexdatacloud);
for i = 1:length(indexunique)
    focal(:,indexunique(i,1)) = mean(x(:,CloudIncluing{indexunique(i,1),1}),2);
end

for j = 1:t
    % 新增焦点的取离均值最近的点
    focal(:,node+j) = mean(x(:,CloudIncluing{node+j,1}),2);
end

% 碰撞规则形成
jointrule_coll = [];
for r = 1:length(indexdatacloud)
    jointrule_coll = [jointrule_coll,focal(:,node+alreadyrule(r,1))];
end


end



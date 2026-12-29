clear;clc;
CurrentId = 0;
Currentdatatable = readtable(['.\data_example\',num2str(CurrentId),'.CSV']);
Currentdata = [Currentdatatable.x, Currentdatatable.y, Currentdatatable.z, Currentdatatable.Vx, Currentdatatable.Vy, Currentdatatable.Vz];

[TimeSeries, ~] = size(Currentdata);
% 预分配碰撞风险矩阵
Pc_risk = zeros(TimeSeries,599);

% 碰撞风险
lvlh = diag([100 400 200].^2); 
rSatellite = 10; 
for AimId = 1:599
    disp(['正在处理第',num2str(AimId),'个卫星！'])
    Aimdatatable = readtable(['..\data_example\',num2str(AimId),'.CSV']);
    Aimdata = [Aimdatatable.x, Aimdatatable.y, Aimdatatable.z, Aimdatatable.Vx, Aimdatatable.Vy, Aimdatatable.Vz];
    
    for t = 1:TimeSeries
        %  disp(['正在处理第',num2str(t),'时刻！'])
        %% 计算碰撞风险
        % object 1: 
        r1 = Currentdata(t,1:3)';
        v1 = Currentdata(t,4:6)';
        x1 = r1/vecnorm( r1 ); 
        h1 = cross( r1, v1 ); 
        z1 = h1/vecnorm(h1);
        y1 = cross( z1, x1 ); 
        A1 = [x1'; y1'; z1'];  
        cov1_icrf = A1'*lvlh*A1;
        % object 2: 
        r2 = Aimdata(t,1:3)';
        v2 = Aimdata(t,4:6)';
        x2 = r2/vecnorm( r2 ); 
        h2 = cross( r2, v2 ); 
        z2 = h2/vecnorm(h2);
        y2 = cross( z2, x2 ); 
        A2 = [x2'; y2'; z2'];  
        cov2_icrf = A2'*lvlh*A2;
        
        [Pcmax,ksq] = CollisionProbability(r1, v1, cov1_icrf, r2, v2, cov2_icrf, rSatellite);
        Pc_risk(t,AimId) = Pcmax;
        
    end
end
% 保存文件
result_Pc_risk=table(Pc_risk);
writetable(result_Pc_risk, 'Pc_risk_1_all.csv');



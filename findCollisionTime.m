clear;clc;
PcRisktable = readtable('.\Pc_risk_0_all.CSV');
PcRisk = table2array(PcRisktable);
[m, n] = size(PcRisk);
CollisionTime = {};
CollisionTimelen = zeros(500,1);
for i = 1:n
    CollisionIndex = find(PcRisk(:,i)>0.00001);
    CollisionTimelen(i,1) = length(CollisionIndex);
    CollisionTime{i,1} = CollisionIndex;
end
save('.\CollisionTime10_5.mat', 'CollisionTime', 'CollisionTimelen');




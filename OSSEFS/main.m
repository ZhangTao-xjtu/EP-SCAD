clear all;
clc;
close all;

addpath(genpath('functions'));

%% ==================== 参数设置 ====================

id = 0;             
delt1 = 0.0001;      
delt2 = 0.0001;      
NN_num = 10; 


% 创建结果保存文件夹
resultPath = fullfile(pwd, 'result');

if ~exist(resultPath, 'dir')
    mkdir(resultPath);
end

% 初始化模型
model = struct();

% 获取初始参数
alpha = 1000;
lambda = 0.01;

%% ==================== 加载数据 ====================

load('.\0.mat');

%% ==================== 计算拉普拉斯矩阵 ====================

options.NN = NN_num;
options.GraphWeights = 'distance';
options.GraphWeightParam = 0;
options.GraphDistanceFunction = 'euclidean';
options.LaplacianNormalize = 0;
options.LaplacianDegree = 1;

L_training = laplacian(options, Train_x);

%% ==================== 模型训练 ====================

[node, M, localmean, localvar, rou, globalmean, globalvar, focal, Ck, Total_Para, alpha, lambda] =  OSSEFS(alpha, lambda, L_training, Train_x, Train_y, delt1, delt2);

finaalpha = alpha;
finalambda = lambda;

%% ==================== 模型测试 ====================

[Ytest, R2_test, RMSE_test, NDEI_test] = pred_AnYa(Test_x, Test_y, node, localmean, localvar, Total_Para);

%% ==================== 保存性能指标 ====================

R2_globle = zeros(1, 22);

R2_globle(1) = finaalpha;
R2_globle(2) = finalambda;
R2_globle(3:8) = R2_test;
R2_globle(9:14) = RMSE_test;
R2_globle(15:20) = NDEI_test;
R2_globle(21) = node;

save(fullfile(resultPath, 'R2_globle.mat'), 'R2_globle');

%% ==================== 保存模型 ====================

model.node = node;
model.M = M;
model.localmean = localmean;
model.localvar = localvar;
model.rou = rou;
model.globalmean = globalmean;
model.globalvar = globalvar;
model.focal = focal;
model.Ck = Ck;
model.Total_Para = Total_Para;
model.alpha = finaalpha;
model.lambda = finalambda;

save(fullfile(resultPath, 'model.mat'), 'model');

%% ==================== 保存测试集预测结果 ====================

ytest = Test_y(:, 1:6)';

%% ==================== 全部数据预测 ====================

xpre = x;

ypre = pred_data(xpre, node, localmean, localvar, Total_Para);

%% ==================== 显示运行结果 ====================

fprintf('\n========================================\n');
fprintf('Satellite ID       = %d\n', id);
fprintf('Number of rules    = %d\n', node);
fprintf('Final alpha        = %.8f\n', finaalpha);
fprintf('Final lambda       = %.8f\n', finalambda);
fprintf('========================================\n');

Results = table(R2_test(:), RMSE_test(:), NDEI_test(:), 'VariableNames', {'R2', 'RMSE', 'NDEI'}, 'RowNames', {'x', 'y', 'z', 'Vx', 'Vy', 'Vz'});

disp(Results);



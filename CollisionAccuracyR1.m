clc;
clear all
close all
%% 数据准备

load('EffectiveSingleCollisionSatPair.mat');
CurrentId = 187;
AimId = 225;
t = 19;

CollisionTime_sat = EffectiveSingleCollisionSatPair{t,1};

% 卫星1
datatable_sat1 = readtable(['F:\论文\遥测数据\卫星数据集\Semi-supervisedModel\Semi-AnYa\sat_model_data\',num2str(CurrentId),'.CSV']);
data_sat1 = [datatable_sat1.x_sim, datatable_sat1.y_sim, datatable_sat1.z_sim, datatable_sat1.Vx_sim, datatable_sat1.Vy_sim, datatable_sat1.Vz_sim];
% 归一化数据
Normdata_sat1 = (data_sat1 - min(data_sat1)) ./ (max(data_sat1) - min(data_sat1));
NormdataTrain_sat1 = Normdata_sat1(1:34560,:);
NormdataTest_sat1 = Normdata_sat1(34561:end,:);
% 形成数据云并拆分数据云
[focal_sat1, CloudIncluing_sat1, indexdatacloud_sat1, addCloudNum_sat1, node1, jointrule_coll_sat1] = CollisionAccuracy_AnyaCluster(CollisionTime_sat, NormdataTrain_sat1') ; 
% CloudIncluing_sat1:数据云对应的k
% indexdatacloud_sat1:需要分裂的数据云编号
% addCloudNum_sat1:增加的数据的数量

% 卫星2
datatable_sat2 = readtable(['F:\论文\遥测数据\卫星数据集\Semi-supervisedModel\Semi-AnYa\sat_model_data\',num2str(AimId),'.CSV']);
data_sat2 = [datatable_sat2.x_sim, datatable_sat2.y_sim, datatable_sat2.z_sim, datatable_sat2.Vx_sim, datatable_sat2.Vy_sim, datatable_sat2.Vz_sim];
% 归一化数据
Normdata_sat2 = (data_sat2 - min(data_sat2)) ./ (max(data_sat2) - min(data_sat2));
NormdataTrain_sat2 = Normdata_sat2(1:34560,:);
NormdataTest_sat2 = Normdata_sat2(34561:end,:);
% 形成数据云并拆分数据云
[focal_sat2, CloudIncluing_sat2, indexdatacloud_sat2, addCloudNum_sat2, node2, jointrule_coll_sat2] = CollisionAccuracy_AnyaCluster(CollisionTime_sat, NormdataTrain_sat2') ; 


% 定义颜色（RGB格式）
colors = {[0.84,0.804,0.745], [0.702,0.776,0.733], [0.509,0.702,0.663], [0.537,0.624,0.690], [0.369,0.424,0.510], [0.196,0.596,0.271],[0.152,0.422,0.617],[0.867,0.469,0.199],[0.410,0.1836,0.484]}; % 红、绿、蓝、黄


%% 形成联合规则
jointrule_coll = [jointrule_coll_sat1;jointrule_coll_sat2];
jointrule_noncoll = [];


% 不碰撞情形
for i = 1:node1
    dist_sat1 = pdist2(focal_sat1(:,i)',focal_sat2','euclidean').^2;
    [deltamin_sat1,dl_sat1] = min(dist_sat1);
    jointrule_noncoll = [jointrule_noncoll,[focal_sat1(:,i);focal_sat2(:,dl_sat1)]];
end

for j = 1:node2
    dist_sat2 = pdist2(focal_sat2(:,j)',focal_sat1','euclidean').^2;
    [deltamin_sat2,dl_sat2] = min(dist_sat2);
    jointrule_noncoll = [jointrule_noncoll,[focal_sat1(:,dl_sat2);focal_sat2(:,j)]];
end


jointrule_coll_unique = unique(jointrule_coll', 'rows');
jointrule_coll_unique = jointrule_coll_unique';
[~,jointrulenum_coll] = size(jointrule_coll_unique);

jointrule_noncoll_unique = unique(jointrule_noncoll', 'rows');
jointrule_noncoll_unique = jointrule_noncoll_unique';
[~,jointrulenum_noncoll] = size(jointrule_noncoll_unique);

jointrule_all = [jointrule_noncoll_unique, jointrule_coll_unique];



%% 测试准确率

%% =========================================================
%  Conjunction-risk detection
%  Positive class: High-risk conjunction (1)
%  Negative class: Low-risk conjunction (0)
% ==========================================================

trainnum = 34560;

NormdataTest_sat1 = Normdata_sat1(trainnum+1:end,:);
NormdataTest_sat2 = Normdata_sat2(trainnum+1:end,:);

% Joint testing samples
NormdataTest_sat1_sat2 = ...
    [NormdataTest_sat1, NormdataTest_sat2];

[testnum,~] = size(NormdataTest_sat1_sat2);

% Check the joint rule base
assert(~isempty(jointrule_all), ...
    'The joint rule base is empty.');

% Initialization
label = zeros(testnum,1);
predLabel = zeros(testnum,1);

% Minimum distances to low- and high-risk rules
minDistLow = inf(testnum,1);
minDistHigh = inf(testnum,1);

% Continuous high-risk scores
HighRiskScore = zeros(testnum,1);

% Number of low- and high-risk joint rules
numLowRules = jointrulenum_noncoll;
numHighRules = jointrulenum_coll;


%% =========================================================
%  Risk inference and continuous score calculation
% ==========================================================

for i = 1:testnum

    % Squared Euclidean distances to all joint rules
    dist_sat_test = pdist2( ...
        NormdataTest_sat1_sat2(i,:), ...
        jointrule_all', 'euclidean').^2;

    % Winner-takes-all inference
    [~, dl_sat] = min(dist_sat_test);

    label(i) = dl_sat;

    % Binary risk classification
    if dl_sat > numLowRules
        predLabel(i) = 1;
    else
        predLabel(i) = 0;
    end

    % Minimum distance to low-risk joint rules
    if numLowRules > 0

        minDistLow(i) = min( ...
            dist_sat_test(1:numLowRules));

    end

    % Minimum distance to high-risk joint rules
    if numHighRules > 0

        minDistHigh(i) = min( ...
            dist_sat_test(numLowRules+1:end));

    end

    % Continuous high-risk score
    if numLowRules > 0 && numHighRules > 0

        HighRiskScore(i) = 1 / ...
            (1 + exp(minDistHigh(i) - minDistLow(i)));

    elseif numHighRules == 0

        % No high-risk rule exists
        HighRiskScore(i) = 0;

    elseif numLowRules == 0

        % No low-risk rule exists
        HighRiskScore(i) = 1;

    end

end


%% =========================================================
%  Ground-truth labels
% ==========================================================

gtLabel = zeros(testnum,1);

% Reference high-risk epochs in the testing period
testCollisionIndex = ...
    CollisionTime_sat(CollisionTime_sat > trainnum) ...
    - trainnum;

% Remove possible out-of-range indices
testCollisionIndex = testCollisionIndex( ...
    testCollisionIndex >= 1 & ...
    testCollisionIndex <= testnum);

% Remove duplicated indices
testCollisionIndex = unique(testCollisionIndex);

% Assign reference high-risk labels
gtLabel(testCollisionIndex) = 1;


%% =========================================================
%  Confusion matrix components
% ==========================================================

% True Positive:
% Reference high-risk, predicted high-risk
TP = sum((gtLabel == 1) & (predLabel == 1));

% True Negative:
% Reference low-risk, predicted low-risk
TN = sum((gtLabel == 0) & (predLabel == 0));

% False Positive:
% Reference low-risk, predicted high-risk
FP = sum((gtLabel == 0) & (predLabel == 1));

% False Negative:
% Reference high-risk, predicted low-risk
FN = sum((gtLabel == 1) & (predLabel == 0));


%% =========================================================
%  Number of high-risk and low-risk epochs
% ==========================================================

% Number of all testing epochs
NumTotalEpochs = testnum;

% Number of true high-risk epochs
NumTrueHighRiskEpochs = TP + FN;

% Number of true low-risk epochs
NumTrueLowRiskEpochs = TN + FP;

% Number of predicted high-risk epochs
NumPredHighRiskEpochs = TP + FP;

% Number of predicted low-risk epochs
NumPredLowRiskEpochs = TN + FN;

% Number of correctly detected high-risk epochs
NumDetectedHighRiskEpochs = TP;

% Number of missed high-risk epochs
NumMissedHighRiskEpochs = FN;

% Number of false-alarm epochs
NumFalseAlarmEpochs = FP;

% Proportion of true high-risk epochs
HighRiskRatio = NumTrueHighRiskEpochs / testnum;


%% =========================================================
%  Evaluation metrics
% ==========================================================

% 1. Accuracy (ACC)
ACC = (TP + TN) / (TP + TN + FP + FN);


% 2. Precision
if (TP + FP) > 0
    Precision = TP / (TP + FP);
else
    Precision = NaN;
end


% 3. Recall / True Positive Rate (TPR)
if (TP + FN) > 0
    Recall = TP / (TP + FN);
else
    Recall = NaN;
end

TPR = Recall;


% 4. F1-score
if (2*TP + FP + FN) > 0
    F1 = 2*TP / (2*TP + FP + FN);
else
    F1 = NaN;
end


% 5. False Positive Rate (FPR)
if (FP + TN) > 0
    FPR = FP / (FP + TN);
else
    FPR = NaN;
end

% False-alarm probability
FalseAlarmProbability = FPR;

% False Alarm Rate under the FPR definition
FalseAlarmRate = FPR;


% 6. Specificity / True Negative Rate (TNR)
if (TN + FP) > 0
    Specificity = TN / (TN + FP);
else
    Specificity = NaN;
end

TNR = Specificity;


% 7. Missed-detection probability
if (FN + TP) > 0
    MissedDetectionProbability = FN / (FN + TP);
else
    MissedDetectionProbability = NaN;
end

% False Negative Rate (FNR)
FNR = MissedDetectionProbability;


% 8. Balanced Accuracy (BA)
BalancedACC = (TPR + TNR) / 2;


%% =========================================================
%  9. Precision-Recall Area Under the Curve (PR-AUC)
% ==========================================================

if NumTrueHighRiskEpochs > 0 && ...
        NumTrueLowRiskEpochs > 0

    % Distance margin:
    % Larger values indicate a higher conjunction-risk score.
    % This margin has the same theoretical ranking as
    % HighRiskScore but avoids sigmoid saturation.

    if numLowRules > 0 && numHighRules > 0

        PRScore = minDistLow - minDistHigh;

    else

        PRScore = HighRiskScore;

    end

    % Calculate the Precision-Recall curve and PR-AUC
    [PR_Recall, PR_Precision, PR_Threshold, PR_AUC] = ...
        perfcurve(gtLabel, PRScore, 1, ...
        'XCrit', 'reca', ...
        'YCrit', 'prec');

else

    % PR-AUC is not reported when one reference class
    % is absent from the testing set.
    PR_Recall = [];
    PR_Precision = [];
    PR_Threshold = [];
    PR_AUC = NaN;

    warning(['PR-AUC is not reported because ', ...
        'one reference class is absent.']);

end


%% =========================================================
%  Display results
% ==========================================================

fprintf('\n====================================================\n');
fprintf('Conjunction-risk classification results\n');
fprintf('Satellite pair: #%d and #%d\n', CurrentId, AimId);
fprintf('====================================================\n');

fprintf('\nConfusion matrix components:\n');

fprintf('TP = %d\n', TP);
fprintf('TN = %d\n', TN);
fprintf('FP = %d\n', FP);
fprintf('FN = %d\n', FN);

fprintf('\n----------------------------------------------------\n');
fprintf('Statistics of conjunction-risk epochs:\n');
fprintf('----------------------------------------------------\n');

fprintf('Number of testing epochs          = %d\n', ...
    NumTotalEpochs);

fprintf('Number of true high-risk epochs   = %d\n', ...
    NumTrueHighRiskEpochs);

fprintf('Number of true low-risk epochs    = %d\n', ...
    NumTrueLowRiskEpochs);

fprintf('Number of predicted high-risk     = %d\n', ...
    NumPredHighRiskEpochs);

fprintf('Number of detected true high-risk = %d\n', ...
    NumDetectedHighRiskEpochs);

fprintf('Number of missed high-risk epochs = %d\n', ...
    NumMissedHighRiskEpochs);

fprintf('Number of false-alarm epochs      = %d\n', ...
    NumFalseAlarmEpochs);

fprintf('True high-risk ratio              = %.6f%%\n', ...
    HighRiskRatio*100);

fprintf('\n----------------------------------------------------\n');
fprintf('Performance evaluation metrics:\n');
fprintf('----------------------------------------------------\n');

fprintf('Accuracy (ACC)               = %.6f\n', ACC);

fprintf('Precision                    = %.6f\n', Precision);

fprintf('Recall (TPR)                 = %.6f\n', Recall);

fprintf('F1-score                     = %.6f\n', F1);

fprintf('False-alarm probability      = %.6f\n', ...
    FalseAlarmProbability);

fprintf('Specificity (TNR)            = %.6f\n', ...
    Specificity);

fprintf('Missed-detection probability = %.6f\n', ...
    MissedDetectionProbability);

fprintf('Balanced Accuracy (BA)       = %.6f\n', ...
    BalancedACC);

fprintf('PR-AUC                       = %.6f\n', ...
    PR_AUC);

fprintf('====================================================\n');


%% =========================================================
%  Summarize results in a MATLAB table
% ==========================================================

Results = table( ...
    CurrentId, ...
    AimId, ...
    NumTotalEpochs, ...
    NumTrueHighRiskEpochs, ...
    NumPredHighRiskEpochs, ...
    NumDetectedHighRiskEpochs, ...
    NumMissedHighRiskEpochs, ...
    NumFalseAlarmEpochs, ...
    TP, TN, FP, FN, ...
    ACC, ...
    Precision, ...
    Recall, ...
    F1, ...
    FalseAlarmProbability, ...
    Specificity, ...
    MissedDetectionProbability, ...
    BalancedACC, ...
    PR_AUC, ...
    'VariableNames', { ...
    'Satellite_i', ...
    'Satellite_j', ...
    'TotalEpochs', ...
    'TrueHighRiskEpochs', ...
    'PredictedHighRiskEpochs', ...
    'DetectedHighRiskEpochs', ...
    'MissedHighRiskEpochs', ...
    'FalseAlarmEpochs', ...
    'TP', 'TN', 'FP', 'FN', ...
    'ACC', ...
    'Precision', ...
    'Recall', ...
    'F1', ...
    'FalseAlarmProbability', ...
    'Specificity', ...
    'MissedDetectionProbability', ...
    'BalancedAccuracy', ...
    'PR_AUC'});

disp(Results);


%% =========================================================
%  Plot the Precision-Recall curve
% ==========================================================

if ~isnan(PR_AUC)

    figure('Color','w');

    h1 = plot(PR_Recall, PR_Precision, ...
        'Color',[0.152,0.422,0.617], ...
        'LineWidth',2);

    hold on;

    % No-skill reference: proportion of positive samples
    h2 = plot([0,1], ...
        [HighRiskRatio, HighRiskRatio], ...
        '--', ...
        'Color',[0.5,0.5,0.5], ...
        'LineWidth',1.5);

    xlabel('Recall', ...
        'FontName','Times New Roman', ...
        'FontSize',14);

    ylabel('Precision', ...
        'FontName','Times New Roman', ...
        'FontSize',14);

    legend([h1,h2], ...
        {sprintf('EP-SCAD (PR-AUC = %.4f)',PR_AUC), ...
        'No-skill reference'}, ...
        'Location','southwest', ...
        'FontName','Times New Roman', ...
        'FontSize',12);

    set(gca, ...
        'FontName','Times New Roman', ...
        'FontSize',12, ...
        'LineWidth',1);

    xlim([0,1]);
    ylim([0,1]);

    grid on;
    box on;

end


%% =========================================================
%  Save evaluation results
% ==========================================================

filename = sprintf( ...
    'EP_SCAD_Results_%d_%d.xlsx', ...
    CurrentId, AimId);

writetable(Results, filename);
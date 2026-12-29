clear;clc;
addpath("eval");
% 1. 输入
origin_alldata = readtable('.\train.CSV'); % Original data
parfor id = 0:599
    fprintf('正在处理第 %d 个卫星数据. \n', id);
    % load固定参数
    inputArray = paraset(6378.1366);
    data = readtable(['.\',num2str(id),'\data_resampled.CSV']);
    
    % 时序特征矩阵 X（时间维度在行上），标签向量 y，NaN 表示无标签数据
    time_epoch = data.epoch;
    % 提取各个组成部分
    yearValue = year(time_epoch);
    monthValue = month(time_epoch);
    dayValue = day(time_epoch);
    hourValue = hour(time_epoch);
    minuteValue = minute(time_epoch);
    secondValue = second(time_epoch);
    % 构建输入数据
    data_time = [yearValue, monthValue, dayValue, hourValue, minuteValue, secondValue];
    X = [data.x_sim, data.y_sim, data.z_sim, data.Vx_sim, data.Vy_sim, data.Vz_sim];
    y = [data.x, data.y, data.z data.Vx, data.Vy, data.Vz];

    % 设置滑动窗口的大小
    window_size = 10;  % 滑动窗口大小为20个时间步
    step_size = 1;     % 每次滑动步长为5个时间步

    val = ["x", "y", "z", "Vx", "Vy", "Vz"];



    % 设置伪标签置信度的阈值
    confidence_threshold = 0.1;  % 使用预测误差作为置信度判断
    tInt = [0, 0, 1, 0];


    % 2. 滑动窗口增量学习过程
    for start_idx = 1:step_size:(size(X, 1) - window_size + 1)
        % 取当前滑动窗口内的特征和标签
        window_X = X(start_idx:start_idx + window_size - 1, :);
        window_y = y(start_idx:start_idx + window_size - 1,:);
        window_data_time = data_time(start_idx:start_idx + window_size - 1,:);

        % 物理模型推理
        flag = 0; % 信号指示，判断是否要利用上一个滑动窗口的值
        if isnan(window_X(1,1))
            flag = 1;
            k = 0;
            while(isnan(window_X(1,1)))
                k = k + 1;
                window_X = [X(start_idx-k, :); window_X];  % 如果滑动窗口第一个数为空，则利用上一个滑动窗口的值
                window_data_time = [data_time(start_idx-k, :); window_data_time];
            end
        end
        valid_idx = ~isnan(window_X(:,1));   % 找到当前窗口内的非NaN数据点
        m = find(valid_idx==0);
        m_length = length(m);
%         fprintf('正在利用物理模型推理第 %d 的数据. \n', start_idx);
        if m_length>0
            for i = 1:m_length
                QSC_sim = new_OrbitalPerturbations(window_data_time(m(i)-1,:), tInt, window_data_time(m(i),:), window_X(m(i)-1,1:3)', window_X(m(i)-1,4:6)', inputArray);
                window_X(m(i),:) = QSC_sim(end,:);
            end
        end

        if flag  % 判断第一个值是否是上一个窗口的
            window_X(1:k,:) = [];
        end
        X(start_idx:start_idx + window_size - 1, :) = window_X;
    end

    %列名称
    col={'x_sim' 'y_sim', 'z_sim', 'Vx_sim', 'Vy_sim', 'Vz_sim'};
    %生成表格，按列生成
    result_table = array2table(X,'VariableNames',col);
    %保存表格
    writetable(result_table, ['.\sat_model_data_sim\',num2str(id),'.csv']);
end







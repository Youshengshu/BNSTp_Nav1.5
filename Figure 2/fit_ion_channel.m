function fit_ion_channel(kk, VCOMD, Mean)
% 拟合离子通道激活/失活动力学曲线
% 输入:
%   kk - 1为激活曲线，2为失活曲线
%   VCOMD - 电压数据(单元格数组)
%   Mean - 电流数据(单元格数组)

% 设置模型参数和边界
switch kk
    case 1  % activation
        fstr = 'B + (A - B) / (1 + exp(-(x - theta)/n))';
        % 参数边界: [A, B, theta, n]
        lb = [0.1, 0,   -150, 0.1];  % 下界
        ub = [1,   0.9,  150, 15];   % 上界
        x0 = [1, 0.1, -30, 2];       % 默认初始点
        xx = linspace(-90, 10, 100); % 拟合曲线x范围
        
        % 备选起始点集
        alt_startpoints = [
            0.8, 0.2, -40, 1.5;   % 备选点1
            0.9, 0.05, -20, 3;     % 备选点2
            0.7, 0.15, -50, 2.5;   % 备选点3
            0.6, 0.3, -60, 4;      % 备选点4
            0.95, 0.01, -10, 1     % 备选点5
        ];
        
    case 2  % inactivation
        fstr = 'B + (A - B) / (1 + exp((x - theta)/n))';
        lb = [0.1, 0,   -200, 0.1]; 
        ub = [1,   1,     0,   5]; 
        x0 = [1, 0.01, -70, 2]; 
        xx = linspace(-140, -40, 100);
        
        alt_startpoints = [
            0.8, 0.1, -90, 1;     % 备选点1
            0.9, 0.05, -110, 0.5; % 备选点2
            0.7, 0.2, -80, 1.5;   % 备选点3
            0.85, 0.15, -100, 0.8;% 备选点4
            0.75, 0.25, -75, 2    % 备选点5
        ];
        
    otherwise
        error('无效的kk值: 必须是1(激活)或2(失活)');
end

% 准备优化问题
problem = createOptimProblem('fmincon', ...
    'objective', @(p) sse_fit(p, VCOMD{kk}, Mean, fstr), ...
    'x0', x0, ...
    'lb', lb, ...
    'ub', ub, ...
    'options', optimoptions('fmincon', ...
        'Display', 'off', ...
        'Algorithm', 'interior-point', ...
        'MaxIterations', 2000, ...
        'MaxFunctionEvaluations', 10000));

% 创建全局优化器
gs = GlobalSearch('Display', 'iter', ...
    'NumTrialPoints', 3000, ...
    'NumStageOnePoints', 500, ...
    'MaxTime', 300, ...  % 5分钟超时
    'BasinRadiusFactor', 0.3, ...
    'DistanceThresholdFactor', 0.75);

% 尝试全局优化
try
    fprintf('== 开始全局优化 (kk=%d) ==\n', kk);
    [params, fval, exitflag, output] = run(gs, problem);
    fprintf('优化成功! 残差平方和: %.4f\n', fval);
    fprintf('函数调用次数: %d, 迭代次数: %d\n', output.funcCount, output.iterations);
    
catch ME
    warning('全局优化失败: %s', ME.message);
    fprintf('尝试备选起始点...\n');
    
    % 全局优化失败时尝试备选起始点
    success = false;
    for i = 1:size(alt_startpoints, 1)
        try
            problem.x0 = alt_startpoints(i, :);
            [params, fval] = fmincon(problem);
            fprintf('备选点%d成功! SSE: %.4f\n', i, fval);
            success = true;
            break;
        catch
            fprintf('备选点%d失败\n', i);
        end
    end
    
    % 所有方法失败时使用默认值
    if ~success
        warning('所有优化方法失败，使用默认参数');
        params = x0;
    end
end

% 提取拟合参数
A = params(1);
B = params(2);
theta = params(3);
n = params(4);

% 计算拟合优度
y_pred = eval_model(fstr, VCOMD{kk}, params);
sse = sum((y_pred - Mean).^2);
r_squared = 1 - sse / sum((Mean - mean(Mean)).^2);

% 生成拟合曲线
yy = eval_model(fstr, xx, params);

% 绘制结果
figure('Position', [100, 100, 800, 600], 'Color', 'w');

% 原始数据散点图
scatter(VCOMD{kk}, Mean, 100, 'filled', ...
    'MarkerFaceColor', [0.2 0.4 0.8], ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 1.5);
hold on;

% 拟合曲线
plot(xx, yy, 'r-', 'LineWidth', 3);

% 标注拟合参数
text_params = sprintf([...
    '拟合参数:\n' ...
    'A = %.4f\n' ...
    'B = %.4f\n' ...
    'θ = %.2f mV\n' ...
    'n = %.2f\n' ...
    'R² = %.4f'], ...
    A, B, theta, n, r_squared);

annotation('textbox', [0.7, 0.15, 0.25, 0.25], ...
    'String', text_params, ...
    'FitBoxToText', 'on', ...
    'BackgroundColor', [1 1 0.9], ...
    'EdgeColor', [0.3 0.3 0.3], ...
    'FontSize', 12, ...
    'FontName', 'Consolas');

% 图形美化
grid on;
box on;
xlim([min(xx)-5, max(xx)+5]);
ylim([min(Mean)-0.05, max(Mean)+0.05]);

xlabel('电压 (mV)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('归一化电流', 'FontSize', 14, 'FontWeight', 'bold');

if kk == 1
    title('离子通道激活曲线', 'FontSize', 16, 'FontWeight', 'bold');
else
    title('离子通道失活曲线', 'FontSize', 16, 'FontWeight', 'bold');
end

set(gca, 'FontSize', 12, 'LineWidth', 1.5, 'TickDir', 'out');
legend('实验数据', '拟合曲线', 'Location', 'best');

% 添加模型方程
if kk == 1
    eq_text = 'y = B + \frac{A - B}{1 + e^{-(x - \theta)/n}}';
else
    eq_text = 'y = B + \frac{A - B}{1 + e^{(x - \theta)/n}}';
end

text(min(xx)+5, max(Mean)-0.1, eq_text, ...
    'FontSize', 14, 'Interpreter', 'tex', ...
    'BackgroundColor', [1 1 0.95]);

hold off;

% 保存结果
result = struct();
result.params = params;
result.Rsquared = r_squared;
result.SSE = sse;
result.xx = xx;
result.yy = yy;
result.voltage = VCOMD{kk};
result.current = Mean;

save(sprintf('fit_result_kk%d.mat', kk), 'result');
fprintf('结果已保存为 fit_result_kk%d.mat\n', kk);

end

% ===== 辅助函数 =====
function sse = sse_fit(p, xdata, ydata, fstr)
    % 计算残差平方和
    y_pred = eval_model(fstr, xdata, p);
    residuals = y_pred - ydata;
    sse = sum(residuals.^2);
end

function y_pred = eval_model(fstr, x, p)
    % 评估模型
    A = p(1);
    B = p(2);
    theta = p(3);
    n = p(4);
    
    % 安全评估表达式
    try
        y_pred = B + (A - B) ./ (1 + exp((x - theta)/n));
        if contains(fstr, 'exp(-')
            y_pred = B + (A - B) ./ (1 + exp(-(x - theta)/n));
        end
    catch
        error('模型评估失败');
    end
end
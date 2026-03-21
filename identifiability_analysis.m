%% =====================================================================
%% identifiability_analysis.m
%%
%% 对涡扇发动机效率参数 eta_k, eta_t, eta_T, eta_m 做可辨识性分析
%%
%%  内容：
%%   1. 有限差分雅可比矩阵  J(i,j) = dy_i / dtheta_j
%%   2. 归一化灵敏度矩阵    S(i,j) = J(i,j) * theta_j / y_i
%%   3. Fisher 信息矩阵     FIM = J^T Sigma^{-1} J
%%   4. FIM 特征值 & 条件数（可辨识性量化指标）
%%   5. 参数相关系数热图（基于 FIM 逆矩阵）
%%   6. 6 组两两参数二维误差面 contourf 图
%%
%%  模型：地面静止工况涡扇发动机稳态热力学模型
%%  输出：比推力 R_ud [N·s/kg]，比油耗 C_ud [kg/(N·h)]
%% =====================================================================
clear; clc; close all;

%% =====================================================================
%% 1. 参数定义
%% =====================================================================

param_labels       = {'eta\_k', 'eta\_t', 'eta\_T', 'eta\_m'};
param_names        = {'eta_k',  'eta_t',  'eta_T',  'eta_m'};
param_labels_latex = {'$\eta_k$', '$\eta_t$', '$\eta_T$', '$\eta_m$'};
n_params           = 4;

% 均匀先验边界
lb = [0.84,  0.86,  0.97,  0.98 ];
ub = [0.86,  0.92,  0.99,  0.995];

% 名义真值（用于线性化中心点）
theta_nom = [0.855, 0.900, 0.980, 0.990];

% 固定辅助参数（依次：lambda, eta_v, eta_tv, eta_c1, eta_c2,
%                      sigma_cc, sigma_kan, sigma_kask, sigma_ks）
theta_fixed = [1.03, 0.87, 0.92, 0.95, 0.94, 1.00, 0.98, 0.99, 0.96];

% 工况（地面静止）
cond.T_H      = 288;     % 大气总温 [K]
cond.M_flight = 0.0;     % 飞行马赫数
cond.m        = 10.0;    % 涵道比
cond.pi_k     = 33.0;    % 压气机压比
cond.T_g      = 1700.0;  % 涡轮前总温 [K]

% 观测噪声水平（占标称输出的百分比）
noise_frac = 0.001;   % 1 ‰

%% =====================================================================
%% 2. 标称前向计算 & 虚拟观测
%% =====================================================================

[y_nom, ~] = engine_forward(theta_nom, theta_fixed, cond);
if ~all(isfinite(y_nom))
    error('前向模型在 theta_nom 处输出非有限值，请检查参数设置');
end

sigma_R = noise_frac * abs(y_nom(1));
sigma_C = noise_frac * abs(y_nom(2));

% 以名义输出作为"无噪声观测"，确保可辨识性分析与 MCMC 一致
R_obs = y_nom(1);
C_obs = y_nom(2);

fprintf('====== 标称输出 ======\n');
fprintf('  R_ud  = %10.4f  N·s/kg\n',    y_nom(1));
fprintf('  C_ud  = %12.6f  kg/(N·h)\n',  y_nom(2));
fprintf('  sigma_R = %.4e\n',              sigma_R);
fprintf('  sigma_C = %.4e\n\n',            sigma_C);

%% =====================================================================
%% 3. 有限差分雅可比矩阵（中心差分）
%% =====================================================================

n_out = 2;
J_fd  = zeros(n_out, n_params);   % 2×4
h_rel = 1e-4;                     % 相对扰动步长

fprintf('====== 有限差分雅可比矩阵 ======\n');
for j = 1:n_params
    h_j = max(h_rel * abs(theta_nom(j)), 1e-10);

    theta_p = theta_nom;  theta_p(j) = theta_nom(j) + h_j;
    theta_m = theta_nom;  theta_m(j) = theta_nom(j) - h_j;

    [yp, ~] = engine_forward(theta_p, theta_fixed, cond);
    [ym, ~] = engine_forward(theta_m, theta_fixed, cond);

    if all(isfinite(yp)) && all(isfinite(ym))
        J_fd(:, j) = (yp(:) - ym(:)) / (2 * h_j);
    else
        warning('参数 %s 的扰动使模型失效，对应列置零', param_names{j});
    end
end

fprintf('         ');
fprintf('%12s', param_names{:});
fprintf('\n');
fprintf('  R_ud:  ');  fprintf('%12.4f', J_fd(1,:));  fprintf('\n');
fprintf('  C_ud:  ');  fprintf('%12.6f', J_fd(2,:));  fprintf('\n\n');

%% =====================================================================
%% 4. 归一化灵敏度矩阵
%%    S_norm(i,j) = J(i,j) * theta_j / y_i
%% =====================================================================

S_norm = zeros(n_out, n_params);
for i = 1:n_out
    for j = 1:n_params
        S_norm(i,j) = J_fd(i,j) * theta_nom(j) / y_nom(i);
    end
end

fprintf('====== 归一化灵敏度矩阵 ======\n');
fprintf('         ');
fprintf('%12s', param_names{:});
fprintf('\n');
fprintf('  R_ud:  ');  fprintf('%12.4f', S_norm(1,:));  fprintf('\n');
fprintf('  C_ud:  ');  fprintf('%12.4f', S_norm(2,:));  fprintf('\n\n');

%% =====================================================================
%% 5. Fisher 信息矩阵
%%    FIM = J^T * Sigma^{-1} * J,  Sigma = diag([sigma_R^2, sigma_C^2])
%% =====================================================================

Sigma_inv = diag([1/sigma_R^2,  1/sigma_C^2]);
FIM       = J_fd' * Sigma_inv * J_fd;   % 4×4

fprintf('====== Fisher 信息矩阵 (4×4) ======\n');
fprintf('         ');
fprintf('%12s', param_names{:});
fprintf('\n');
for i = 1:n_params
    fprintf('  %-8s', param_names{i});
    fprintf('%12.4e', FIM(i,:));
    fprintf('\n');
end
fprintf('\n');

%% =====================================================================
%% 6. FIM 特征值 & 条件数
%% =====================================================================

[V_eig, D_eig] = eig(FIM);
eigenvalues    = real(diag(D_eig));                     % 取实部（防止数值虚部）
[eigenvalues, sort_idx] = sort(eigenvalues, 'descend');
V_eig = V_eig(:, sort_idx);

lambda_max = max(eigenvalues);
lambda_min = max(min(eigenvalues), eps);
cond_num   = lambda_max / lambda_min;

fprintf('====== FIM 特征值 & 条件数 ======\n');
for i = 1:n_params
    fprintf('  lambda_%d = %10.4e   主方向: [', i, eigenvalues(i));
    fprintf(' %6.3f', V_eig(:,i));
    fprintf(' ]\n');
end
fprintf('\n条件数 kappa = %.4e\n', cond_num);
if     cond_num > 1e8
    fprintf('  → 条件数极大 (>1e8)，参数高度共线，严重不可辨识！\n\n');
elseif cond_num > 1e4
    fprintf('  → 条件数较大 (>1e4)，部分参数可辨识性弱。\n\n');
else
    fprintf('  → 条件数合理，参数系统可辨识性良好。\n\n');
end

%% =====================================================================
%% 7. 参数相关系数矩阵（基于 FIM 伪逆 → 参数协方差矩阵）
%% =====================================================================

Cov_theta = pinv(FIM);

D_diag    = sqrt(abs(diag(Cov_theta)));           % 标准差向量
Corr_mat  = Cov_theta ./ (D_diag * D_diag');      % 相关系数矩阵
Corr_mat  = max(-1, min(1, Corr_mat));             % 数值钳位

fprintf('====== 参数相关系数矩阵 ======\n');
fprintf('         ');
fprintf('%12s', param_names{:});
fprintf('\n');
for i = 1:n_params
    fprintf('  %-8s', param_names{i});
    fprintf('%12.4f', Corr_mat(i,:));
    fprintf('\n');
end
fprintf('\n');

% 找最强相关对
max_corr = 0;  max_i = 0;  max_j = 0;
for i = 1:n_params
    for j = i+1:n_params
        if abs(Corr_mat(i,j)) > max_corr
            max_corr = abs(Corr_mat(i,j));
            max_i = i;  max_j = j;
        end
    end
end
fprintf('最强参数相关: |Corr(%s, %s)| = %.4f\n\n', ...
    param_names{max_i}, param_names{max_j}, max_corr);

%% =====================================================================
%% 8. 绘图全局设置
%% =====================================================================

set(groot, 'defaultAxesFontSize',          11);
set(groot, 'defaultTextInterpreter',       'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter',     'latex');
set(groot, 'defaultColorbarTickLabelInterpreter', 'latex');

c_blue   = [0.18, 0.45, 0.75];
c_orange = [0.92, 0.48, 0.14];
c_red    = [0.85, 0.15, 0.10];
c_green  = [0.08, 0.68, 0.32];

%% =====================================================================
%% 图 1: 归一化灵敏度条形图
%% =====================================================================

fig1 = figure('Name', '归一化灵敏度', 'Position', [80, 80, 720, 360]);

bar_h = bar(1:n_params, S_norm', 'grouped');
bar_h(1).FaceColor = c_blue;    bar_h(1).FaceAlpha = 0.88;
bar_h(2).FaceColor = c_orange;  bar_h(2).FaceAlpha = 0.88;

set(gca, 'XTick', 1:n_params, 'XTickLabel', param_labels_latex, ...
    'TickLabelInterpreter', 'latex');

legend({'$R_{ud}$','$C_{ud}$'}, 'Location', 'best', 'FontSize', 12);
xlabel('参数', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('归一化灵敏度 $S_{norm}$', 'Interpreter', 'latex', 'FontSize', 13);
title('归一化灵敏度矩阵', 'Interpreter', 'latex', 'FontSize', 14);
yline(0, 'k--', 'LineWidth', 0.9);
grid on;  box on;

%% =====================================================================
%% 图 2: FIM 特征值谱（对数坐标）
%% =====================================================================

fig2 = figure('Name', 'FIM 特征值谱', 'Position', [80, 80, 520, 380]);

semilogy(1:n_params, eigenvalues, 'o-', ...
    'Color', c_blue, 'LineWidth', 2.2, 'MarkerSize', 10, ...
    'MarkerFaceColor', c_blue);

hold on;
for i = 1:n_params
    text(i, eigenvalues(i)*1.5, sprintf('%.2e', eigenvalues(i)), ...
        'HorizontalAlignment', 'center', 'FontSize', 10, ...
        'Interpreter', 'none');
end

set(gca, 'XTick', 1:n_params, ...
    'XTickLabel', {'$\lambda_1$','$\lambda_2$','$\lambda_3$','$\lambda_4$'}, ...
    'TickLabelInterpreter', 'latex');
xlabel('特征值序号', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('特征值', 'Interpreter', 'latex', 'FontSize', 13);
title(sprintf('FIM 特征值谱（条件数 $\\kappa = %.2e$）', cond_num), ...
    'Interpreter', 'latex', 'FontSize', 13);
grid on;  box on;

xlim([0.5, n_params+0.5]);

%% =====================================================================
%% 图 3: 参数相关系数热图
%% =====================================================================

fig3 = figure('Name', '参数相关系数热图', 'Position', [80, 80, 540, 460]);

imagesc(Corr_mat);
colormap(redblue_cmap(256));
caxis([-1, 1]);

cb = colorbar;
cb.Label.String    = '相关系数';
cb.Label.Interpreter = 'latex';
cb.FontSize        = 11;
cb.TickLabelInterpreter = 'latex';

set(gca, 'XTick', 1:n_params, 'XTickLabel', param_labels_latex, ...
         'YTick', 1:n_params, 'YTickLabel', param_labels_latex, ...
         'TickLabelInterpreter', 'latex');
title('参数相关系数矩阵', 'Interpreter', 'latex', 'FontSize', 14);

% 在每格写数值
for i = 1:n_params
    for j = 1:n_params
        v = Corr_mat(i,j);
        if abs(v) > 0.5
            txt_color = [1 1 1];   % 深色背景 → 白字
        else
            txt_color = [0 0 0];   % 浅色背景 → 黑字
        end
        text(j, i, sprintf('%.3f', v), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 12, 'FontWeight', 'bold', 'Color', txt_color, ...
            'Interpreter', 'none');
    end
end
axis square;

%% =====================================================================
%% 图 4: 6 组两两参数二维误差面（contourf）
%% =====================================================================

pairs  = nchoosek(1:n_params, 2);   % 6×2，全部 C(4,2) 组合
n_grid = 64;                         % 每轴网格点数

% 误差面定义：负对数似然（忽略常数项）
%   cost = 0.5*[(R(θ)-R_obs)²/σ_R² + (C(θ)-C_obs)²/σ_C²]
cost_all = cell(size(pairs,1), 1);
G1_all   = cell(size(pairs,1), 1);
G2_all   = cell(size(pairs,1), 1);

fprintf('====== 计算 6 组二维误差面（共 %d 次前向评估）======\n', ...
    size(pairs,1) * n_grid^2);
tic;

for p = 1:size(pairs,1)
    i1 = pairs(p,1);
    i2 = pairs(p,2);

    g1 = linspace(lb(i1), ub(i1), n_grid);
    g2 = linspace(lb(i2), ub(i2), n_grid);
    [G1, G2] = meshgrid(g1, g2);

    cost_surf = NaN(n_grid, n_grid);
    for ii = 1:n_grid
        for jj = 1:n_grid
            th = theta_nom;
            th(i1) = G1(ii,jj);
            th(i2) = G2(ii,jj);
            [yq, ~] = engine_forward(th, theta_fixed, cond);
            if all(isfinite(yq))
                cost_surf(ii,jj) = 0.5 * ( ...
                    (yq(1) - R_obs)^2 / sigma_R^2 + ...
                    (yq(2) - C_obs)^2 / sigma_C^2 );
            end
        end
    end

    cost_all{p} = cost_surf;
    G1_all{p}   = G1;
    G2_all{p}   = G2;

    fprintf('  组合 %d/6  (%s vs %s)  done.\n', p, param_names{i1}, param_names{i2});
end
fprintf('耗时 %.2f 秒\n\n', toc);

% ---- 绘制 6 子图 ----
fig4 = figure('Name', '6 组两两参数二维误差面', 'Position', [40, 40, 1260, 740]);
sgtitle('两两参数二维误差面 $-\ln\mathcal{L}$（等高线填色图）', ...
    'Interpreter', 'latex', 'FontSize', 15);

cmap_err = turbo(256);

for p = 1:size(pairs,1)
    i1 = pairs(p,1);
    i2 = pairs(p,2);

    ax = subplot(2, 3, p);

    G1   = G1_all{p};
    G2   = G2_all{p};
    surf = cost_all{p};

    % --- contourf 填色 ---
    contourf(G1, G2, surf, 25, 'LineColor', 'none');
    colormap(ax, cmap_err);

    hold on;

    % --- 叠加等高线 ---
    [~, hc] = contour(G1, G2, surf, 10, 'LineColor', [0.2 0.2 0.2], ...
        'LineWidth', 0.6);

    % --- 色标 ---
    cb2 = colorbar('Location', 'eastoutside');
    cb2.Label.String      = '$-\ln\mathcal{L}$';
    cb2.Label.Interpreter = 'latex';
    cb2.FontSize          = 10;
    cb2.TickLabelInterpreter = 'latex';

    % --- 真值标记 ---
    plot(theta_nom(i1), theta_nom(i2), 'w+', ...
        'MarkerSize', 16, 'LineWidth', 3.0);
    h_true = plot(theta_nom(i1), theta_nom(i2), 'r*', ...
        'MarkerSize', 9,  'LineWidth', 2.0, 'DisplayName', '真值');

    % --- 代价最小值标记 ---
    valid_mask = isfinite(surf);
    if any(valid_mask(:))
        surf_tmp = surf;
        surf_tmp(~valid_mask) = Inf;
        [~, min_idx] = min(surf_tmp(:));
        [mi, mj] = ind2sub(size(surf), min_idx);
        h_min = plot(G1(mi,mj), G2(mi,mj), 'g^', ...
            'MarkerSize', 9, 'MarkerFaceColor', c_green, ...
            'LineWidth', 1.5, 'DisplayName', '最小值点');
    end

    xlabel(param_labels_latex{i1}, 'Interpreter', 'latex', 'FontSize', 12);
    ylabel(param_labels_latex{i2}, 'Interpreter', 'latex', 'FontSize', 12);
    title(sprintf('%s  vs  %s', param_names{i1}, param_names{i2}), ...
        'Interpreter', 'none', 'FontSize', 11.5);

    xlim([lb(i1), ub(i1)]);
    ylim([lb(i2), ub(i2)]);

    if p == 1
        legend([h_true, h_min], {'真值', '最小值点'}, ...
            'Location', 'northwest', 'FontSize', 9, ...
            'Interpreter', 'none');
    end

    box on;
    set(ax, 'FontSize', 10, 'TickLabelInterpreter', 'latex');
end

%% =====================================================================
%% 9. 可辨识性诊断摘要打印
%% =====================================================================

fprintf('====== 可辨识性诊断摘要 ======\n');
fprintf('  参数名     归一化灵敏度_R   归一化灵敏度_C\n');
fprintf('  %s\n', repmat('-', 1, 48));
for i = 1:n_params
    fprintf('  %-10s  %+12.4f      %+12.4f\n', ...
        param_names{i}, S_norm(1,i), S_norm(2,i));
end
fprintf('\n  FIM 特征值谱:\n');
for i = 1:n_params
    fprintf('    lambda_%d = %.4e\n', i, eigenvalues(i));
end
fprintf('\n  条件数 kappa = %.4e\n', cond_num);
fprintf('\n  参数对相关系数（绝对值）:\n');
for i = 1:n_params
    for j = i+1:n_params
        flag = '';
        if abs(Corr_mat(i,j)) > 0.9
            flag = ' ← 高度相关！';
        elseif abs(Corr_mat(i,j)) > 0.7
            flag = ' ← 中度相关';
        end
        fprintf('    |Corr(%s, %s)| = %.4f%s\n', ...
            param_names{i}, param_names{j}, abs(Corr_mat(i,j)), flag);
    end
end
fprintf('\n');

%% =====================================================================
%%                      辅助函数
%% =====================================================================

%% --- 红蓝渐变 colormap ---
function cmap = redblue_cmap(n)
    if nargin < 1;  n = 256;  end
    half = floor(n/2);
    rest = n - half;
    r = [linspace(0.17, 1.00, half), ones(1, rest)           ];
    g = [linspace(0.17, 1.00, half), linspace(1.00, 0.17, rest)];
    b = [ones(1, half),              linspace(1.00, 0.17, rest)];
    cmap = [r(:), g(:), b(:)];
end

%% --- 分段绝热指数 ---
function kT = piecewise_kT(T_g)
    if     T_g > 1600;  kT = 1.25;
    elseif T_g > 1400;  kT = 1.30;
    else;               kT = 1.33;
    end
end

%% --- 分段燃气常数 ---
function RT = piecewise_RT(T_g)
    if     T_g > 1600;  RT = 288.6;
    elseif T_g > 1400;  RT = 288.0;
    else;               RT = 287.6;
    end
end

%% --- 冷却引气系数 ---
function d = delta_cooling(T_g)
    d = max(0.0, min(0.15, 0.02 + (T_g - 1200) / 100 * 0.02));
end

%% --- 涡扇发动机稳态热力学前向模型 ---
function [y, aux] = engine_forward(theta_s, theta_f, cond)
    eta_k  = theta_s(1);
    eta_t  = theta_s(2);
    eta_T  = theta_s(3);
    eta_m  = theta_s(4);

    lambda     = theta_f(1);
    eta_v      = theta_f(2);
    eta_tv     = theta_f(3);
    eta_c1     = theta_f(4);
    eta_c2     = theta_f(5);
    sigma_cc   = theta_f(6);
    sigma_kan  = theta_f(7);
    sigma_kask = theta_f(8);
    sigma_ks   = theta_f(9);

    T_H      = cond.T_H;
    M_flight = cond.M_flight;
    m        = cond.m;
    pi_k     = cond.pi_k;
    T_g      = cond.T_g;

    y   = [NaN, NaN];
    aux = struct();

    try
        % (1) 基本常数
        k_air = 1.4;
        R_air = 287.3;
        a = sqrt(k_air * R_air * T_H);
        if ~isfinite(a) || a <= 0;  return;  end
        V_flight = a * M_flight;

        % (2) 分段函数值
        kT = piecewise_kT(T_g);
        RT = piecewise_RT(T_g);
        d  = delta_cooling(T_g);

        % (3) 进口总压比与压气机入口温度
        inner = 1 + V_flight^2 / (2 * (k_air/(k_air-1)) * R_air * T_H);
        if inner <= 0;  return;  end
        tau_v = inner^(k_air / (k_air - 1));
        T_B   = T_H * (inner^k_air);
        if ~isfinite(T_B) || T_B <= 0;  return;  end

        % (4) 压气机出口温度
        pi_k_ratio = pi_k^((k_air-1)/k_air);
        if ~isfinite(pi_k_ratio) || pi_k_ratio < 1;  return;  end
        T_k = T_B * (1 + (pi_k_ratio - 1) / eta_k);
        if ~isfinite(T_k) || T_k <= 0;  return;  end

        % (5) 相对耗油量
        g_T = 3e-5 * T_g - 2.69e-5 * T_k - 0.003;
        if ~isfinite(g_T) || g_T <= 0;  return;  end

        % (6) 热恢复系数
        compress_work = (k_air/(k_air-1)) * R_air * T_B * (pi_k_ratio - 1);
        gas_enthalpy  = (kT/(kT-1)) * RT * T_g;
        if abs(gas_enthalpy) < 1e-6;  return;  end

        num_lam = 1 - compress_work / (gas_enthalpy * eta_k);
        den_lam = 1 - compress_work / (gas_enthalpy * eta_k * eta_t);
        if abs(den_lam) < 1e-10;  return;  end
        lambda_heat = num_lam / den_lam;
        if ~isfinite(lambda_heat);  return;  end

        % (7) 进口总压恢复系数
        sigma_bx = sigma_cc * sigma_kan;

        % (8) 单位自由能
        exp_T = (kT - 1) / kT;
        exp_pr_denom = tau_v * sigma_bx * pi_k * sigma_kask * sigma_ks;
        if exp_pr_denom <= 0;  return;  end
        expansion_term = (1.0 / exp_pr_denom)^exp_T;
        if ~isfinite(expansion_term);  return;  end

        term1 = (kT/(kT-1)) * RT * T_g * (1 - expansion_term);

        compress_work2 = (k_air/(k_air-1)) * R_air * T_B * ...
                         (pi_k^((k_air-1)/k_air) - 1);
        denom2 = (1 + g_T) * eta_k * eta_T * eta_t * eta_m * (1 - d);
        if abs(denom2) < 1e-10;  return;  end
        term2 = compress_work2 / denom2;

        L_sv = lambda_heat * (term1 - term2);
        if ~isfinite(L_sv) || L_sv <= 0;  return;  end

        % (9) 最优自由能分配系数
        V2_term = m * V_flight^2;
        num_xpc = 1 + V2_term / (2 * L_sv * eta_tv * eta_v * eta_c2);
        den_xpc = 1 + (m * eta_tv * eta_v * eta_c2) / (eta_c1 * lambda);
        if abs(den_xpc) < 1e-10;  return;  end
        x_pc = num_xpc / den_xpc;
        if ~isfinite(x_pc) || x_pc <= 0;  return;  end

        % (10) 比推力
        inner_sq1 = 2 * eta_c1 * lambda * x_pc * L_sv;
        if inner_sq1 < 0;  return;  end
        V_j1 = (1 + g_T) * sqrt(inner_sq1) - V_flight;

        inner_sq2 = 2 * (1 - x_pc) / m * L_sv * eta_tv * eta_v * eta_c2 ...
                    + V_flight^2;
        if inner_sq2 < 0;  return;  end
        V_j2 = sqrt(inner_sq2) - V_flight;

        R_ud = (1/(1+m)) * V_j1 + (m/(1+m)) * V_j2;
        if ~isfinite(R_ud) || R_ud <= 0;  return;  end

        % (11) 比油耗
        denom_C = R_ud * (1 + m);
        if abs(denom_C) < 1e-10;  return;  end
        C_ud = 3600 * g_T * (1 - d) / denom_C;
        if ~isfinite(C_ud) || C_ud <= 0;  return;  end

        y = [R_ud, C_ud];

        aux.T_B         = T_B;
        aux.T_k         = T_k;
        aux.tau_v       = tau_v;
        aux.g_T         = g_T;
        aux.lambda_heat = lambda_heat;
        aux.sigma_bx    = sigma_bx;
        aux.L_sv        = L_sv;
        aux.x_pc        = x_pc;
        aux.kT          = kT;
        aux.RT          = RT;
        aux.delta       = d;

    catch ME
        warning('engine_forward: %s', ME.message);
    end
end

%% eta_identifiability_analysis.m
%
% 对发动机热力学模型中的四个效率修正参数
%   theta = [eta_k, eta_t, eta_T, eta_m]
% 进行系统性可辨识性分析，包含：
%   1. 局部灵敏度分析（有限差分 Jacobian，归一化灵敏度系数）
%   2. Fisher 信息矩阵（FIM）及 Cramér-Rao 下界
%   3. 奇异值分解（SVD）与共线性指数
%   4. 剖面似然分析（1D 逐参数扫描）
%   5. 配对剖面似然等高线（2D 两两组合）
%
% 本文件自包含所有辅助函数，无需额外依赖。
%
% 作者: Claude (claude/eta-identifiability-analysis-MqDPX)
% 日期: 2026-03-21
%--------------------------------------------------------------------------

clear; clc; close all;

%% ========================================================================
%% 0. 模型参数配置
%% ========================================================================

param_names        = {'eta\_k', 'eta\_t', 'eta\_T', 'eta\_m'};
param_labels_latex = {'$\eta_k$','$\eta_t$','$\eta_T$','$\eta_m$'};
n_params = 4;

% 均匀先验上下界
lb = [0.84, 0.86, 0.97, 0.98];
ub = [0.86, 0.92, 0.99, 0.995];

% 真值（用于计算点处灵敏度）
theta_true = [0.855, 0.9, 0.98, 0.99];

% 工况参数
cond.T_H      = 288;
cond.M_flight = 0.0;
cond.m        = 10.0;
cond.pi_k     = 33.0;
cond.T_g      = 1700.0;

% 固定参数
theta_fixed = [1.03, 0.87, 0.92, 0.95, 0.94, 1.00, 0.98, 0.99, 0.96];

% 观测噪声（相对标准差 0.1%，与 TMCMC.m 一致）
noise_rel = 0.001;

%% ========================================================================
%% 1. 前向模型验证
%% ========================================================================

[y_nom, ~] = engine_forward(theta_true, theta_fixed, cond);
assert(all(isfinite(y_nom)), '前向模型在 theta_true 处返回非有限值，请检查参数设置');

sigma_R = noise_rel * y_nom(1);
sigma_C = noise_rel * y_nom(2);
Sigma   = diag([sigma_R^2, sigma_C^2]);   % 观测噪声协方差矩阵

fprintf('===== 前向模型标称输出 =====\n');
fprintf('  R_ud = %.4f [N·s/kg]\n', y_nom(1));
fprintf('  C_ud = %.6f [kg/(N·h)]\n', y_nom(2));
fprintf('  sigma_R = %.4e, sigma_C = %.4e\n\n', sigma_R, sigma_C);

%% ========================================================================
%% 2. 局部灵敏度分析 —— Jacobian 矩阵（中心差分）
%% ========================================================================

fprintf('===== 局部灵敏度分析 =====\n');

h_frac = 1e-4;          % 相对步长
J      = zeros(2, n_params);    % Jacobian: J_ij = dy_i/dtheta_j

for j = 1:n_params
    dh         = h_frac * theta_true(j);
    theta_p    = theta_true;  theta_p(j) = theta_true(j) + dh;
    theta_m    = theta_true;  theta_m(j) = theta_true(j) - dh;
    [yp, ~]    = engine_forward(theta_p, theta_fixed, cond);
    [ym, ~]    = engine_forward(theta_m, theta_fixed, cond);
    J(:, j)    = (yp - ym) / (2 * dh);
end

% 归一化灵敏度系数 S_ij = (dy_i/dtheta_j) * (theta_j / y_i)
S = zeros(2, n_params);
for i = 1:2
    for j = 1:n_params
        S(i, j) = J(i, j) * theta_true(j) / y_nom(i);
    end
end

output_labels = {'R_{ud}', 'C_{ud}'};
fprintf('  归一化灵敏度系数矩阵 S_ij (行=输出, 列=参数):\n');
fprintf('  %12s', '');
for j = 1:n_params; fprintf('%12s', param_names{j}); end
fprintf('\n');
for i = 1:2
    fprintf('  %12s', output_labels{i});
    for j = 1:n_params; fprintf('%12.4f', S(i,j)); end
    fprintf('\n');
end
fprintf('\n');

%% ========================================================================
%% 3. Fisher 信息矩阵（FIM）与 Cramér-Rao 下界
%% ========================================================================

fprintf('===== Fisher 信息矩阵分析 =====\n');

% FIM = J' * Sigma^{-1} * J   (4×4)
Sigma_inv = inv(Sigma);
FIM = J' * Sigma_inv * J;

fprintf('  FIM (4×4):\n');
for i = 1:n_params
    fprintf('  ');
    for j = 1:n_params
        fprintf('%12.4e', FIM(i,j));
    end
    fprintf('\n');
end

% Cramér-Rao 下界：最小可达方差 = diag(pinv(FIM))
% 注：FIM 是 4×4，但输出仅 2 维，秩 ≤ 2，必须用伪逆（pinv）
[FIM_eig_vec, FIM_eig_val] = eig(FIM);
eig_vals = diag(FIM_eig_val);

% 条件数：只考虑正特征值（剔除数值噪声引起的零/负特征值）
pos_eigs = eig_vals(eig_vals > 0);
if numel(pos_eigs) >= 2
    cond_FIM = max(pos_eigs) / min(pos_eigs);
elseif numel(pos_eigs) == 1
    cond_FIM = Inf;   % 仅 1 个正特征值，秩严重不足
else
    cond_FIM = NaN;
end

fprintf('\n  FIM 特征值: ');
fprintf('%.4e  ', sort(eig_vals, 'descend'));
fprintf('\n  FIM 有效秩（正特征值个数）: %d / %d\n', numel(pos_eigs), n_params);
fprintf('  FIM 条件数（仅正特征值）: %.4e\n', cond_FIM);

% 用伪逆计算 CR 下界（对秩亏 FIM 同样适用）
CovCR  = pinv(FIM);
std_CR = sqrt(abs(diag(CovCR)));   % abs 防止数值噪声
rsd_CR = std_CR ./ theta_true(:);

fprintf('\n  Cramér-Rao 下界（最小估计不确定度，基于 FIM 伪逆）:\n');
fprintf('  %-12s %12s %12s %12s %12s\n', '参数', '真值', 'CR_std', 'CR_rsd(%)', '先验宽度');
for j = 1:n_params
    prior_width = ub(j) - lb(j);
    fprintf('  %-12s %12.4f %12.4e %12.4f %12.4f\n', ...
        param_names{j}, theta_true(j), std_CR(j), rsd_CR(j)*100, prior_width);
end

% 参数相关矩阵（来自 FIM 伪逆）
d_cov  = diag(CovCR);
if all(d_cov > 0)
    Dmat   = diag(1 ./ sqrt(d_cov));
    CorrCR = Dmat * CovCR * Dmat;
else
    CorrCR = NaN(n_params, n_params);
end

fprintf('\n  参数相关矩阵（基于 FIM 伪逆）:\n');
fprintf('  %12s', '');
for j = 1:n_params; fprintf('%12s', param_names{j}); end
fprintf('\n');
for i = 1:n_params
    fprintf('  %12s', param_names{i});
    for j = 1:n_params; fprintf('%12.4f', CorrCR(i,j)); end
    fprintf('\n');
end
fprintf('\n');

%% ========================================================================
%% 4. SVD 分析与共线性指数
%% ========================================================================

fprintf('===== SVD 与共线性分析 =====\n');

% 对量纲一化 Jacobian 做 SVD（每列按参数范围归一化）
J_scaled = J * diag((ub - lb) / 2);   % 将参数缩放至 [-1, 1] 范围
% 再按输出方差归一化，得到无量纲灵敏度
J_norm = Sigma_inv^0.5 * J_scaled;    % 2×4

[U_svd, Sv_diag, V_svd] = svd(J_norm, 'econ');
sv = diag(Sv_diag);

fprintf('  缩放 Jacobian 奇异值: ');
fprintf('%.4f  ', sv);
fprintf('\n');

% 共线性指数 γ：最大奇异值 / 最小奇异值
gamma = max(sv) / min(sv);
fprintf('  共线性指数 γ = %.4f\n', gamma);
if gamma < 10
    fprintf('  → 参数组合近似正交，共线性低\n');
elseif gamma < 100
    fprintf('  → 存在中等共线性，部分参数组合有关联\n');
else
    fprintf('  → 高共线性，存在近似不可辨识参数组合\n');
end

% 最小奇异值对应的右奇异向量：最难辨识的参数组合
fprintf('\n  对应奇异值的右奇异向量 V（列 = 参数组合方向）:\n');
fprintf('  %12s', '');
for k = 1:length(sv); fprintf('  sv=%.3f', sv(k)); end
fprintf('\n');
for j = 1:n_params
    fprintf('  %12s', param_names{j});
    for k = 1:length(sv); fprintf('%10.4f', V_svd(j,k)); end
    fprintf('\n');
end
fprintf('\n');

%% ========================================================================
%% 5. 1D 剖面似然分析
%% ========================================================================

fprintf('===== 1D 剖面似然分析 =====\n');

% 以真值为参考点的相对似然（归一化到最大=0）
n_grid_1d = 300;

fig_profile = figure('Name','1D 剖面似然','NumberTitle','off', ...
    'Position',[100 100 1200 280]);

ll_profile = cell(n_params, 1);
grid_1d    = cell(n_params, 1);

for j = 1:n_params
    theta_grid = linspace(lb(j), ub(j), n_grid_1d);
    ll_vec     = zeros(1, n_grid_1d);

    for k = 1:n_grid_1d
        theta_test     = theta_true;
        theta_test(j)  = theta_grid(k);
        [yp, ~]        = engine_forward(theta_test, theta_fixed, cond);
        if all(isfinite(yp))
            rR        = (y_nom(1) - yp(1)) / sigma_R;
            rC        = (y_nom(2) - yp(2)) / sigma_C;
            ll_vec(k) = -0.5 * (rR^2 + rC^2);
        else
            ll_vec(k) = -Inf;
        end
    end

    % 归一化
    ll_vec = ll_vec - max(ll_vec(isfinite(ll_vec)));

    ll_profile{j} = ll_vec;
    grid_1d{j}    = theta_grid;

    % 计算似然半高宽（近似 1-sigma 区间）
    above_half = theta_grid(ll_vec >= -0.5);
    if ~isempty(above_half)
        ci_lo = min(above_half);
        ci_hi = max(above_half);
    else
        ci_lo = NaN; ci_hi = NaN;
    end

    fprintf('  %s: 剖面 68%% CI ≈ [%.5f, %.5f]  (宽度 %.5f)\n', ...
        param_names{j}, ci_lo, ci_hi, ci_hi - ci_lo);

    subplot(1, n_params, j);
    plot(theta_grid, ll_vec, 'b-', 'LineWidth', 1.5);
    hold on;
    xline(theta_true(j), 'r--', 'LineWidth', 1.2);
    yline(-0.5, 'k:', 'LineWidth', 1.0);
    yline(-2.0, 'k:', 'LineWidth', 0.8);
    ylim([-6, 0.5]);
    xlabel(param_labels_latex{j}, 'Interpreter','latex', 'FontSize',12);
    if j == 1; ylabel('ln L (归一化)', 'Interpreter','none'); end
    title(param_names{j}, 'Interpreter','none');
    grid on; box on;
end

sgtitle('1D 剖面似然（其余参数固定在真值）','FontSize',13,'FontWeight','bold','Interpreter','none');
saveas(fig_profile, 'identifiability_1d_profile.png');
fprintf('\n  图像已保存: identifiability_1d_profile.png\n\n');

%% ========================================================================
%% 6. 2D 配对剖面似然等高线
%% ========================================================================

fprintf('===== 2D 配对剖面似然等高线 =====\n');

n_grid_2d = 80;   % 每维网格数（80×80 = 6400 次前向模拟/图）
pairs = nchoosek(1:n_params, 2);   % 所有两两组合 C(4,2)=6 对
n_pairs = size(pairs, 1);

fig_2d = figure('Name','2D 配对剖面似然','NumberTitle','off', ...
    'Position',[50 50 1400 900]);

for p = 1:n_pairs
    i = pairs(p, 1);
    j = pairs(p, 2);

    gi = linspace(lb(i), ub(i), n_grid_2d);
    gj = linspace(lb(j), ub(j), n_grid_2d);
    LL = zeros(n_grid_2d, n_grid_2d);

    for ri = 1:n_grid_2d
        for rj = 1:n_grid_2d
            theta_test    = theta_true;
            theta_test(i) = gi(ri);
            theta_test(j) = gj(rj);
            [yp, ~]       = engine_forward(theta_test, theta_fixed, cond);
            if all(isfinite(yp))
                rR         = (y_nom(1) - yp(1)) / sigma_R;
                rC         = (y_nom(2) - yp(2)) / sigma_C;
                LL(ri, rj) = -0.5 * (rR^2 + rC^2);
            else
                LL(ri, rj) = -Inf;
            end
        end
    end
    LL = LL - max(LL(:));

    subplot(2, 3, p);
    contourf(gj, gi, LL, [-9 -6 -4 -2 -1 -0.5 0], 'LineColor','none');
    hold on;
    contour(gj, gi, LL, [-2 -0.5], 'k-', 'LineWidth', 0.8);
    plot(theta_true(j), theta_true(i), 'r+', 'MarkerSize', 10, 'LineWidth', 2);
    colorbar;
    xlabel(param_labels_latex{j}, 'Interpreter','latex', 'FontSize',11);
    ylabel(param_labels_latex{i}, 'Interpreter','latex', 'FontSize',11);
    title(sprintf('%s  vs  %s', param_names{i}, param_names{j}), 'Interpreter','none');
    grid on; box on;

    fprintf('  对 (%s, %s) 完成\n', param_names{i}, param_names{j});
end

sgtitle('2D 配对剖面似然等高线（其余参数固定在真值）', ...
    'FontSize',13,'FontWeight','bold','Interpreter','none');
saveas(fig_2d, 'identifiability_2d_contours.png');
fprintf('\n  图像已保存: identifiability_2d_contours.png\n\n');

%% ========================================================================
%% 7. 综合可辨识性报告
%% ========================================================================

fprintf('========================================================\n');
fprintf('        综合可辨识性分析报告\n');
fprintf('========================================================\n');
fprintf('  FIM 条件数       : %.4e\n', cond_FIM);
fprintf('  共线性指数 γ     : %.4f\n', gamma);
fprintf('\n');
fprintf('  %-12s %10s %10s %10s\n', '参数', 'CR_rsd(%)', '先验宽度', '可辨识性');
for j = 1:n_params
    if isfinite(std_CR(j))
        rsd_pct = rsd_CR(j) * 100;
        if rsd_pct < 5
            level = '良好';
        elseif rsd_pct < 20
            level = '一般';
        else
            level = '差';
        end
        fprintf('  %-12s %10.3f %10.4f %10s\n', ...
            param_names{j}, rsd_pct, ub(j)-lb(j), level);
    else
        fprintf('  %-12s %10s %10.4f %10s\n', ...
            param_names{j}, 'Inf', ub(j)-lb(j), '不可辨识');
    end
end
fprintf('========================================================\n\n');

%% ========================================================================
%%                     辅助函数（自包含）
%% ========================================================================

%% --- 分段绝热指数 ---
function kT = piecewise_kT(T_g)
    if T_g > 1600
        kT = 1.25;
    elseif T_g > 1400
        kT = 1.30;
    else
        kT = 1.33;
    end
end

%% --- 分段燃气常数 ---
function RT = piecewise_RT(T_g)
    if T_g > 1600
        RT = 288.6;
    elseif T_g > 1400
        RT = 288.0;
    else
        RT = 287.6;
    end
end

%% --- 冷却引气系数 ---
function d = delta_cooling(T_g)
    d = max(0.0, min(0.15, 0.02 + (T_g - 1200) / 100 * 0.02));
end

%% --- 前向模型（与 TMCMC.m 完全一致）---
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
        k_air = 1.4;
        R_air = 287.3;
        a = sqrt(k_air * R_air * T_H);
        if ~isfinite(a) || a <= 0; return; end
        V_flight = a * M_flight;

        kT = piecewise_kT(T_g);
        RT = piecewise_RT(T_g);
        d  = delta_cooling(T_g);

        inner = 1 + V_flight^2 / (2 * (k_air/(k_air-1)) * R_air * T_H);
        if inner <= 0; return; end
        tau_v = inner^(k_air / (k_air - 1));
        T_B   = T_H * (inner^k_air);
        if ~isfinite(T_B) || T_B <= 0; return; end

        pi_k_ratio = pi_k^((k_air-1)/k_air);
        if ~isfinite(pi_k_ratio) || pi_k_ratio < 1; return; end
        T_k = T_B * (1 + (pi_k_ratio - 1) / eta_k);
        if ~isfinite(T_k) || T_k <= 0; return; end

        g_T = 3e-5 * T_g - 2.69e-5 * T_k - 0.003;
        if ~isfinite(g_T) || g_T <= 0; return; end

        compress_work = (k_air/(k_air-1)) * R_air * T_B * (pi_k_ratio - 1);
        gas_enthalpy  = (kT/(kT-1)) * RT * T_g;
        if abs(gas_enthalpy) < 1e-6; return; end

        num_lambda = 1 - compress_work / (gas_enthalpy * eta_k);
        den_lambda = 1 - compress_work / (gas_enthalpy * eta_k * eta_t);
        if abs(den_lambda) < 1e-10; return; end
        lambda_heat = num_lambda / den_lambda;
        if ~isfinite(lambda_heat); return; end

        sigma_bx = sigma_cc * sigma_kan;

        exp_T = (kT - 1) / kT;
        expansion_pr_denom = tau_v * sigma_bx * pi_k * sigma_kask * sigma_ks;
        if expansion_pr_denom <= 0; return; end
        expansion_term = (1.0 / expansion_pr_denom)^exp_T;
        if ~isfinite(expansion_term); return; end

        term1 = (kT / (kT - 1)) * RT * T_g * (1 - expansion_term);

        compress_work = (k_air / (k_air - 1)) * R_air * T_B * ...
            (pi_k^((k_air - 1) / k_air) - 1);

        denom2 = (1 + g_T) * eta_k * eta_T * eta_t * eta_m * (1 - d);
        if abs(denom2) < 1e-10; return; end
        term2 = compress_work / denom2;

        L_sv = lambda_heat * (term1 - term2);
        if ~isfinite(L_sv) || L_sv <= 0; return; end

        V2_term = m * V_flight^2;
        num_xpc = 1 + V2_term / (2 * L_sv * eta_tv * eta_v * eta_c2);
        den_xpc = 1 + (m * eta_tv * eta_v * eta_c2) / (eta_c1 * lambda);
        if abs(den_xpc) < 1e-10; return; end
        x_pc = num_xpc / den_xpc;
        if ~isfinite(x_pc) || x_pc <= 0; return; end

        inner_sq1 = 2 * eta_c1 * lambda * x_pc * L_sv;
        if inner_sq1 < 0; return; end
        V_j1 = (1 + g_T) * sqrt(inner_sq1) - V_flight;

        inner_sq2 = 2 * (1 - x_pc) / m * L_sv * eta_tv * eta_v * eta_c2 + V_flight^2;
        if inner_sq2 < 0; return; end
        V_j2 = sqrt(inner_sq2) - V_flight;

        R_ud = (1/(1+m)) * V_j1 + (m/(1+m)) * V_j2;
        if ~isfinite(R_ud) || R_ud <= 0; return; end

        denom_C = R_ud * (1 + m);
        if abs(denom_C) < 1e-10; return; end
        C_ud = 3600 * g_T * (1 - d) / denom_C;
        if ~isfinite(C_ud) || C_ud <= 0; return; end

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

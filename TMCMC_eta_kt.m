clear; clc; close all;

%% =====================================================================
%% TMCMC 推断 eta_k 与 eta_t 的后验分布
%% 固定其余 11 个参数：eta_T, eta_m 及 9 个效率/压力损失系数
%% =====================================================================

%% =====================================================================
%% 1. 参数定义
%% =====================================================================

% 待标定参数：eta_k（压气机效率）、eta_t（涡轮效率）
param_labels       = {'eta_k', 'eta_t'};
param_names        = {'eta_k', 'eta_t'};
param_labels_latex = {'$\eta_k$', '$\eta_t$'};

n_params = 2;

% 均匀先验上下界
lb = [0.84, 0.86];
ub = [0.86, 0.92];

% 待标定参数真值
theta_true = [0.855, 0.900];

% ---- 固定参数（共 11 个） ----
% 固定的性能参数：eta_T、eta_m
eta_T_fix = 0.980;   % 涡轮总效率（固定）
eta_m_fix = 0.990;   % 机械效率（固定）

% 固定的工程参数（原 theta_f，共 9 个）
%   lambda  eta_v  eta_tv  eta_c1  eta_c2  sigma_cc  sigma_kan  sigma_kask  sigma_ks
theta_f = [1.03, 0.87, 0.92, 0.95, 0.94, 1.00, 0.98, 0.99, 0.96];

% 工况参数
cond.T_H      = 288;
cond.M_flight = 0.0;
cond.m        = 10.0;
cond.pi_k     = 33.0;
cond.T_g      = 1700.0;

assert(all(theta_true >= lb) && all(theta_true <= ub), 'theta_true 超出先验范围');

fprintf('===== 固定参数 =====\n');
fprintf('  eta_T = %.4f  (涡轮总效率，固定)\n', eta_T_fix);
fprintf('  eta_m = %.4f  (机械效率，固定)\n', eta_m_fix);
fprintf('  lambda=%.2f  eta_v=%.2f  eta_tv=%.2f  eta_c1=%.2f  eta_c2=%.2f\n', ...
    theta_f(1), theta_f(2), theta_f(3), theta_f(4), theta_f(5));
fprintf('  sigma_cc=%.2f  sigma_kan=%.2f  sigma_kask=%.2f  sigma_ks=%.2f\n\n', ...
    theta_f(6), theta_f(7), theta_f(8), theta_f(9));

fprintf('===== 工况参数 =====\n');
fprintf('  T_H=%g K  M_flight=%g  m=%g  pi_k=%g  T_g=%g K\n\n', ...
    cond.T_H, cond.M_flight, cond.m, cond.pi_k, cond.T_g);

%% =====================================================================
%% 2. 前向模型验证
%% =====================================================================

fprintf('===== 前向模型验证 =====\n');
[y_true, ~] = fwd_2param(theta_true, eta_T_fix, eta_m_fix, theta_f, cond);
if ~all(isfinite(y_true))
    error('前向模型在 theta_true 处输出非有限值');
end
fprintf('  R_ud = %.4f  [N·s/kg]\n', y_true(1));
fprintf('  C_ud = %.6f [kg/(N·h)]\n\n', y_true(2));

%% =====================================================================
%% 3. 生成虚拟观测数据
%% =====================================================================

rng(2026);
data = gen_data(theta_true, eta_T_fix, eta_m_fix, theta_f, cond, 0.001, 0.001);

fprintf('===== 虚拟观测数据 =====\n');
fprintf('  R: 真值=%.4f, 观测=%.4f, sigma_R=%.4f\n', ...
    data.R_true, data.R_obs, data.sigma_R);
fprintf('  C: 真值=%.6f, 观测=%.6f, sigma_C=%.6f\n\n', ...
    data.C_true, data.C_obs, data.sigma_C);

%% =====================================================================
%% 4. TMCMC 算法配置
%% =====================================================================

opts.N          = 10000;
opts.COV_target = 1.0;
opts.N_MCMC     = 8;
opts.scale      = 0.80;
opts.max_stages = 60;

fprintf('===== TMCMC 配置 =====\n');
fprintf('  粒子数 N=%d, COV_target=%.1f, N_MCMC=%d, scale=%.2f\n\n', ...
    opts.N, opts.COV_target, opts.N_MCMC, opts.scale);

%% =====================================================================
%% 5. 运行 TMCMC
%% =====================================================================

fprintf('===== 运行 TMCMC（仅标定 eta_k 与 eta_t） =====\n');
results = run_tmcmc_2p(data, eta_T_fix, eta_m_fix, theta_f, cond, lb, ub, opts);
fprintf('\nTMCMC 完成，共 %d 个过渡阶段\n\n', results.n_stages);

%% =====================================================================
%% 6. 后验统计
%% =====================================================================

fprintf('后验统计结果\n');
fprintf('%-12s %8s %10s %10s %10s %10s\n', ...
    '参数','真值','后验均值','MAP','CI95_低','CI95_高');
fprintf('%s\n', repmat('-',1,66));
for i = 1:n_params
    fprintf('%-12s %8.4f %10.4f %10.4f %10.4f %10.4f\n', ...
        param_names{i}, theta_true(i), results.theta_mean(i), ...
        results.theta_map(i), results.theta_ci95(i,1), results.theta_ci95(i,2));
end
fprintf('\n');

%% =====================================================================
%% 7. 后验预测对比
%% =====================================================================

[y_mn, ~] = fwd_2param(results.theta_mean, eta_T_fix, eta_m_fix, theta_f, cond);
[y_mp, ~] = fwd_2param(results.theta_map,  eta_T_fix, eta_m_fix, theta_f, cond);

fprintf('后验预测对比\n');
fprintf('  %-18s %14s %16s\n', '','R_ud [N·s/kg]','C_ud [kg/(N·h)]');
fprintf('  %-18s %14.4f %16.6f\n','真值',         data.R_true, data.C_true);
fprintf('  %-18s %14.4f %16.6f\n','观测值',       data.R_obs,  data.C_obs);
fprintf('  %-18s %14.4f %16.6f\n','后验均值预测', y_mn(1),     y_mn(2));
fprintf('  %-18s %14.4f %16.6f\n','MAP 预测',     y_mp(1),     y_mp(2));
fprintf('\n');
fprintf('  后验均值相对误差: R=%.3f%%, C=%.3f%%\n', ...
    abs(y_mn(1)-data.R_true)/data.R_true*100, ...
    abs(y_mn(2)-data.C_true)/data.C_true*100);
fprintf('  MAP    相对误差: R=%.3f%%, C=%.3f%%\n\n', ...
    abs(y_mp(1)-data.R_true)/data.R_true*100, ...
    abs(y_mp(2)-data.C_true)/data.C_true*100);

%% =====================================================================
%% 8. 绘图
%% =====================================================================

plot_results_2p(results, theta_true, lb, ub, param_labels, param_labels_latex);

%% =====================================================================
%%                         子函数
%% =====================================================================

%% --- 分段绝热指数 ---
function kT = piecewise_kT(T_g)
    if T_g > 1600
        kT = 1.25;
    elseif T_g > 1400 && T_g <= 1600
        kT = 1.30;
    else
        kT = 1.33;
    end
end

%% --- 分段燃气常数 ---
function RT = piecewise_RT(T_g)
    if T_g > 1600
        RT = 288.6;
    elseif T_g > 1400 && T_g <= 1600
        RT = 288.0;
    else
        RT = 287.6;
    end
end

%% --- 冷却引气系数 ---
function d = delta_cooling(T_g)
    d = max(0.0, min(0.15, 0.02 + (T_g - 1200)/100*0.02));
end

%% --- 完整前向模型（与 TMCMC.m 保持一致） ---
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
        if ~isfinite(a) || a <= 0, return; end
        V_flight = a * M_flight;

        kT = piecewise_kT(T_g);
        RT = piecewise_RT(T_g);
        d  = delta_cooling(T_g);

        inner = 1 + V_flight^2 / (2 * (k_air/(k_air-1)) * R_air * T_H);
        if inner <= 0, return; end
        tau_v = inner^(k_air / (k_air - 1));
        T_B   = T_H * (inner^k_air);
        if ~isfinite(T_B) || T_B <= 0, return; end

        pi_k_ratio = pi_k^((k_air-1)/k_air);
        if ~isfinite(pi_k_ratio) || pi_k_ratio < 1, return; end
        T_k = T_B * (1 + (pi_k_ratio - 1) / eta_k);
        if ~isfinite(T_k) || T_k <= 0, return; end

        g_T = 3e-5 * T_g - 2.69e-5 * T_k - 0.003;
        if ~isfinite(g_T) || g_T <= 0, return; end

        compress_work = (k_air/(k_air-1)) * R_air * T_B * (pi_k_ratio - 1);
        gas_enthalpy  = (kT/(kT-1)) * RT * T_g;
        if abs(gas_enthalpy) < 1e-6, return; end

        num_lambda = 1 - compress_work / (gas_enthalpy * eta_k);
        den_lambda = 1 - compress_work / (gas_enthalpy * eta_k * eta_t);
        if abs(den_lambda) < 1e-10, return; end
        lambda_heat = num_lambda / den_lambda;
        if ~isfinite(lambda_heat), return; end

        sigma_bx = sigma_cc * sigma_kan;

        exp_T = (kT - 1) / kT;
        expansion_pr_denom = tau_v * sigma_bx * pi_k * sigma_kask * sigma_ks;
        if expansion_pr_denom <= 0, return; end
        expansion_term = (1.0 / expansion_pr_denom)^exp_T;
        if ~isfinite(expansion_term), return; end

        term1 = (kT / (kT - 1)) * RT * T_g * (1 - expansion_term);

        compress_work = (k_air / (k_air - 1)) * R_air * T_B * ...
            (pi_k^((k_air - 1) / k_air) - 1);

        denom2 = (1 + g_T) * eta_k * eta_T * eta_t * eta_m * (1 - d);
        if abs(denom2) < 1e-10, return; end
        term2 = compress_work / denom2;

        L_sv = lambda_heat * (term1 - term2);
        if ~isfinite(L_sv) || L_sv <= 0, return; end

        V2_term = m * V_flight^2;
        num_xpc = 1 + V2_term / (2 * L_sv * eta_tv * eta_v * eta_c2);
        den_xpc = 1 + (m * eta_tv * eta_v * eta_c2) / (eta_c1 * lambda);
        if abs(den_xpc) < 1e-10, return; end
        x_pc = num_xpc / den_xpc;
        if ~isfinite(x_pc) || x_pc <= 0, return; end

        inner_sq1 = 2 * eta_c1 * lambda * x_pc * L_sv;
        if inner_sq1 < 0, return; end
        V_j1 = (1 + g_T) * sqrt(inner_sq1) - V_flight;

        inner_sq2 = 2 * (1 - x_pc) / m * L_sv * eta_tv * eta_v * eta_c2 + V_flight^2;
        if inner_sq2 < 0, return; end
        V_j2 = sqrt(inner_sq2) - V_flight;

        R_ud = (1/(1+m)) * V_j1 + (m/(1+m)) * V_j2;
        if ~isfinite(R_ud) || R_ud <= 0, return; end

        denom_C = R_ud * (1 + m);
        if abs(denom_C) < 1e-10, return; end
        C_ud = 3600 * g_T * (1 - d) / denom_C;
        if ~isfinite(C_ud) || C_ud <= 0, return; end

        y = [R_ud, C_ud];
        aux.T_B = T_B; aux.T_k = T_k; aux.g_T = g_T;
        aux.lambda_heat = lambda_heat; aux.L_sv = L_sv;

    catch ME
        warning('engine_forward: %s', ME.message);
    end
end

%% --- 2 参数封装前向模型 ---
%  theta2 = [eta_k, eta_t]；eta_T、eta_m 作为固定值传入
function [y, aux] = fwd_2param(theta2, eta_T_fix, eta_m_fix, theta_f, cond)
    theta_s = [theta2(1), theta2(2), eta_T_fix, eta_m_fix];
    [y, aux] = engine_forward(theta_s, theta_f, cond);
end

%% --- 生成虚拟观测 ---
function data = gen_data(theta2, eta_T_fix, eta_m_fix, theta_f, cond, nR, nC)
    [yt, ~] = fwd_2param(theta2, eta_T_fix, eta_m_fix, theta_f, cond);
    if ~all(isfinite(yt))
        error('gen_data: 前向模型失效');
    end
    sR = nR * abs(yt(1));
    sC = nC * abs(yt(2));
    data.R_true  = yt(1);
    data.C_true  = yt(2);
    data.R_obs   = yt(1) + sR * randn();
    data.C_obs   = yt(2) + sC * randn();
    data.sigma_R = sR;
    data.sigma_C = sC;
end

%% --- 对数似然（仅用 2 个标定参数） ---
function ll = log_like_2p(theta2, eta_T_fix, eta_m_fix, theta_f, data, cond)
    ll = -Inf;
    [yp, ~] = fwd_2param(theta2, eta_T_fix, eta_m_fix, theta_f, cond);
    if ~all(isfinite(yp)), return; end
    rR = (data.R_obs - yp(1)) / data.sigma_R;
    rC = (data.C_obs - yp(2)) / data.sigma_C;
    ll = -0.5 * (rR^2 + rC^2);
    if ~isfinite(ll), ll = -Inf; end
end

%% --- COV 辅助函数 ---
function cv = compute_cov(ll_vec, db)
    if db <= 0
        cv = 0; return;
    end
    lw = db * ll_vec;
    lw = lw - max(lw);
    w  = exp(lw);
    mu = mean(w);
    if mu <= 0
        cv = Inf; return;
    end
    cv = std(w) / mu;
end

%% --- 求 beta_next（二分法） ---
function beta_next = find_next_beta(log_likes, beta_prev, cov_tgt)
    valid = isfinite(log_likes);
    if sum(valid) < 2
        beta_next = 1.0; return;
    end
    ll = log_likes(valid);
    if compute_cov(ll, 1.0 - beta_prev) <= cov_tgt
        beta_next = 1.0; return;
    end
    lo = beta_prev;
    hi = 1.0;
    for iter_bisect = 1:60
        mid = 0.5 * (lo + hi);
        if compute_cov(ll, mid - beta_prev) <= cov_tgt
            lo = mid;
        else
            hi = mid;
        end
        if hi - lo < 1e-7, break; end
    end
    beta_next = min(max(lo, beta_prev + 1e-6), 1.0);
end

%% --- TMCMC 主算法（2 参数版） ---
function results = run_tmcmc_2p(data, eta_T_fix, eta_m_fix, theta_f, cond, lb, ub, opts)
    N       = opts.N;
    n_p     = length(lb);  % = 2
    cov_tgt = opts.COV_target;
    nMCMC   = opts.N_MCMC;
    sc      = opts.scale;

    % 阶段 0：均匀先验采样
    particles = bsxfun(@plus, lb, bsxfun(@times, ub - lb, rand(N, n_p)));
    log_L     = zeros(N, 1);

    fprintf('  初始化粒子似然...');
    for i = 1:N
        log_L(i) = log_like_2p(particles(i,:), eta_T_fix, eta_m_fix, theta_f, data, cond);
    end
    fprintf(' 完成（有效粒子 %d/%d）\n', sum(isfinite(log_L)), N);

    beta_cur = 0;
    betas    = 0;
    log_evid = 0;
    stage    = 0;
    acc_hist = [];

    while beta_cur < 1.0
        stage = stage + 1;
        if stage > opts.max_stages
            warning('达到最大阶段数上限 %d', opts.max_stages);
            break;
        end

        beta_new = find_next_beta(log_L, beta_cur, cov_tgt);
        db       = beta_new - beta_cur;

        % 重要性权重
        log_w = db * log_L;
        finite_mask = isfinite(log_w);
        lw_max = max(log_w(finite_mask));
        w = exp(log_w - lw_max);
        w(~isfinite(w)) = 0;
        w_sum = sum(w);
        if w_sum <= 0 || ~isfinite(w_sum)
            warning('权重和无效，提前停止');
            break;
        end
        w_n = w / w_sum;

        log_evid = log_evid + log(w_sum / N) + lw_max;

        % 多项式重采样
        idx   = datasample(1:N, N, 'Weights', w_n);
        pts_r = particles(idx, :);
        lL_r  = log_L(idx);

        % 提议协方差
        mu_w = (w_n' * particles);
        dif  = bsxfun(@minus, particles, mu_w);
        Sig  = (bsxfun(@times, dif, w_n))' * dif;
        Sig_prop = sc^2 * Sig + 1e-10 * eye(n_p);

        [L_ch, flg] = chol(Sig_prop, 'lower');
        if flg ~= 0
            L_ch = diag(sqrt(max(diag(Sig_prop), 1e-12)));
        end

        % MCMC 步
        pts_new = pts_r;
        lL_new  = lL_r;
        n_acc   = 0;

        for i = 1:N
            th_c = pts_r(i, :);
            llc  = beta_new * lL_r(i);

            for iter_mcmc = 1:nMCMC
                z    = randn(n_p, 1);
                th_p = th_c + (L_ch * z)';
                if any(th_p < lb) || any(th_p > ub), continue; end

                ll_raw = log_like_2p(th_p, eta_T_fix, eta_m_fix, theta_f, data, cond);
                llp    = beta_new * ll_raw;

                if log(rand()) < llp - llc
                    th_c  = th_p;
                    llc   = llp;
                    n_acc = n_acc + 1;
                end
            end

            pts_new(i, :) = th_c;
            lL_new(i)     = log_like_2p(th_c, eta_T_fix, eta_m_fix, theta_f, data, cond);
        end

        ar = n_acc / (N * nMCMC);
        acc_hist(end+1) = ar; %#ok<AGROW>

        fprintf('  Stage %2d: beta %.4f -> %.4f  |  MCMC 接受率 = %.3f\n', ...
            stage, beta_cur, beta_new, ar);

        particles = pts_new;
        log_L     = lL_new;
        beta_cur  = beta_new;
        betas(end+1) = beta_new; %#ok<AGROW>

        if beta_cur >= 1.0, break; end
    end

    % 后验统计
    th_mean = mean(particles, 1);
    th_std  = std(particles, 0, 1);
    [~, bi] = max(log_L);
    th_map  = particles(bi, :);

    ci95 = zeros(n_p, 2);
    for i = 1:n_p
        ci95(i, :) = quantile(particles(:, i), [0.025, 0.975]);
    end

    results.particles    = particles;
    results.log_L        = log_L;
    results.theta_mean   = th_mean;
    results.theta_std    = th_std;
    results.theta_map    = th_map;
    results.theta_ci95   = ci95;
    results.stage_betas  = betas;
    results.acc_hist     = acc_hist;
    results.log_evidence = log_evid;
    results.n_stages     = stage;
end

%% --- 绘图（2 参数专用） ---
function plot_results_2p(results, theta_true, lb, ub, param_labels, param_labels_latex)
    pts = results.particles;
    ns  = results.n_stages;

    col_hist    = [0.08, 0.38, 0.65];
    col_prior   = [1.00, 0.75, 0.10];
    col_kde     = [0.15, 0.75, 0.35];
    col_scatter = [0.10, 0.65, 0.60];

    %% ---- 图1: 二维联合后验 ----
    figure('Name','TMCMC 联合后验（eta_k vs eta_t）','Position',[60,40,900,820]);

    % 左上：eta_k 边缘
    subplot(2,2,1);
    histogram(pts(:,1), 60, 'Normalization','pdf', ...
        'FaceColor', col_hist, 'EdgeColor','none', 'FaceAlpha',0.85);
    hold on;
    xp = linspace(lb(1), ub(1), 200);
    plot(xp, ones(size(xp))/(ub(1)-lb(1)), '-', ...
        'Color', col_prior, 'LineWidth', 2, 'DisplayName','先验');
    [fk,xk] = ksdensity(pts(:,1), xp);
    plot(xk, fk, '--', 'Color', col_kde, 'LineWidth', 2, 'DisplayName','后验KDE');
    xline(theta_true(1), '-k', 'LineWidth', 1.5, 'DisplayName','真值');
    xline(results.theta_mean(1), '--r', 'LineWidth', 1.5, 'DisplayName','后验均值');
    xline(results.theta_map(1),  ':m',  'LineWidth', 1.5, 'DisplayName','MAP');
    xlim([lb(1), ub(1)]);
    xlabel(param_labels_latex{1}, 'Interpreter','latex', 'FontSize',12);
    ylabel('pdf', 'FontSize',11);
    title(sprintf('%s  真值=%.4f | 均值=%.4f | MAP=%.4f', ...
        param_labels{1}, theta_true(1), results.theta_mean(1), results.theta_map(1)), ...
        'FontSize',9, 'Interpreter','none');
    legend('Location','best','FontSize',8);
    grid on;

    % 右下：eta_t 边缘
    subplot(2,2,4);
    histogram(pts(:,2), 60, 'Normalization','pdf', ...
        'FaceColor', col_hist, 'EdgeColor','none', 'FaceAlpha',0.85);
    hold on;
    xp = linspace(lb(2), ub(2), 200);
    plot(xp, ones(size(xp))/(ub(2)-lb(2)), '-', ...
        'Color', col_prior, 'LineWidth', 2);
    [fk,xk] = ksdensity(pts(:,2), xp);
    plot(xk, fk, '--', 'Color', col_kde, 'LineWidth', 2);
    xline(theta_true(2), '-k', 'LineWidth', 1.5);
    xline(results.theta_mean(2), '--r', 'LineWidth', 1.5);
    xline(results.theta_map(2),  ':m',  'LineWidth', 1.5);
    xlim([lb(2), ub(2)]);
    xlabel(param_labels_latex{2}, 'Interpreter','latex', 'FontSize',12);
    ylabel('pdf', 'FontSize',11);
    title(sprintf('%s  真值=%.4f | 均值=%.4f | MAP=%.4f', ...
        param_labels{2}, theta_true(2), results.theta_mean(2), results.theta_map(2)), ...
        'FontSize',9, 'Interpreter','none');
    grid on;

    % 左下：2D KDE 热力图（eta_k 横轴，eta_t 纵轴）
    subplot(2,2,3);
    ng = 60;
    xg = linspace(lb(1), ub(1), ng);
    yg = linspace(lb(2), ub(2), ng);
    [Xg, Yg] = meshgrid(xg, yg);
    gpts = [Xg(:), Yg(:)];
    try
        f2d = ksdensity([pts(:,1), pts(:,2)], gpts);
        F2d = reshape(f2d, ng, ng);
    catch
        F2d = zeros(ng, ng);
    end
    imagesc(xg, yg, F2d);
    colormap(gca, parula);
    set(gca, 'YDir','normal');
    colorbar;
    hold on;
    plot(theta_true(1), theta_true(2), 'w+', 'MarkerSize',12, 'LineWidth',2.5);
    plot(results.theta_mean(1), results.theta_mean(2), 'r*', 'MarkerSize',10, 'LineWidth',2);
    plot(results.theta_map(1),  results.theta_map(2),  'm^', 'MarkerSize',9,  'LineWidth',2);
    xlim([lb(1), ub(1)]);
    ylim([lb(2), ub(2)]);
    xlabel(param_labels_latex{1}, 'Interpreter','latex', 'FontSize',12);
    ylabel(param_labels_latex{2}, 'Interpreter','latex', 'FontSize',12);
    title('联合后验 2D KDE 密度图', 'FontSize',10);
    legend({'真值','后验均值','MAP'}, 'Location','best', 'FontSize',8);
    grid on;

    % 右上：散点图
    subplot(2,2,2);
    scatter(pts(:,1), pts(:,2), 3, 'filled', ...
        'MarkerFaceColor', col_scatter, ...
        'MarkerFaceAlpha', 0.20, 'MarkerEdgeAlpha', 0.20);
    hold on;
    plot(theta_true(1), theta_true(2), 'r+', 'MarkerSize',12, 'LineWidth',2.5);
    plot(results.theta_mean(1), results.theta_mean(2), 'ks', 'MarkerSize',9, 'LineWidth',2);
    plot(results.theta_map(1),  results.theta_map(2),  'm^', 'MarkerSize',9, 'LineWidth',2);
    xlim([lb(1), ub(1)]);
    ylim([lb(2), ub(2)]);
    xlabel(param_labels_latex{1}, 'Interpreter','latex', 'FontSize',12);
    ylabel(param_labels_latex{2}, 'Interpreter','latex', 'FontSize',12);
    title('联合后验粒子散点图', 'FontSize',10);
    legend({'粒子','真值','后验均值','MAP'}, 'Location','best', 'FontSize',8);
    grid on;

    sgtitle('后验分布：\eta_k 与 \eta_t（固定其余 11 个参数）', ...
        'FontSize',13, 'FontWeight','bold');

    %% ---- 图2: beta 演化 + 接受率诊断 ----
    figure('Name','TMCMC 过程诊断','Position',[200,50,950,380]);

    subplot(1,2,1);
    plot(0:ns, results.stage_betas, 'bo-', ...
        'LineWidth',1.8, 'MarkerSize',7, 'MarkerFaceColor','b');
    xlabel('阶段序号', 'FontSize',11);
    ylabel('\beta', 'FontSize',11);
    title('温度参数 \beta 演化', 'FontSize',12);
    ylim([0, 1.05]);
    grid on; grid minor;

    subplot(1,2,2);
    bar(1:ns, results.acc_hist, 0.6, 'FaceColor',[0.30, 0.68, 0.38]);
    xlabel('阶段序号', 'FontSize',11);
    ylabel('MCMC 接受率', 'FontSize',11);
    title('各阶段 MCMC 接受率', 'FontSize',12);
    ylim([0, 1]);
    grid on; grid minor;

    sgtitle('TMCMC 过程诊断（eta_k & eta_t）', 'FontSize',12);
end

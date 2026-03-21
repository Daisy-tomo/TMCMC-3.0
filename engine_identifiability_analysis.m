%% ========================================================================
%  engine_identifiability_analysis.m
%  发动机修正参数可辨识性分析（单文件，可直接运行）
%
%  分析参数 : eta_k（压气机效率）eta_t（涡轮效率）
%             eta_m（机械效率）  eta_T（涡轮温比）
%  观测量   : R_ud（比推力）、C_ud（比油耗）
%  前向模型 : [yp, aux] = engine_forward(theta, theta_f, cond)
%
%  包含功能 :
%    1. 有限差分雅可比矩阵 J（2×4）+ 归一化灵敏度
%    2. Fisher 信息矩阵 F = J'*inv(Sigma)*J → 特征值、条件数、数值秩
%    3. 参数协方差（伪逆）→ 相关系数矩阵热图
%    4. 6 组两两参数二维误差面 contourf
%    5. 自动文字结论（可辨识性、耦合、建议固定）
%
%  依赖     : 无（不依赖任何额外工具箱）
%  作者     : 自动生成
%  日期     : 2026-03
%% ========================================================================

function engine_identifiability_analysis()

%% ====================================================================
%  ★ 用户配置区 —— 替换为自己的参数后直接运行 ★
%% ====================================================================

% ---------- 参数名称 ----------
param_names  = {'\eta_k', '\eta_t', '\eta_m', '\eta_T'};   % 用于图形（LaTeX）
param_labels = {'eta_k',  'eta_t',  'eta_m',  'eta_T'};    % 用于文字输出

% ---------- 参考点（标称值）----------
theta_ref = [1.00, 1.00, 1.00, 1.00];

% ---------- 搜索范围（仅用于误差面绘图）----------
lb = [0.88, 0.88, 0.88, 0.88];
ub = [1.12, 1.12, 1.12, 1.12];

% ---------- 有限差分相对扰动 ----------
pert_rel = 1e-4;   % 中心差分步长 = max(|theta_j|*pert_rel, 1e-8)

% ---------- 固定参数 theta_f ----------
theta_f.pi_k = 25.0;    % 压气机总压比
theta_f.T4   = 1600;    % 涡轮前总温 [K]
theta_f.T1   = 288.15;  % 进口总温   [K]
theta_f.P1   = 101325;  % 进口总压   [Pa]
theta_f.Hu   = 42.9e6;  % 燃油热值   [J/kg]

% ---------- 工况 cond ----------
cond.Ma  = 0.0;    % 飞行马赫数
cond.Alt = 0.0;    % 飞行高度 [m]

% ---------- 观测数据与测量不确定度 ----------
data.R_obs   = 1.000;   % 比推力观测值（归一化）
data.C_obs   = 1.000;   % 比油耗观测值（归一化）
data.sigma_R = 0.02;    % 比推力测量标准差
data.sigma_C = 0.02;    % 比油耗测量标准差

%% ====================================================================
%  主流程
%% ====================================================================

sep = repmat('=', 1, 60);
fprintf('\n%s\n  发动机修正参数可辨识性分析\n%s\n', sep, sep);
fprintf('  分析参数: %s\n', strjoin(param_labels, '  '));
fprintf('  参考点  : [%s]\n\n', num2str(theta_ref, '%.4f  '));

%% ---- 步骤 1：雅可比矩阵 & 归一化灵敏度 -------------------------
fprintf('[1/5] 计算有限差分雅可比矩阵 ...\n');

[J, y0] = calc_jacobian(theta_ref, theta_f, cond, pert_rel);

fprintf('  参考点输出 :  R_ud = %.6f    C_ud = %.6f\n', y0(1), y0(2));

% --- 归一化灵敏度 S_ij = (theta_j / y_i) * (dy_i/dtheta_j) ---
S = zeros(2, 4);
for j = 1:4
    for i = 1:2
        if abs(y0(i)) > 1e-30
            S(i,j) = J(i,j) * theta_ref(j) / y0(i);
        end
    end
end

fprintf('\n  原始雅可比矩阵 J（2×4）:\n');
print_matrix(J, {'R_ud';'C_ud'}, param_labels);

fprintf('\n  归一化灵敏度矩阵 S（量纲一）:\n');
print_matrix(S, {'R_ud';'C_ud'}, param_labels);

%% ---- 步骤 2：Fisher 信息矩阵 -------------------------------------
fprintf('\n[2/5] 构造 Fisher 信息矩阵 ...\n');

% 测量方差矩阵
Sigma     = diag([data.sigma_R^2, data.sigma_C^2]);
Sigma_inv = diag([1/data.sigma_R^2, 1/data.sigma_C^2]);

F = J' * Sigma_inv * J;   % 4×4 Fisher 信息矩阵

% --- 特征值分解 ---
[V_eig, D_eig] = eig(F);
ev = real(diag(D_eig));
[ev_sort, ev_idx] = sort(ev, 'descend');
V_sort = V_eig(:, ev_idx);

% --- 条件数（最大/最小正特征值）---
ev_pos  = ev_sort(ev_sort > 0);
cond_F  = max(ev_sort) / max(min(ev_pos), eps);

% --- 数值秩（阈值：最大特征值 × 1e-10 × n）---
tol_rank = max(ev_sort) * 1e-10 * numel(theta_ref);
num_rank = sum(ev_sort > tol_rank);

fprintf('  特征值（降序）: ');
fprintf('%.4e  ', ev_sort);
fprintf('\n');
fprintf('  条件数        : %.4e\n', cond_F);
fprintf('  数值秩        : %d / %d\n', num_rank, numel(theta_ref));

if cond_F > 1e8
    fprintf('  ★ 警告：条件数极大，系统极度病态！\n');
elseif cond_F > 1e4
    fprintf('  ★ 提示：条件数较大，存在一定病态。\n');
else
    fprintf('  ★ 良好：条件数在可接受范围。\n');
end

% --- 最小特征向量（最不可辨识方向）---
fprintf('  最小特征值对应特征向量（参数耦合方向）:\n   ');
fprintf(' %s=%.4f ', param_labels{1}, V_sort(1,end));
fprintf(' %s=%.4f ', param_labels{2}, V_sort(2,end));
fprintf(' %s=%.4f ', param_labels{3}, V_sort(3,end));
fprintf(' %s=%.4f\n', param_labels{4}, V_sort(4,end));

%% ---- 步骤 3：协方差矩阵 & 相关系数热图 --------------------------
fprintf('\n[3/5] 估计参数协方差矩阵 ...\n');

% 使用伪逆保证数值鲁棒性
if num_rank < numel(theta_ref)
    fprintf('  提示：Fisher 矩阵不满秩，使用伪逆。\n');
    Cov = pinv(F);
else
    try
        Cov = inv(F);
        if any(diag(Cov) < 0)
            fprintf('  提示：协方差矩阵含负对角元，切换伪逆。\n');
            Cov = pinv(F);
        end
    catch
        fprintf('  提示：矩阵求逆失败，切换伪逆。\n');
        Cov = pinv(F);
    end
end

% --- 相关系数矩阵 ---
std_vec = sqrt(max(diag(Cov), 0));   % 参数标准差
Corr    = zeros(4, 4);
for i = 1:4
    for j = 1:4
        denom = std_vec(i) * std_vec(j);
        if denom > eps
            Corr(i,j) = Cov(i,j) / denom;
        else
            Corr(i,j) = double(i == j);
        end
    end
end
Corr = max(-1, min(1, Corr));   % 数值裁剪

fprintf('  参数标准差估计：\n');
for i = 1:4
    fprintf('    %-8s  sigma = %.6f  （相对 %.2f%%）\n', ...
        param_labels{i}, std_vec(i), std_vec(i)/theta_ref(i)*100);
end

fprintf('\n  相关系数矩阵：\n');
print_matrix(Corr, param_labels, param_labels);

% --- 绘制相关系数热图 ---
fig1 = figure('Name', '参数相关系数热图', 'NumberTitle', 'off', ...
    'Position', [80, 80, 560, 480]);
plot_heatmap(Corr, param_names, '参数相关系数矩阵热图');

%% ---- 步骤 4：两两参数二维误差面 contourf -------------------------
fprintf('\n[4/5] 绘制两两参数误差面（共 6 幅）...\n');

pairs   = nchoosek(1:4, 2);   % C(4,2)=6 组
n_pairs = size(pairs, 1);
n_grid  = 45;                  % 网格分辨率（可调）

fig2 = figure('Name', '两两参数误差面', 'NumberTitle', 'off', ...
    'Position', [120, 120, 1280, 800]);

for k = 1:n_pairs
    pi = pairs(k, 1);
    pj = pairs(k, 2);

    % 绘图范围：参考点 ±10%，同时不超出 [lb, ub]
    r_i = linspace(max(lb(pi), theta_ref(pi)*0.90), ...
                   min(ub(pi), theta_ref(pi)*1.10), n_grid);
    r_j = linspace(max(lb(pj), theta_ref(pj)*0.90), ...
                   min(ub(pj), theta_ref(pj)*1.10), n_grid);
    [Gi, Gj] = meshgrid(r_i, r_j);

    Phi = NaN(n_grid, n_grid);
    theta_tmp = theta_ref;

    for mi = 1:n_grid
        for mj = 1:n_grid
            theta_tmp(pi) = Gi(mi, mj);
            theta_tmp(pj) = Gj(mi, mj);
            yp = safe_forward(theta_tmp, theta_f, cond);
            if all(isfinite(yp))
                Phi(mi,mj) = ((data.R_obs - yp(1)) / data.sigma_R)^2 ...
                           + ((data.C_obs - yp(2)) / data.sigma_C)^2;
            end
        end
    end

    ax = subplot(2, 3, k);

    % 容错：全 NaN 时跳过
    if all(isnan(Phi(:)))
        title(ax, sprintf('数据异常：%s vs %s', ...
            param_labels{pi}, param_labels{pj}));
        continue;
    end

    % 去除 NaN 后确定等值线范围
    phi_min = min(Phi(:), [], 'omitnan');
    phi_max = max(Phi(:), [], 'omitnan');
    if phi_max <= phi_min
        phi_max = phi_min + 1;
    end
    levels = linspace(phi_min, min(phi_max, phi_min + 50), 25);

    contourf(ax, Gi, Gj, Phi, levels, 'LineStyle', 'none');
    colormap(ax, hot_r_cmap());
    cb = colorbar(ax);
    cb.Label.String = '\Phi（加权残差平方和）';
    hold(ax, 'on');

    % 标注参考点
    plot(ax, theta_ref(pi), theta_ref(pj), 'b+', ...
        'MarkerSize', 14, 'LineWidth', 2.5);

    % 标注最小值位置
    [~, idx_min] = min(Phi(:));
    [rm, cm] = ind2sub(size(Phi), idx_min);
    plot(ax, Gi(rm,cm), Gj(rm,cm), 'g^', ...
        'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'g');

    hold(ax, 'off');

    xlabel(ax, param_names{pi}, 'Interpreter', 'tex', 'FontSize', 11);
    ylabel(ax, param_names{pj}, 'Interpreter', 'tex', 'FontSize', 11);
    title(ax, sprintf('误差面：%s  vs  %s', ...
        param_labels{pi}, param_labels{pj}), ...
        'FontSize', 10, 'FontWeight', 'bold');

    fprintf('    绘制 %s vs %s 完成。\n', param_labels{pi}, param_labels{pj});
end

% 添加图例说明
sgtitle(fig2, ...
    '两两参数归一化误差面  （蓝 + = 参考点，绿 △ = 误差最小点）', ...
    'FontSize', 13, 'FontWeight', 'bold');

%% ---- 步骤 5：自动文字结论 ----------------------------------------
fprintf('\n[5/5] 自动可辨识性结论\n');
fprintf('%s\n', sep);

% --- 综合灵敏度范数（列 2-范数）---
sens_norm = vecnorm(S, 2, 1);   % 1×4
[~, s_idx] = sort(sens_norm, 'descend');

fprintf('\n  ■ 灵敏度排名（由高到低）：\n');
for r = 1:4
    idx = s_idx(r);
    if sens_norm(idx) >= 0.10
        tag = '强可辨识 ✓';
    elseif sens_norm(idx) >= 0.01
        tag = '可辨识';
    else
        tag = '弱/不可辨识 ✗';
    end
    fprintf('    第 %d：%-8s  ||S_j|| = %.4f  → %s\n', ...
        r, param_labels{idx}, sens_norm(idx), tag);
end

% --- 耦合分析 ---
fprintf('\n  ■ 参数耦合分析（|ρ| 阈值：强耦合 > 0.90，中等 > 0.70）：\n');
has_strong = false;
has_medium = false;
for i = 1:4
    for j = i+1:4
        rho = abs(Corr(i,j));
        if rho > 0.90
            fprintf('    [强耦合]   %-8s ↔ %-8s  ρ = %+.4f\n', ...
                param_labels{i}, param_labels{j}, Corr(i,j));
            has_strong = true;
        elseif rho > 0.70
            fprintf('    [中等耦合] %-8s ↔ %-8s  ρ = %+.4f\n', ...
                param_labels{i}, param_labels{j}, Corr(i,j));
            has_medium = true;
        end
    end
end
if ~has_strong && ~has_medium
    fprintf('    未检测到明显耦合（所有 |ρ| ≤ 0.70）。\n');
end

% --- 综合建议 ---
fprintf('\n  ■ 综合辨识建议：\n');

% 弱灵敏度 → 建议固定
fixed_suggested = {};
for i = 1:4
    if sens_norm(i) < 0.01
        fprintf('    >> %-8s 灵敏度极低（||S||=%.4f），建议固定为参考值，不参与辨识。\n', ...
            param_labels{i}, sens_norm(i));
        fixed_suggested{end+1} = param_labels{i}; %#ok<AGROW>
    end
end

% 强耦合对 → 建议固定其一
for i = 1:4
    for j = i+1:4
        if abs(Corr(i,j)) > 0.90
            fprintf(['    >> %-8s 与 %-8s 强耦合（ρ=%.3f），\n' ...
                     '       两者同时辨识易导致解不唯一，建议固定其中之一。\n'], ...
                param_labels{i}, param_labels{j}, Corr(i,j));
        end
    end
end

% 条件数总评
fprintf('    >> Fisher 矩阵条件数 = %.3e，数值秩 = %d/%d。\n', ...
    cond_F, num_rank, numel(theta_ref));
if cond_F > 1e8
    fprintf('       系统极度病态，强烈建议将辨识参数减至 %d 个。\n', num_rank);
elseif cond_F > 1e4
    fprintf('       系统存在一定病态，辨识结果需配合正则化或贝叶斯先验。\n');
else
    fprintf('       系统辨识条件良好，4 个参数可同时辨识。\n');
end

fprintf('\n%s\n  分析完成\n%s\n\n', sep, sep);

end   % ← 主函数结束

%% ====================================================================
%%  局部函数
%% ====================================================================

% --------------------------------------------------------------------
%  calc_jacobian : 中心差分法计算 2×4 雅可比矩阵
% --------------------------------------------------------------------
function [J, y0] = calc_jacobian(theta_ref, theta_f, cond, pert_rel)
n  = numel(theta_ref);
y0 = safe_forward(theta_ref, theta_f, cond);   % 参考点输出
J  = zeros(2, n);
for j = 1:n
    h  = max(abs(theta_ref(j)) * pert_rel, 1e-8);
    tp = theta_ref;  tp(j) = theta_ref(j) + h;
    tm = theta_ref;  tm(j) = theta_ref(j) - h;
    yp = safe_forward(tp, theta_f, cond);
    ym = safe_forward(tm, theta_f, cond);
    J(:, j) = (yp - ym) / (2 * h);
end
end

% --------------------------------------------------------------------
%  safe_forward : 安全调用前向模型，捕获异常返回 NaN
% --------------------------------------------------------------------
function y = safe_forward(theta, theta_f, cond)
try
    [yp, ~] = engine_forward(theta, theta_f, cond);
    y = yp(:);   % 强制列向量
    if numel(y) < 2 || any(~isfinite(y))
        error('输出异常');
    end
catch ME
    warning('safe_forward:error', '前向模型调用失败：%s', ME.message);
    y = [NaN; NaN];
end
end

% --------------------------------------------------------------------
%  print_matrix : 格式化打印矩阵（附行列标题）
% --------------------------------------------------------------------
function print_matrix(M, row_names, col_names)
[nr, nc] = size(M);
fprintf('    %-12s', '');
for j = 1:nc
    fprintf('%-13s', col_names{j});
end
fprintf('\n');
for i = 1:nr
    fprintf('    %-12s', row_names{i});
    for j = 1:nc
        fprintf('%-13.6f', M(i,j));
    end
    fprintf('\n');
end
end

% --------------------------------------------------------------------
%  plot_heatmap : 绘制相关系数热图（纯 MATLAB，不依赖工具箱）
% --------------------------------------------------------------------
function plot_heatmap(Corr, names, ttl)
n = size(Corr, 1);
imagesc(Corr);
colormap(redblue_cmap(128));
caxis([-1, 1]);
cb = colorbar;
cb.Label.String = '相关系数 ρ';
cb.FontSize = 10;

for i = 1:n
    for j = 1:n
        v = Corr(i,j);
        tc = [1 1 1];
        if abs(v) < 0.6; tc = [0 0 0]; end
        text(j, i, sprintf('%.3f', v), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment',   'middle', ...
            'Color', tc, 'FontSize', 11, 'FontWeight', 'bold');
    end
end

set(gca, 'XTick', 1:n, 'XTickLabel', names, ...
         'YTick', 1:n, 'YTickLabel', names, ...
         'TickLabelInterpreter', 'tex', 'FontSize', 11);
axis square;
title(ttl, 'FontSize', 13, 'FontWeight', 'bold');
end

% --------------------------------------------------------------------
%  redblue_cmap : 蓝-白-红色图（无工具箱）
% --------------------------------------------------------------------
function cmap = redblue_cmap(n)
if nargin < 1; n = 64; end
h = floor(n/2);
r = [linspace(0.18, 1.0, h),  linspace(1.0, 0.70, n-h)]';
g = [linspace(0.18, 1.0, h),  linspace(1.0, 0.08, n-h)]';
b = [linspace(0.70, 1.0, h),  linspace(1.0, 0.12, n-h)]';
cmap = [r, g, b];
cmap = max(0, min(1, cmap));
end

% --------------------------------------------------------------------
%  hot_r_cmap : 反转 hot 色图（深色=高误差，浅色=低误差）
% --------------------------------------------------------------------
function cmap = hot_r_cmap()
n   = 128;
raw = hot(n);
cmap = raw(end:-1:1, :);
end

%% ====================================================================
%%  占位前向模型 —— 请替换为真实 engine_forward（保留接口不变）
%%  接口 : [yp, aux] = engine_forward(theta, theta_f, cond)
%%    theta   (4×1 或 1×4) : [eta_k, eta_t, eta_m, eta_T]
%%    theta_f (struct)      : 固定热力学参数
%%    cond    (struct)      : 飞行工况
%%    yp(1)                 : 比推力 R_ud（归一化）
%%    yp(2)                 : 比油耗 C_ud（归一化）
%%    aux     (struct)      : 辅助中间量
%% ====================================================================
function [yp, aux] = engine_forward(theta, theta_f, cond) %#ok<INUSD>
% ── 占位实现：简化涡扇热力学循环 ────────────────────────────────────
% 当您替换为真实模型时，只需删除或注释本函数整体，
% 并确保真实 engine_forward.m 在 MATLAB 路径中即可。

theta   = theta(:)';          % 强制行向量
eta_k   = theta(1);           % 压气机绝热效率修正系数
eta_t   = theta(2);           % 涡轮绝热效率修正系数
eta_m   = theta(3);           % 机械效率修正系数
eta_T   = theta(4);           % 涡轮前温度修正系数（T4 乘子）

% 热力学常数
gamma = 1.4;
cp    = 1005;        % [J/(kg·K)]

% 从 theta_f 读取参数（带默认值保护）
pi_k  = get_field(theta_f, 'pi_k', 25.0);
T4_nom= get_field(theta_f, 'T4',   1600);
T1    = get_field(theta_f, 'T1',   288.15);
Hu    = get_field(theta_f, 'Hu',   42.9e6);

% 修正后涡轮前温度
T4 = eta_T * T4_nom;

% 压气机出口温度（多方过程 + 效率修正）
eta_c_eff = 0.86 * eta_k;                           % 有效效率
tau_c     = pi_k^((gamma-1)/gamma);                 % 等熵温比
T2        = T1 * (1 + (tau_c - 1) / eta_c_eff);    % 压气机出口温度

% 燃烧室出口温度即 T4（简化：不计燃烧室压损）
% 涡轮做功 = 压气机耗功 / 机械效率
W_c   = cp * (T2 - T1);                             % 压气机比功 [J/kg]
W_t   = W_c / (eta_m * eta_m);                      % 涡轮需提供的比功

% 涡轮出口温度（含效率修正）
eta_t_eff = 0.89 * eta_t;
T5        = T4 - W_t / (cp * eta_t_eff);
T5        = max(T5, T1 + 50);                       % 物理下限保护

% 尾喷管速度（完全膨胀假设）
V9   = sqrt(max(2 * cp * (T5 - T1), 0));
V9_ref = sqrt(2 * cp * (1600 * 0.7 - T1));         % 参考速度归一化用

% 归一化比推力
R_ud = V9 / V9_ref;

% 油气比（能量守恒）
f    = max(cp * (T4 - T2) / (Hu * 0.98), 1e-6);

% 归一化比油耗
f_ref = cp * (1600 - T1 * (1 + (tau_c-1)/0.86)) / (42.9e6 * 0.98);
C_ud  = (f / max(R_ud, 1e-6)) / (f_ref / 1.0);

% 施加修正参数对输出的灵敏度（使四参数灵敏度可区分）
% 注：此处系数仅用于占位演示；真实模型无需此段
R_ud = R_ud * (1 + 0.10*(eta_k-1) + 0.06*(eta_t-1) ...
                 + 0.04*(eta_m-1) + 0.03*(eta_T-1));
C_ud = C_ud * (1 - 0.08*(eta_k-1) - 0.07*(eta_t-1) ...
                 - 0.05*(eta_m-1) - 0.04*(eta_T-1));

yp  = [R_ud; C_ud];
aux = struct('T2', T2, 'T4', T4, 'T5', T5, 'f', f, 'V9', V9);
end

% --------------------------------------------------------------------
%  get_field : 安全读取结构体字段，字段不存在时返回默认值
% --------------------------------------------------------------------
function val = get_field(s, fname, default)
if isfield(s, fname)
    val = s.(fname);
else
    val = default;
end
end

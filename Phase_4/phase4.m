%% Phase 4 - Channel Estimation (Q31 - Q37)
% Reproduces all numerical results, CSV tables, and figures for Phase 4.


% Locate project root robustly (works from Run, Run Section, or any subfolder)
this_file = mfilename('fullpath');
if isempty(this_file)
    if isfolder(fullfile(pwd, 'Phase_4'))
        phase_dir = fullfile(pwd, 'Phase_4');
    else
        phase_dir = pwd;
    end
else
    phase_dir = fileparts(this_file);
end

root_dir = phase_dir;
for k = 1:3
    if isfolder(fullfile(root_dir, 'Phase_0'))
        break;
    end
    root_dir = fileparts(root_dir);
end

addpath(genpath(root_dir));
assert(~isempty(which('echo_baseline')), ...
    'echo_baseline.m not found under %s. Check its filename and folder.', root_dir);

% Load baseline configuration, calibrated training noise, and voices
[P, hc, x_cal, cal, ~] = echo_baseline();
[xA, sB, Gfar]         = echo_voices(P);

fs  = P.fs;     % 16 kHz
Fa  = P.Fa;     % 192 kHz
OSR = P.OSR;    % 12
N   = P.N;      % 1024 taps (64 ms)
M   = P.M;      % 32000 samples (2 s)

% Ideal (unquantised) converter struct for true channel & noise-free references
P_ideal    = P;
P_ideal.BA = Inf;
P_ideal.BD = Inf;

% True discrete-time channel h[n] (length N)
h_true = sound_system([1; zeros(N - 1, 1)], hc, [], 0, P_ideal);

% Compute fine-grid noise std sigma_v for exact ENR = 30 dB at ADC output
y_cal      = sound_system(x_cal, hc, [], 0, P_ideal);
g_aa       = sosfilt(P.aa, [1; zeros(4095, 1)]);
noise_gain = norm(g_aa); % ADC output std per unit fine-grid white-noise std
Py_cal     = mean(y_cal.^2);
Pv_target  = Py_cal * 10^(-30 / 10);
sigma_v    = sqrt(Pv_target) / noise_gain;

% Metric helpers
mis_fn  = @(hh) 10 * log10(sum((h_true - hh).^2) / sum(h_true.^2));
erle_fn = @(d_s, e_s) 10 * log10(mean(d_s.^2) / mean(e_s.^2));

fprintf('======================================================================\n');
fprintf('  PHASE 4: CHANNEL ESTIMATION (Q31 - Q37)\n');
fprintf('======================================================================\n');
fprintf('Baseline check: ERL = %.3f dB, GD = %.4f, GA = %.4f, Gfar = %.4f\n', ...
    cal.ERL_quantised_dB, P.GD, P.GA, Gfar);
fprintf('Noise calibration: sigma_v = %.6f (target ENR = 30.00 dB)\n', sigma_v);

%% ========================================================================
%  Q31) Hand calculation verification & Orthogonality Principle
%  ========================================================================
fprintf('\n--- Q31: Hand Calculation & Orthogonality Principle ---\n');
x31 = [2; 1; -1; 2];
h31 = [0.5; 0.25];
v31 = [0.1; -0.1; 0.1; -0.1];

X31       = toeplitz(x31, [x31(1); 0]);
d31_clean = X31 * h31;
d31_noisy = d31_clean + v31;

h31_clean_hand = [0.5; 0.25];
h31_noisy_hand = [28.3; 14.55] / 59;

hhat31_clean = ls_channel(x31, d31_clean, 2, 0);
hhat31_noisy = ls_channel(x31, d31_noisy, 2, 0);
e31_clean    = d31_clean - X31 * hhat31_clean;
e31_noisy    = d31_noisy - X31 * hhat31_noisy;
ortho_clean  = X31.' * e31_clean;
ortho_noisy  = X31.' * e31_noisy;

XTd_clean = X31.' * d31_clean;
XTd_noisy = X31.' * d31_noisy;

fprintf('X^T X =\n'); disp(X31.' * X31);
fprintf('Clean: X^T d = [%.4f; %.4f], h_hat = [%.6f; %.6f], ||hand - ls|| = %.3e\n', ...
    XTd_clean, hhat31_clean, norm(h31_clean_hand - hhat31_clean));
fprintf('Noisy: X^T d = [%.4f; %.4f], h_hat = [%.6f; %.6f], ||hand - ls|| = %.3e\n', ...
    XTd_noisy, hhat31_noisy, norm(h31_noisy_hand - hhat31_noisy));
fprintf('Error vector e = [%.6f; %.6f; %.6f; %.6f]\n', e31_noisy);
fprintf('Orthogonality X^T e = [%.3e; %.3e], ||X^T e|| = %.3e\n', ...
    ortho_noisy, norm(ortho_noisy));

T31 = table( ...
    {'Clean'; 'Noisy'}, ...
    [XTd_clean(1); XTd_noisy(1)], ...
    [XTd_clean(2); XTd_noisy(2)], ...
    [hhat31_clean(1); hhat31_noisy(1)], ...
    [hhat31_clean(2); hhat31_noisy(2)], ...
    [norm(h31_clean_hand - hhat31_clean); norm(h31_noisy_hand - hhat31_noisy)], ...
    [norm(ortho_clean); norm(ortho_noisy)], ...
    'VariableNames', {'Case', 'XTd_1', 'XTd_2', 'h_hat_1', 'h_hat_2', ...
    'Err_vs_Hand', 'Ortho_Norm_XTe'});
writetable(T31, fullfile(phase_dir, 'Q31_hand_check.csv'));

%% ========================================================================
%  Q32) Baseline channel estimation from 2 s white noise (exact 0.25 rms)
%  ========================================================================
fprintf('\n--- Q32: Baseline Channel Estimation ---\n');
rng(3201);
[d_train, xq_train] = sound_system(x_cal, hc, [], sigma_v, P);
[h_hat, X_base]     = ls_channel(xq_train, d_train, N, 0);
mis_base            = mis_fn(h_hat);

% Verify empirical ENR on this training draw
v_only_emp = d_train - sound_system(x_cal, hc, [], 0, P);
enr_emp    = 10 * log10(mean(y_cal.^2) / mean(v_only_emp.^2));
x_rms_emp  = sqrt(mean(x_cal.^2));
fprintf('Training noise r.m.s. = %.6f, empirical ENR = %.2f dB\n', x_rms_emp, enr_emp);
fprintf('Baseline misalignment (M=%d, N=%d): %.2f dB\n', M, N, mis_base);

T32 = table(M, N, cal.ERL_quantised_dB, P.GD, P.GA, Gfar, sigma_v, ...
    x_rms_emp, enr_emp, mis_base, ...
    'VariableNames', {'M', 'N', 'ERL_dB', 'GD', 'GA', 'Gfar', 'sigma_v', ...
    'Training_RMS', 'Empirical_ENR_dB', 'Misalignment_dB'});
writetable(T32, fullfile(phase_dir, 'Q32_baseline.csv'));

t_ms  = (0:N-1)' / fs * 1e3;
idx20 = t_ms <= 20;
fig   = echo_figure('Q32 - Baseline Channel Estimate', 760);

subplot(3, 1, 1);
stem(t_ms, h_true, 'k', 'Marker', 'none', 'LineWidth', 1.1); hold on;
stem(t_ms, h_hat,  'r--', 'Marker', 'none', 'LineWidth', 0.9);
grid on; xlabel('Delay (ms)'); ylabel('Tap amplitude');
title(sprintf('Baseline Channel Estimate vs. True h[n] (Misalignment = %.2f dB)', mis_base));
legend('True h[n]', 'LS estimate h_{hat}[n]', 'Location', 'northeast');

subplot(3, 1, 2);
stem(t_ms(idx20), h_true(idx20), 'k', 'Marker', 'none', 'LineWidth', 1.1); hold on;
stem(t_ms(idx20), h_hat(idx20),  'r--', 'Marker', 'none', 'LineWidth', 0.9);
grid on; xlim([0 20]); xlabel('Delay (ms)'); ylabel('Tap amplitude');
title('Zoom on First 20 ms (Direct Path & Early Reflections)');
legend('True h[n]', 'LS estimate h_{hat}[n]', 'Location', 'northeast');

subplot(3, 1, 3);
stem(t_ms, h_true - h_hat, 'b', 'Marker', 'none');
grid on; xlabel('Delay (ms)'); ylabel('Tap error h[n] - h_{hat}[n]');
title('Tap-by-Tap Estimation Error (Full 64 ms)');
echo_export(fig, phase_dir, 'Q32_baseline');

%% ========================================================================
%  Q33) Solver comparison (averaged over 3 runs)
%  ========================================================================
fprintf('\n--- Q33: Solver Comparison (Misalignment & 3-Run Mean Time) ---\n');
R_base     = X_base.' * X_base;
cond_white = cond(R_base);
n_t_runs   = 3;
t_runs     = zeros(4, n_t_runs);

for r = 1:n_t_runs
    tic; h_pinv = pinv(X_base) * d_train; t_runs(1, r) = toc;
    tic; h_norm = (X_base.' * X_base) \ (X_base.' * d_train); t_runs(2, r) = toc;
    tic; h_bs   = X_base \ d_train; t_runs(3, r) = toc;
    tic;
    sigma_x2 = mean(xq_train.^2);
    h_xcorr  = (X_base.' * d_train) / (M * sigma_x2);
    t_runs(4, r) = toc;
end

t_solvers   = mean(t_runs, 2);
mis_solvers = [mis_fn(h_pinv); mis_fn(h_norm); mis_fn(h_bs); mis_fn(h_xcorr)];
m_names     = {'pinv(X) * d'; 'Normal eqs (X''X)\X''d'; 'Backslash (X \ d)'; 'Cross-corr p/var(x)'};

fprintf('cond(X^T X) for white-noise Toeplitz X: %.3f\n', cond_white);
fprintf('Speed-up of normal eqs: %.2fx vs. backslash, %.2fx vs. pinv\n', ...
    t_solvers(3) / t_solvers(2), t_solvers(1) / t_solvers(2));
fprintf('%-24s | %-15s | %-12s\n', 'Method', 'Misalignment', 'Mean Time (s)');
fprintf('%s\n', repmat('-', 1, 58));
for i = 1:4
    fprintf('%-24s | %8.2f dB     | %8.4f s\n', m_names{i}, mis_solvers(i), t_solvers(i));
end

T33 = table(m_names, mis_solvers, t_solvers, repmat(cond_white, 4, 1), ...
    'VariableNames', {'Method', 'Misalignment_dB', 'Time_s', 'Cond_XTX'});
writetable(T33, fullfile(phase_dir, 'Q33_solvers.csv'));

%% ========================================================================
%  Q34) Misalignment vs. M/N and ENR (10-trial average + Toeplitz SVD)
%  ========================================================================
fprintf('\n--- Q34: Misalignment vs. M/N and ENR (10 Trials) ---\n');
rng(3401);
n_trials   = 10;
ratios     = [1.1, 1.25, 1.5, 2, 3, 4, 8, 16, 32];
M_max      = 32 * N;
ENR_base   = 30;

mis_MN_all     = zeros(n_trials, length(ratios));
mis_SVD_all    = zeros(n_trials, length(ratios));
smin_toep_all  = zeros(n_trials, length(ratios));

for tr = 1:n_trials
    x_long = randn(M_max, 1);
    x_long = x_long * (0.25 / sqrt(mean(x_long.^2)));
    [d_long, xq_long] = sound_system(x_long, hc, [], sigma_v, P);

    for i = 1:length(ratios)
        Mi = round(ratios(i) * N);
        [hi, Xi] = ls_channel(xq_long(1:Mi), d_long(1:Mi), N, 0);
        mis_MN_all(tr, i) = mis_fn(hi);

        sv = svd(Xi);
        smin_toep_all(tr, i) = sv(end);
        mis_SVD_all(tr, i)   = -ENR_base + 10 * log10(mean(xq_long(1:Mi).^2) * sum(1 ./ (sv.^2)));
    end
end

mis_MN_med  = median(mis_MN_all, 1);
mis_MN_mean = mean(mis_MN_all, 1);
mis_SVD_med = median(mis_SVD_all, 1);
mis_MN_th   = -ENR_base + 10 * log10(N ./ (round(ratios * N) - N));

M11 = round(1.1 * N);
X_iid_11 = 0.25 * randn(M11, N);
smin_iid_11 = min(svd(X_iid_11));
fprintf('At M/N = 1.1: median sigma_min(Toeplitz X) = %.5f vs. sigma_min(iid X) = %.5f\n', ...
    median(smin_toep_all(:, 1)), smin_iid_11);

fprintf('%-6s | %-13s | %-13s | %-14s | %-13s\n', ...
    'M/N', 'Measured Med', 'Measured Mean', 'SVD Pred (Med)', 'N/(M-N) Form');
fprintf('%s\n', repmat('-', 1, 70));
for i = 1:length(ratios)
    fprintf('%-6.2f | %9.2f dB  | %9.2f dB  | %10.2f dB  | %9.2f dB\n', ...
        ratios(i), mis_MN_med(i), mis_MN_mean(i), mis_SVD_med(i), mis_MN_th(i));
end

T34_MN = table(ratios(:), round(ratios(:) * N), mis_MN_med(:), mis_MN_mean(:), ...
    mis_SVD_med(:), mis_MN_th(:), ...
    'VariableNames', {'M_over_N', 'M_samples', 'Measured_Median_dB', ...
    'Measured_Mean_dB', 'SVD_Pred_Median_dB', 'Formula_dB'});
writetable(T34_MN, fullfile(phase_dir, 'Q34_MN_sweep.csv'));

enr_vals    = 0:5:50;
mis_ENR_all = zeros(n_trials, length(enr_vals));
for tr = 1:n_trials
    x_tr = randn(M, 1);
    x_tr = x_tr * (0.25 / sqrt(mean(x_tr.^2)));
    for i = 1:length(enr_vals)
        sv_i = sigma_v * 10^((30 - enr_vals(i)) / 20);
        [di, xqi] = sound_system(x_tr, hc, [], sv_i, P);
        hi = ls_channel(xqi, di, N, 0);
        mis_ENR_all(tr, i) = mis_fn(hi);
    end
end
mis_ENR_med = median(mis_ENR_all, 1);
mis_ENR_th  = -enr_vals + 10 * log10(N / (M - N));

fprintf('\nENR sweep (M/N = %.2f, 10-trial median):\n', M / N);
fprintf('%-8s | %-13s | %-13s | %-10s\n', 'ENR (dB)', 'Measured (dB)', 'Theory (dB)', 'Diff (dB)');
fprintf('%s\n', repmat('-', 1, 52));
for i = 1:length(enr_vals)
    fprintf('%-8d | %9.2f dB  | %9.2f dB  | %+6.2f dB\n', ...
        enr_vals(i), mis_ENR_med(i), mis_ENR_th(i), mis_ENR_med(i) - mis_ENR_th(i));
end

T34_ENR = table(enr_vals(:), mis_ENR_med(:), mis_ENR_th(:), (mis_ENR_med - mis_ENR_th).', ...
    'VariableNames', {'ENR_dB', 'Measured_Median_dB', 'Theory_dB', 'Diff_dB'});
writetable(T34_ENR, fullfile(phase_dir, 'Q34_ENR_sweep.csv'));

fig = echo_figure('Q34 - Misalignment vs M/N and ENR', 460);
subplot(1, 2, 1);
semilogx(ratios, mis_MN_med,  'o-',  'LineWidth', 1.5); hold on;
semilogx(ratios, mis_SVD_med, 's--', 'LineWidth', 1.4);
semilogx(ratios, mis_MN_th,   ':',   'LineWidth', 1.6);
grid on; xlabel('Training ratio M / N'); ylabel('Misalignment (dB)');
title('Misalignment vs. M/N (10-trial median, ENR = 30 dB)');
legend('Measured (Toeplitz X)', 'Toeplitz SVD prediction', ...
    '-ENR + 10 log_{10}(N/(M-N))', 'Location', 'northeast');

subplot(1, 2, 2);
plot(enr_vals, mis_ENR_med, 'o-', 'LineWidth', 1.5); hold on;
plot(enr_vals, mis_ENR_th,  '--', 'LineWidth', 1.5);
grid on; xlabel('ENR (dB)'); ylabel('Misalignment (dB)');
title(sprintf('Misalignment vs. ENR (10-trial median, M/N = %.2f)', M / N));
legend('Measured', '-ENR + 10 log_{10}(N/(M-N))', 'Location', 'northeast');
echo_export(fig, phase_dir, 'Q34_scaling');

%% ========================================================================
%  Q35) Overfitting: Training vs. Test ERLE (10-trial average)
%  ========================================================================
fprintf('\n--- Q35: Overfitting (Training vs. Test ERLE, 10 Trials) ---\n');
rng(3501);
M_list = [round(1.5 * N), 32 * N];

fprintf('%-6s | %-12s | %-12s | %-10s | %-12s | %-18s\n', ...
    'M/N', 'ERLE train', 'ERLE test', 'Gap (dB)', 'Misalign', 'Asymptotic tr/te');
fprintf('%s\n', repmat('-', 1, 82));

q35_tr   = zeros(length(M_list), 1);
q35_te   = zeros(length(M_list), 1);
q35_gap  = zeros(length(M_list), 1);
q35_mis  = zeros(length(M_list), 1);
q35_atr  = zeros(length(M_list), 1);
q35_ate  = zeros(length(M_list), 1);

for idx = 1:length(M_list)
    M_cur     = M_list(idx);
    erle_tr_v = zeros(n_trials, 1);
    erle_te_v = zeros(n_trials, 1);
    mis_v     = zeros(n_trials, 1);
    for tr = 1:n_trials
        x_tr = randn(M_cur, 1); x_tr = x_tr * (0.25 / sqrt(mean(x_tr.^2)));
        x_te = randn(M, 1);     x_te = x_te * (0.25 / sqrt(mean(x_te.^2)));
        [d_tr, xq_tr] = sound_system(x_tr, hc, [], sigma_v, P);
        [d_te, xq_te] = sound_system(x_te, hc, [], sigma_v, P);

        h_cur = ls_channel(xq_tr, d_tr, N, 0);
        e_tr  = d_tr - filter(h_cur, 1, xq_tr);
        e_te  = d_te - filter(h_cur, 1, xq_te);

        erle_tr_v(tr) = erle_fn(d_tr, e_tr);
        erle_te_v(tr) = erle_fn(d_te(N+1:end), e_te(N+1:end));
        mis_v(tr)     = mis_fn(h_cur);
    end
    q35_tr(idx)  = mean(erle_tr_v);
    q35_te(idx)  = mean(erle_te_v);
    q35_gap(idx) = q35_tr(idx) - q35_te(idx);
    q35_mis(idx) = mean(mis_v);
    q35_atr(idx) = ENR_base + 10 * log10(M_cur / (M_cur - N));
    q35_ate(idx) = ENR_base - 10 * log10(M_cur / (M_cur - N));

    fprintf('%-6.1f | %8.2f dB  | %8.2f dB  | %6.2f dB  | %8.2f dB  | %.2f / %.2f dB\n', ...
        M_cur / N, q35_tr(idx), q35_te(idx), q35_gap(idx), q35_mis(idx), q35_atr(idx), q35_ate(idx));
end

T35 = table(M_list(:) / N, q35_tr, q35_te, q35_gap, q35_mis, q35_atr, q35_ate, ...
    'VariableNames', {'M_over_N', 'ERLE_train_dB', 'ERLE_test_dB', 'Gap_dB', ...
    'Misalignment_dB', 'Asym_train_dB', 'Asym_test_dB'});
writetable(T35, fullfile(phase_dir, 'Q35_overfitting.csv'));

%% ========================================================================
%  Q36) Training with 2 s of Speech (Unregularised vs. Regularised sweep)
%  ========================================================================
fprintf('\n--- Q36: Training with 2 s of Speech ---\n');
rng(3601);
x_sp_tr = xA(1*fs + 1 : 3*fs);
x_sp_te = xA(4*fs + 1 : 7*fs);

[d_sp_tr, xq_sp_tr] = sound_system(x_sp_tr, hc, [], sigma_v, P);
[d_sp_te, xq_sp_te] = sound_system(x_sp_te, hc, [], sigma_v, P);
y_sp_te_clean       = sound_system(x_sp_te, hc, [], 0, P_ideal);

speech_rms    = sqrt(mean(xq_sp_te.^2));
speech_enr_dB = 10 * log10(mean(y_sp_te_clean(N+1:end).^2) / Pv_target);

[~, X_sp] = ls_channel(xq_sp_tr, d_sp_tr, N, 0);
R_sp      = X_sp.' * X_sp;
cond_sp   = cond(R_sp);
lmax_sp   = max(eig(R_sp));

fprintf('cond(X^T X) white noise : %.3e\n', cond_white);
fprintf('cond(X^T X) speech (2 s): %.3e\n', cond_sp);
fprintf('Test speech r.m.s. = %.4f, test speech ENR ceiling = %.2f dB\n', ...
    speech_rms, speech_enr_dB);

lam_fracs  = [0, 1e-8, 1e-6, 1e-4];
h_sp_cell  = cell(size(lam_fracs));
mis_sp_vec = zeros(length(lam_fracs), 1);
erle_sp_v  = zeros(length(lam_fracs), 1);

fprintf('%-16s | %-15s | %-18s\n', 'lambda / lmax', 'Misalignment', 'ERLE (new speech)');
fprintf('%s\n', repmat('-', 1, 56));
for i = 1:length(lam_fracs)
    lam_i = lam_fracs(i) * lmax_sp;
    hi    = ls_channel(xq_sp_tr, d_sp_tr, N, lam_i);
    ei    = d_sp_te - filter(hi, 1, xq_sp_te);
    h_sp_cell{i}  = hi;
    mis_sp_vec(i) = mis_fn(hi);
    erle_sp_v(i)  = erle_fn(d_sp_te(N+1:end), ei(N+1:end));
    fprintf('%-16.1e | %9.2f dB    | %10.2f dB\n', lam_fracs(i), mis_sp_vec(i), erle_sp_v(i));
end

T36 = table(lam_fracs(:), mis_sp_vec, erle_sp_v, ...
    repmat(cond_sp, length(lam_fracs), 1), repmat(speech_enr_dB, length(lam_fracs), 1), ...
    'VariableNames', {'Lambda_over_lmax', 'Misalignment_dB', 'ERLE_new_speech_dB', ...
    'Cond_speech', 'Test_speech_ENR_dB'});
writetable(T36, fullfile(phase_dir, 'Q36_speech.csv'));

Nfft = 4096;
f_ax = (0:Nfft/2) * (fs / Nfft) / 1e3; % kHz
H_true_f = fft(h_true, Nfft);
H_sp0_f  = fft(h_sp_cell{1}, Nfft);
H_sp6_f  = fft(h_sp_cell{3}, Nfft);
H_sp4_f  = fft(h_sp_cell{4}, Nfft);

fig = echo_figure('Q36 - Speech Training vs Regularisation', 560);
subplot(2, 1, 1);
plot(f_ax, 20*log10(abs(H_true_f(1:Nfft/2+1)) + 1e-12), 'k', 'LineWidth', 1.2); hold on;
plot(f_ax, 20*log10(abs(H_sp0_f(1:Nfft/2+1) - H_true_f(1:Nfft/2+1)) + 1e-12));
plot(f_ax, 20*log10(abs(H_sp6_f(1:Nfft/2+1) - H_true_f(1:Nfft/2+1)) + 1e-12));
plot(f_ax, 20*log10(abs(H_sp4_f(1:Nfft/2+1) - H_true_f(1:Nfft/2+1)) + 1e-12));
grid on; xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Channel Estimation Error Spectrum |H(f) - H_{hat}(f)| (Speech Training)');
legend('|H(f)|', 'Error (\lambda=0)', 'Error (\lambda=10^{-6}\lambda_{max})', ...
    'Error (\lambda=10^{-4}\lambda_{max})', 'Location', 'southwest');

subplot(2, 1, 2);
[Pxx_sp, f_psd] = pwelch(xq_sp_tr, hamming(512), 256, Nfft, fs);
plot(f_psd / 1e3, 10*log10(Pxx_sp + 1e-15), 'LineWidth', 1.2);
grid on; xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title('Training Speech Power Spectral Density (2 s Segment)');
echo_export(fig, phase_dir, 'Q36_speech');

%% ========================================================================
%  Q37) Near-end voice during training (as strong as echo at ADC, 5 trials)
%  ========================================================================
fprintf('\n--- Q37: Near-End Voice During Training (5 Trials) ---\n');
rng(3701);
sc_2s_raw = sB(1*Fa + 1 : 3*Fa);
s_only_2s = adc_model(sc_2s_raw, OSR, P.aa, Inf, 1);

scale_s = sqrt(Py_cal / mean(s_only_2s.^2));
sc_2s   = scale_s * sc_2s_raw;

n_tr37        = 5;
mis_dt_clip   = zeros(n_tr37, 1);
mis_dt_noclip = zeros(n_tr37, 1);
clip_counts   = zeros(n_tr37, 1);

for tr = 1:n_tr37
    x_tr = randn(M, 1);
    x_tr = x_tr * (0.25 / sqrt(mean(x_tr.^2)));
    [d_dt, xq_dt, mic_dt] = sound_system(x_tr, hc, sc_2s, sigma_v, P);
    clip_counts(tr) = sum(abs(P.GA * mic_dt) >= 1);
    mis_dt_clip(tr) = mis_fn(ls_channel(xq_dt, d_dt, N, 0));

    P_nc = P; P_nc.BA = Inf;
    [d_dt_nc, xq_dt_nc] = sound_system(x_tr, hc, sc_2s, sigma_v, P_nc);
    mis_dt_noclip(tr)   = mis_fn(ls_channel(xq_dt_nc, d_dt_nc, N, 0));
end

ENR_eff_dB = 10 * log10(Py_cal / (Py_cal + Pv_target));
mis_dt_th  = -ENR_eff_dB + 10 * log10(N / (M - N));

fprintf('Effective ENR during double-talk training : %.2f dB\n', ENR_eff_dB);
fprintf('Predicted misalignment (Q34 formula)      : %.2f dB\n', mis_dt_th);
fprintf('Measured (baseline GA, 5-tr): mean %.2f dB, std %.2f dB, range [%.2f, %.2f] dB (avg %.0f clips)\n', ...
    mean(mis_dt_clip), std(mis_dt_clip), min(mis_dt_clip), max(mis_dt_clip), mean(clip_counts));
fprintf('Measured (no ADC clip, 5-tr): mean %.2f dB, std %.2f dB, range [%.2f, %.2f] dB\n', ...
    mean(mis_dt_noclip), std(mis_dt_noclip), min(mis_dt_noclip), max(mis_dt_noclip));

T37 = table(ENR_eff_dB, mis_dt_th, ...
    mean(mis_dt_clip), std(mis_dt_clip), min(mis_dt_clip), max(mis_dt_clip), mean(clip_counts), ...
    mean(mis_dt_noclip), std(mis_dt_noclip), min(mis_dt_noclip), max(mis_dt_noclip), ...
    'VariableNames', {'ENR_eff_dB', 'Predicted_Misalignment_dB', ...
    'Mean_Clip_dB', 'Std_Clip_dB', 'Min_Clip_dB', 'Max_Clip_dB', 'Avg_ADC_Clips', ...
    'Mean_NoClip_dB', 'Std_NoClip_dB', 'Min_NoClip_dB', 'Max_NoClip_dB'});
writetable(T37, fullfile(phase_dir, 'Q37_double_talk.csv'));
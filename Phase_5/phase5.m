%% Phase 5 - Echo Cancellation (Q38 - Q43)
% Reproduces all numerical results, CSV tables, figures, and WAVs for Phase 5.

% Locate project root robustly (works from Run, Run Section, or any subfolder)
this_file = mfilename('fullpath');
if isempty(this_file)
    if isfolder(fullfile(pwd, 'Phase_5'))
        phase_dir = fullfile(pwd, 'Phase_5');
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

% Load baseline configuration, calibrated noise, and voices
[P, hc_A, x_cal, ~, ~] = echo_baseline();
[xA, sB, ~]            = echo_voices(P);

fs  = P.fs;     % 16 kHz
Fa  = P.Fa;     % 192 kHz
OSR = P.OSR;    % 12
N   = P.N;      % 1024 taps

P_ideal    = P;
P_ideal.BA = Inf;
P_ideal.BD = Inf;

% Compute fine-grid noise std sigma_v for exact ENR = 30 dB on training noise
y_cal      = sound_system(x_cal, hc_A, [], 0, P_ideal);
g_aa       = sosfilt(P.aa, [1; zeros(4095, 1)]);
noise_gain = norm(g_aa);
Py_cal     = mean(y_cal.^2);
Pv_target  = Py_cal * 10^(-30 / 10);
sigma_v    = sqrt(Pv_target) / noise_gain;

% Load room_B.txt (microphone moved) and apply the same physical scaling P.scale
roomB_file = which('room_B.txt');
if isempty(roomB_file)
    roomB_file = fullfile(fileparts(which('echo_baseline')), 'room_B.txt');
end
R_B  = load(roomB_file);
hc_B = P.scale * room_grid(R_B(:, 1), R_B(:, 2), Fa);

h_true_A = sound_system([1; zeros(N - 1, 1)], hc_A, [], 0, P_ideal);
h_true_B = sound_system([1; zeros(N - 1, 1)], hc_B, [], 0, P_ideal);

fprintf('======================================================================\n');
fprintf('  PHASE 5: ECHO CANCELLATION (Q38 - Q43)\n');
fprintf('======================================================================\n');

%% ========================================================================
%  Build the 18 s conversation:
%    0-2 s : training noise 1 (room A)
%    2-7 s : far-end speech only (room A)
%    7-10 s: double talk (room A)
%   10-13 s: double talk (room B, microphone moved)
%   13-15 s: training noise 2 (room B)
%   15-18 s: far-end speech only (room B)
%  ========================================================================
rng(5001);
T_tot = 18;
L_dt  = T_tot * fs;
L_ct  = T_tot * Fa;

b2_wn = randn(2 * fs, 1);
b2_wn = b2_wn * (0.25 / sqrt(mean(b2_wn.^2)));

x_conv = zeros(L_dt, 1);
x_conv(1         : 2*fs)  = x_cal;                        % 0-2 s: burst 1
x_conv(2*fs + 1  : 7*fs)  = xA(1         : 5*fs);         % 2-7 s: far-end
x_conv(7*fs + 1  : 10*fs) = xA(5*fs + 1  : 8*fs);         % 7-10 s: DT (A)
x_conv(10*fs + 1 : 13*fs) = xA(8*fs + 1  : 11*fs);        % 10-13 s: DT (B)
x_conv(13*fs + 1 : 15*fs) = b2_wn;                        % 13-15 s: burst 2
x_conv(15*fs + 1 : 18*fs) = xA(11*fs + 1 : 14*fs);        % 15-18 s: far-end

sc_conv = zeros(L_ct, 1);
sc_conv(7*Fa + 1 : 13*Fa) = sB(1 : 6*Fa);                 % 7-13 s: near-end

% Pass x_conv through near-end DAC
[xc_conv, ~, xq_conv] = dac_model(x_conv, OSR, P.rec, P.BD, P.GD);

% Time-varying room: room A for [0, 10 s), room B for [10, 18 s]
yc_A    = conv(xc_conv, hc_A);
yc_B    = conv(xc_conv, hc_B);
idx_sw  = 10 * Fa;
yc_conv = [yc_A(1:idx_sw); yc_B(idx_sw + 1 : L_ct)];

vc_conv = sigma_v * randn(L_ct, 1);
mc_conv = yc_conv + sc_conv + vc_conv;

% ADC output d[n], plus noiseless pure echo y[n], near-end s[n], and noise v[n]
d_conv = adc_model(mc_conv, OSR, P.aa, P.BA, P.GA);
y_conv = adc_model(yc_conv, OSR, P.aa, Inf,  1);
s_conv = adc_model(sc_conv, OSR, P.aa, Inf,  1);
v_conv = adc_model(vc_conv, OSR, P.aa, Inf,  1);

% Estimate h_hat from first burst ONLY (0-2 s)
h_hat_1 = ls_channel(xq_conv(1:2*fs), d_conv(1:2*fs), N, 0);
yhat_1  = filter(h_hat_1, 1, xq_conv);
e_conv  = d_conv - yhat_1;

% Export WAV deliverables with ONE common scale factor (loudest peak = 0.3)
common_peak = max([max(abs(xq_conv)), max(abs(d_conv)), max(abs(e_conv))]);
wav_scale   = 0.3 / common_peak;
audiowrite(fullfile(phase_dir, 'Q38_far_end.wav'),       wav_scale * xq_conv, fs);
audiowrite(fullfile(phase_dir, 'Q38_microphone.wav'),    wav_scale * d_conv,  fs);
audiowrite(fullfile(phase_dir, 'Q38_canceller_out.wav'), wav_scale * e_conv,  fs);

%% ========================================================================
%  Q38) Plot x, d, e and report ERLE & A_echo for every segment
%  ========================================================================
fprintf('\n--- Q38: 18 s Conversation Performance (First Burst Estimate) ---\n');
segs = {
    '0-2 s   Training 1 (A)',    0,  2, 'Single talk';
    '2-7 s   Far-end (A)',       2,  7, 'Single talk';
    '7-10 s  Double talk (A)',   7, 10, 'Double talk (not true ERLE)';
    '10-13 s Double talk (B)',  10, 13, 'Double talk (not true ERLE)';
    '13-15 s Training 2 (B)',   13, 15, 'Single talk';
    '15-18 s Far-end (B)',      15, 18, 'Single talk'
};

guard   = N; % Skip 64 ms transient after each segment boundary
n_segs  = size(segs, 1);
erle_v  = zeros(n_segs, 1);
aecho_v = zeros(n_segs, 1);
enr_v   = zeros(n_segs, 1);

fprintf('%-25s | %-11s | %-11s | %-11s | %s\n', ...
    'Segment', 'ERLE (dB)', 'A_echo (dB)', 'ENR (dB)', 'Note');
fprintf('%s\n', repmat('-', 1, 90));
for k = 1:n_segs
    i1 = segs{k, 2} * fs + 1 + guard;
    i2 = segs{k, 3} * fs;
    erle_v(k)  = 10 * log10(mean(d_conv(i1:i2).^2) / mean(e_conv(i1:i2).^2));
    aecho_v(k) = 10 * log10(mean(y_conv(i1:i2).^2) / mean((y_conv(i1:i2) - yhat_1(i1:i2)).^2));
    enr_v(k)   = 10 * log10(mean(y_conv(i1:i2).^2) / mean(v_conv(i1:i2).^2));
    fprintf('%-25s | %8.2f dB | %8.2f dB | %8.2f dB | %s\n', ...
        segs{k, 1}, erle_v(k), aecho_v(k), enr_v(k), segs{k, 4});
end

T38 = table(segs(:, 1), cell2mat(segs(:, 2)), cell2mat(segs(:, 3)), ...
    erle_v, aecho_v, enr_v, segs(:, 4), ...
    'VariableNames', {'Segment', 'Start_s', 'End_s', 'ERLE_dB', 'A_echo_dB', 'ENR_dB', 'Note'});
writetable(T38, fullfile(phase_dir, 'Q38_segments.csv'));

t_dt   = (0:L_dt-1)' / fs;
bounds = [2, 7, 10, 13, 15];
fig    = echo_figure('Q38 - 18 s Conversation Waveforms', 700);
sigs   = {xq_conv, d_conv, e_conv};
ylabs  = {'x[n] (full-scale units)', 'd[n] (full-scale units)', 'e[n] (full-scale units)'};
for p = 1:3
    subplot(3, 1, p);
    plot(t_dt, sigs{p}); hold on;
    for b = bounds, xline(b, 'r--', 'LineWidth', 1.0); end
    grid on; xlim([0 18]); ylabel(ylabs{p});
    if p == 1
        title('18 s Conversation Waveforms (plotted as continuous envelope for 288,000 samples)');
    elseif p == 3
        xlabel('Time (s)');
    end
end
echo_export(fig, phase_dir, 'Q38_conversation');

%% ========================================================================
%  Q39) Double talk: residual echo vs. near-end voice (7-10 s, Room A)
%  ========================================================================
fprintf('\n--- Q39: Double Talk Analysis (7-10 s, Room A) ---\n');
i1 = 7 * fs + 1 + guard;
i2 = 10 * fs;
res_dt = y_conv(i1:i2) - yhat_1(i1:i2);
s_dt   = s_conv(i1:i2);
v_dt   = v_conv(i1:i2);

P_s_dB   = 10 * log10(mean(s_dt.^2));
P_res_dB = 10 * log10(mean(res_dt.^2));
P_v_dB   = 10 * log10(mean(v_dt.^2));

fprintf('Near-end voice power P_s        : %.2f dB\n', P_s_dB);
fprintf('Noise floor power P_v           : %.2f dB\n', P_v_dB);
fprintf('Residual echo power P_{y-yhat}  : %.2f dB\n', P_res_dB);
fprintf('Near-end above residual echo    : %.2f dB\n', P_s_dB - P_res_dB);
fprintf('Residual echo below noise floor : %.2f dB\n', P_v_dB - P_res_dB);

T39 = table(P_s_dB, P_v_dB, P_res_dB, P_s_dB - P_res_dB, P_v_dB - P_res_dB, ...
    'VariableNames', {'P_s_dB', 'P_v_dB', 'P_res_dB', ...
    'NearEnd_above_Res_dB', 'Res_below_Noise_dB'});
writetable(T39, fullfile(phase_dir, 'Q39_double_talk.csv'));

fig = echo_figure('Q39 - Double Talk Near-End vs Residual Echo', 420);
plot(t_dt(i1:i2), s_dt); hold on;
plot(t_dt(i1:i2), res_dt);
grid on; xlabel('Time (s)'); ylabel('Amplitude (full-scale units)');
title('Double Talk (7-10 s): Near-End Speech s[n] vs. Residual Echo y[n] - y_{hat}[n]');
legend('Near-end speech s[n]', 'Residual echo y[n] - y_{hat}[n]');
echo_export(fig, phase_dir, 'Q39_double_talk');

%% ========================================================================
%  Q40) Room change & Retraining on second burst (13-15 s)
%  ========================================================================
fprintf('\n--- Q40: Room Change & Retraining on Second Burst (13-15 s) ---\n');
% Exact white-noise stale attenuation identity: ||h_B||^2 / ||h_B - h_hat_1||^2
aecho_stale_id = 10 * log10(norm(h_true_B)^2 / norm(h_true_B - h_hat_1)^2);

% Use the full 13-15 s burst (do not truncate the start, which removes burst history)
i_b2_start = 13 * fs + 1;
i_b2_end   = 15 * fs;
h_hat_2    = ls_channel(xq_conv(i_b2_start:i_b2_end), d_conv(i_b2_start:i_b2_end), N, 0);

yhat_2      = filter(h_hat_2, 1, xq_conv);
e_retrained = d_conv - yhat_2;

i1 = 15 * fs + 1 + guard;
i2 = 18 * fs;
erle_old_15_18  = 10 * log10(mean(d_conv(i1:i2).^2) / mean(e_conv(i1:i2).^2));
aecho_old_15_18 = 10 * log10(mean(y_conv(i1:i2).^2) / mean((y_conv(i1:i2) - yhat_1(i1:i2)).^2));
erle_new_15_18  = 10 * log10(mean(d_conv(i1:i2).^2) / mean(e_retrained(i1:i2).^2));
aecho_new_15_18 = 10 * log10(mean(y_conv(i1:i2).^2) / mean((y_conv(i1:i2) - yhat_2(i1:i2)).^2));
enr_15_18       = 10 * log10(mean(y_conv(i1:i2).^2) / mean(v_conv(i1:i2).^2));
mis_B           = 10 * log10(sum((h_true_B - h_hat_2).^2) / sum(h_true_B.^2));

fprintf('Identity 10*log10(||h_B||^2 / ||h_B - hhat_A||^2) : %6.2f dB\n', aecho_stale_id);
fprintf('15-18 s BEFORE retrain: ERLE = %6.2f dB, A_echo = %6.2f dB\n', ...
    erle_old_15_18, aecho_old_15_18);
fprintf('15-18 s AFTER  retrain: ERLE = %6.2f dB, A_echo = %6.2f dB (speech ENR = %.2f dB)\n', ...
    erle_new_15_18, aecho_new_15_18, enr_15_18);
fprintf('Retrained misalignment on room_B                  : %6.2f dB\n', mis_B);

T40 = table(aecho_stale_id, erle_old_15_18, aecho_old_15_18, ...
    erle_new_15_18, aecho_new_15_18, enr_15_18, mis_B, ...
    'VariableNames', {'Stale_Identity_dB', 'ERLE_before_dB', 'A_echo_before_dB', ...
    'ERLE_after_dB', 'A_echo_after_dB', 'Speech_ENR_dB', 'Misalignment_RoomB_dB'});
writetable(T40, fullfile(phase_dir, 'Q40_retrain.csv'));

%% ========================================================================
%  Q41) Reverberant room (T60=300 ms, Tmax=400 ms, K=5000), no noise
%  ========================================================================
fprintf('\n--- Q41: Model Length N vs. Reverberation Tail (4-Room Average) ---\n');
rng(4101);
T60_long = 0.30;
Tmax_l   = 0.40;
K_long   = 5000;
M_41     = round(1.5 * fs); % 1.5 s training noise
N_sweep  = [128, 256, 384, 512, 768, 1024, 1536, 2048];
n_rooms  = 4;

erle_41_all = zeros(n_rooms, length(N_sweep));
for r = 1:n_rooms
    [tau_l, a_l] = make_room(0.5, T60_long, Tmax_l, K_long);
    hc_l = room_grid(tau_l, a_l, Fa);

    x41_tr = randn(M_41, 1); x41_tr = x41_tr * (0.25 / sqrt(mean(x41_tr.^2)));
    x41_te = randn(M_41, 1); x41_te = x41_te * (0.25 / sqrt(mean(x41_te.^2)));
    d41_tr = sound_system(x41_tr, hc_l, [], 0, P_ideal);
    d41_te = sound_system(x41_te, hc_l, [], 0, P_ideal);

    for i = 1:length(N_sweep)
        Ni = N_sweep(i);
        hi = ls_channel(x41_tr, d41_tr, Ni, 0);
        ei = d41_te - filter(hi, 1, x41_te);
        erle_41_all(r, i) = 10 * log10(mean(d41_te(Ni+1:end).^2) / mean(ei(Ni+1:end).^2));
    end
end
erle_41_mean = mean(erle_41_all, 1);

% Pure exponential slope 60*N/(fs*T60) AND derived analytical offset (NO data fit)
t0      = 0.5 / 343;
tau_a   = T60_long / (3 * log(10));
t_start = 0.010; % late tail starts at t0 + 10 ms in make_room
W_late  = Tmax_l - t0 - t_start;
E_early = sum([1, 0.55, -0.40, 0.32].^2); % 1.5649
c_late  = (K_long * 0.18^2) / W_late;
E_late  = c_late * (tau_a / 2) * (exp(-2 * t_start / tau_a) - exp(-2 * (Tmax_l - t0) / tau_a));
E_tot   = E_early + E_late;

% Asymptotic offset for T_N >> t0 + 10 ms
derived_offset_dB = 10 * log10(E_tot / (c_late * (tau_a / 2))) - 60 * t0 / T60_long;

erle_41_slope   = 60 * N_sweep / (fs * T60_long);
erle_41_derived = erle_41_slope + derived_offset_dB;

% Analytical truncation model including Tmax = 400 ms and finite-M penalty
erle_41_exact = zeros(size(N_sweep));
for i = 1:length(N_sweep)
    TN = N_sweep(i) / fs;
    u1 = max(t_start, TN - t0);
    E_tail_i = c_late * (tau_a / 2) * max(0, exp(-2 * u1 / tau_a) - exp(-2 * (Tmax_l - t0) / tau_a));
    erle_41_exact(i) = 10 * log10(E_tot / E_tail_i) - 10 * log10(M_41 / (M_41 - N_sweep(i)));
end

fprintf('Derived asymptotic offset (no fit): %+.2f dB (E_early/E_tot = %.1f%%)\n', ...
    derived_offset_dB, 100 * E_early / E_tot);
fprintf('%-6s | %-13s | %-14s | %-15s | %-12s\n', ...
    'N', 'Measured (dB)', '60*N/(fs*T60)', 'Derived Offset', 'Meas - Slope');
fprintf('%s\n', repmat('-', 1, 70));
for i = 1:length(N_sweep)
    fprintf('%-6d | %9.2f dB  | %10.2f dB  | %11.2f dB  | %+8.2f dB\n', ...
        N_sweep(i), erle_41_mean(i), erle_41_slope(i), ...
        erle_41_derived(i), erle_41_mean(i) - erle_41_slope(i));
end

T41 = table(N_sweep(:), erle_41_mean(:), erle_41_slope(:), erle_41_derived(:), ...
    erle_41_exact(:), (erle_41_mean - erle_41_slope).', ...
    'VariableNames', {'N_taps', 'Measured_ERLE_dB', 'Slope_60N_fsT60_dB', ...
    'Derived_Offset_Model_dB', 'Analytical_Exact_dB', 'Meas_minus_Slope_dB'});
writetable(T41, fullfile(phase_dir, 'Q41_tail.csv'));

fig = echo_figure('Q41 - ERLE vs Filter Length N', 460);
plot(N_sweep, erle_41_mean,    'o-',  'LineWidth', 1.5); hold on;
plot(N_sweep, erle_41_slope,   '--',  'LineWidth', 1.4);
plot(N_sweep, erle_41_derived, ':',   'LineWidth', 1.6);
plot(N_sweep, erle_41_exact,   '-.',  'LineWidth', 1.3);
grid on; xlabel('Model length N (taps)'); ylabel('ERLE (dB)');
title(sprintf('ERLE vs. N for Reverberant Room (T_{60} = %.0f ms, 4-room mean, no noise)', T60_long*1e3));
legend('Measured ERLE', '60 N / (f_s T_{60})', ...
    sprintf('60 N / (f_s T_{60}) %+.2f dB (derived)', derived_offset_dB), ...
    'Analytical (with T_{max} & M/(M-N))', 'Location', 'northwest');
echo_export(fig, phase_dir, 'Q41_tail');

%% ========================================================================
%  Q42) ERLE vs. ADC resolution B_A = 4 ... 16 bits (with & without noise)
%  ========================================================================
fprintf('\n--- Q42: ERLE vs. ADC Resolution B_A ---\n');
rng(4201);
BA_list          = 4:16;
erle_BA_noisy    = zeros(size(BA_list));
erle_BA_qonly    = zeros(size(BA_list));
n_clips_q        = zeros(size(BA_list));
erle_BA_qonly_nc = zeros(size(BA_list));
n_clips_nc       = zeros(size(BA_list));

x42_tr = randn(2 * fs, 1); x42_tr = x42_tr * (0.25 / sqrt(mean(x42_tr.^2)));
x42_te = randn(2 * fs, 1); x42_te = x42_te * (0.25 / sqrt(mean(x42_te.^2)));

peak_base_tr = 0; peak_base_te = 0;
peak_nc_tr   = 0; peak_nc_te   = 0;

for i = 1:length(BA_list)
    P_cur    = P;
    P_cur.BA = BA_list(i);

    % With 30 dB microphone noise
    [d_tr_i, xq_tr_i] = sound_system(x42_tr, hc_A, [], sigma_v, P_cur);
    [d_te_i, xq_te_i] = sound_system(x42_te, hc_A, [], sigma_v, P_cur);
    hi = ls_channel(xq_tr_i, d_tr_i, N, 0);
    ei = d_te_i - filter(hi, 1, xq_te_i);
    erle_BA_noisy(i) = 10 * log10(mean(d_te_i(N+1:end).^2) / mean(ei(N+1:end).^2));

    % Noise-free (baseline GA) + clip count
    [d_tr_q, xq_tr_q, mic_tr_q] = sound_system(x42_tr, hc_A, [], 0, P_cur);
    [d_te_q, xq_te_q, mic_te_q] = sound_system(x42_te, hc_A, [], 0, P_cur);
    n_clips_q(i) = sum(abs(P_cur.GA * mic_tr_q) >= 1) + sum(abs(P_cur.GA * mic_te_q) >= 1);
    if i == 1
        peak_base_tr = max(abs(P_cur.GA * mic_tr_q));
        peak_base_te = max(abs(P_cur.GA * mic_te_q));
    end
    hq = ls_channel(xq_tr_q, d_tr_q, N, 0);
    eq = d_te_q - filter(hq, 1, xq_te_q);
    erle_BA_qonly(i) = 10 * log10(mean(d_te_q(N+1:end).^2) / mean(eq(N+1:end).^2));
end

% Separate loop for 0.9 * GA so RNG state of the noisy loop stays unchanged
for i = 1:length(BA_list)
    P_cur_nc    = P;
    P_cur_nc.BA = BA_list(i);
    P_cur_nc.GA = 0.9 * P.GA;

    % Noise-free with 0.9 * GA (measure remaining clipping)
    [d_tr_q2, xq_tr_q2, mic_tr_q2] = sound_system(x42_tr, hc_A, [], 0, P_cur_nc);
    [d_te_q2, xq_te_q2, mic_te_q2] = sound_system(x42_te, hc_A, [], 0, P_cur_nc);
    n_clips_nc(i) = sum(abs(P_cur_nc.GA * mic_tr_q2) >= 1) + sum(abs(P_cur_nc.GA * mic_te_q2) >= 1);
    if i == 1
        peak_nc_tr = max(abs(P_cur_nc.GA * mic_tr_q2));
        peak_nc_te = max(abs(P_cur_nc.GA * mic_te_q2));
    end
    hq2 = ls_channel(xq_tr_q2, d_tr_q2, N, 0);
    eq2 = d_te_q2 - filter(hq2, 1, xq_te_q2);
    erle_BA_qonly_nc(i) = 10 * log10(mean(d_te_q2(N+1:end).^2) / mean(eq2(N+1:end).^2));
end

% Quantisation-only ENR formula: 10*log10(Py / (q^2/(12*GA^2))) = 6.02*BA + const
q_const_dB    = 10 * log10(Py_cal * 3 * P.GA^2);
q_const_nc_dB = 10 * log10(Py_cal * 3 * (0.9 * P.GA)^2);
fprintf('Quantisation-only ENR (base GA): 6.02*BA %+.2f dB (meets 30 dB at BA = %.2f bits)\n', ...
    q_const_dB, (30 - q_const_dB) / 6.0206);
fprintf('At BA = 14 bits (base GA): quantisation ENR = %.2f dB (%.2f dB above 30 dB mic noise)\n', ...
    6.0206 * 14 + q_const_dB, 6.0206 * 14 + q_const_dB - 30);
fprintf('At BA = 14 bits (0.9*GA) : quantisation ENR = %.2f dB\n', ...
    6.0206 * 14 + q_const_nc_dB);
fprintf('Noise-free clips (base GA): %d total (train peak = %.4f, test peak = %.4f)\n', ...
    n_clips_q(end), peak_base_tr, peak_base_te);
fprintf('Noise-free clips (0.9*GA) : %d total (train peak = %.4f, test peak = %.4f)\n', ...
    n_clips_nc(end), peak_nc_tr, peak_nc_te);

step_BA = [NaN; diff(erle_BA_noisy(:))];
fprintf('%-4s | %-13s | %-9s | %-14s | %-5s | %-15s | %-5s\n', ...
    'BA', 'ERLE (noisy)', 'Step (dB)', 'No-noise (GA)', 'Clips', 'No-noise(0.9GA)', 'Clips');
fprintf('%s\n', repmat('-', 1, 84));
for i = 1:length(BA_list)
    step_str = '   --   ';
    if i > 1, step_str = sprintf('%+6.2f dB', step_BA(i)); end
    fprintf('%-4d | %9.2f dB  | %s | %10.2f dB  | %5d | %11.2f dB  | %5d\n', ...
        BA_list(i), erle_BA_noisy(i), step_str, erle_BA_qonly(i), n_clips_q(i), ...
        erle_BA_qonly_nc(i), n_clips_nc(i));
end

T42 = table(BA_list(:), erle_BA_noisy(:), step_BA, erle_BA_qonly(:), ...
    n_clips_q(:), erle_BA_qonly_nc(:), n_clips_nc(:), ...
    'VariableNames', {'BA_bits', 'ERLE_noisy_dB', 'Step_dB', 'ERLE_no_noise_dB', ...
    'Clips_base_GA', 'ERLE_no_noise_09GA_dB', 'Clips_09GA'});
writetable(T42, fullfile(phase_dir, 'Q42_adc_bits.csv'));

fig = echo_figure('Q42 - ERLE vs ADC Resolution', 480);
plot(BA_list, erle_BA_noisy,    'o-',  'LineWidth', 1.5); hold on;
plot(BA_list, erle_BA_qonly,    's--', 'LineWidth', 1.3);
plot(BA_list, erle_BA_qonly_nc, '^-.', 'LineWidth', 1.4, 'Color', [0.49 0.18 0.56]);
yline(30, 'r:', 'LineWidth', 1.2);
xline(14, 'k:', 'LineWidth', 1.2);
grid on; xlabel('ADC resolution B_A (bits)'); ylabel('ERLE on new white noise (dB)');
title('Effect of ADC Quantisation & Clipping on Echo Cancellation');
legend('With mic noise (ENR = 30 dB)', ...
    'Noise-free (baseline G_A, clipped)', ...
    'Noise-free (0.9 G_A)', ...
    'ENR ceiling (30 dB)', ...
    'Phase 1 choice (14 bits)', ...
    'Location', 'northwest');
echo_export(fig, phase_dir, 'Q42_adc_bits');

%% ========================================================================
%  Q43) Distorting loudspeaker tanh(beta * u) / beta
%  ========================================================================
fprintf('\n--- Q43: Nonlinear Loudspeaker Distortion ---\n');
rng(4301);
betas  = [0, 1, 3];
levels = [1.0, 0.1];

% Bussgang Gaussian SDR estimate at sigma = 0.25 (after DAC reconstruction)
[xc_ref, ~, ~] = dac_model(x42_tr, OSR, P.rec, P.BD, P.GD);
for beta = [1, 3]
    g_u   = tanh(beta * xc_ref) / beta;
    alpha = (xc_ref.' * g_u) / (xc_ref.' * xc_ref);
    sdr   = 10 * log10(mean((alpha * xc_ref).^2) / mean((g_u - alpha * xc_ref).^2));
    fprintf('Gaussian SDR at full level (sigma=%.3f), beta=%d: %.2f dB\n', ...
        sqrt(mean(xc_ref.^2)), beta, sdr);
end

fprintf('\n%-6s | %-12s | %-18s | %-20s\n', ...
    'beta', 'Signal Level', 'ERLE (fixed noise)', 'ERLE (const 30 dB ENR)');
fprintf('%s\n', repmat('-', 1, 66));

n_rows43  = length(levels) * length(betas);
q43_beta  = zeros(n_rows43, 1);
q43_lv    = zeros(n_rows43, 1);
q43_fix   = zeros(n_rows43, 1);
q43_enr   = zeros(n_rows43, 1);
row_idx   = 0;

for lv = levels
    x_tr_lv = lv * x42_tr;
    x_te_lv = lv * x42_te;

    [xc_tr_lv, ~, xq_tr_lv] = dac_model(x_tr_lv, OSR, P.rec, P.BD, P.GD);
    [xc_te_lv, ~, xq_te_lv] = dac_model(x_te_lv, OSR, P.rec, P.BD, P.GD);

    for beta = betas
        if beta == 0
            nl_tr = xc_tr_lv;
            nl_te = xc_te_lv;
        else
            nl_tr = tanh(beta * xc_tr_lv) / beta;
            nl_te = tanh(beta * xc_te_lv) / beta;
        end

        yc_tr_nl = conv(nl_tr, hc_A); yc_tr_nl = yc_tr_nl(1:length(xc_tr_lv));
        yc_te_nl = conv(nl_te, hc_A); yc_te_nl = yc_te_nl(1:length(xc_te_lv));

        % Case A: fixed microphone noise sigma_v
        d_tr_fix = adc_model(yc_tr_nl + sigma_v * randn(size(yc_tr_nl)), OSR, P.aa, P.BA, P.GA);
        d_te_fix = adc_model(yc_te_nl + sigma_v * randn(size(yc_te_nl)), OSR, P.aa, P.BA, P.GA);
        h_fix    = ls_channel(xq_tr_lv, d_tr_fix, N, 0);
        e_fix    = d_te_fix - filter(h_fix, 1, xq_te_lv);
        erle_fix = 10 * log10(mean(d_te_fix(N+1:end).^2) / mean(e_fix(N+1:end).^2));

        % Case B: scaled noise (constant 30 dB ENR)
        sv_enr   = lv * sigma_v;
        d_tr_enr = adc_model(yc_tr_nl + sv_enr * randn(size(yc_tr_nl)), OSR, P.aa, P.BA, P.GA);
        d_te_enr = adc_model(yc_te_nl + sv_enr * randn(size(yc_te_nl)), OSR, P.aa, P.BA, P.GA);
        h_enr    = ls_channel(xq_tr_lv, d_tr_enr, N, 0);
        e_enr    = d_te_enr - filter(h_enr, 1, xq_te_lv);
        erle_enr = 10 * log10(mean(d_te_enr(N+1:end).^2) / mean(e_enr(N+1:end).^2));

        row_idx = row_idx + 1;
        q43_beta(row_idx) = beta;
        q43_lv(row_idx)   = lv;
        q43_fix(row_idx)  = erle_fix;
        q43_enr(row_idx)  = erle_enr;

        fprintf('%-6d | %-12.1f | %14.2f dB  | %16.2f dB\n', beta, lv, erle_fix, erle_enr);
    end
end

T43 = table(q43_beta, q43_lv, q43_fix, q43_enr, ...
    'VariableNames', {'Beta', 'Signal_Level', 'ERLE_fixed_noise_dB', 'ERLE_const_ENR_dB'});
writetable(T43, fullfile(phase_dir, 'Q43_nonlinear.csv'));
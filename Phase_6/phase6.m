%% Phase 6 - Closed Loop, Howling Analysis & Protection (Q45 - Q53)
this_file = mfilename('fullpath');
if isempty(this_file), phase_dir = pwd; else, phase_dir = fileparts(this_file); end
root_dir = phase_dir;
for k = 1:3
    if isfolder(fullfile(root_dir, 'Phase_0')), break; end
    root_dir = fileparts(root_dir);
end
addpath(genpath(root_dir));
assert(~isempty(which('echo_baseline')), 'echo_baseline.m not found.');

[P, hc_A, x_cal] = echo_baseline();
fs = P.fs; Fa = P.Fa; N = P.N;
if isfield(P, 'D') && ~isempty(P.D), D = P.D; else, D = round(0.01 * fs); end

L = P; L.BD = Inf; L.BA = Inf; L.GA = 1; L.GD = 1;
roomB_file = which('room_B.txt');
if isempty(roomB_file), roomB_file = fullfile(root_dir, 'Phase_2', 'room_B.txt'); end
R_B = load(roomB_file);
hc_B = P.scale * room_grid(R_B(:,1), R_B(:,2), Fa);

imp = [1; zeros(2*N - 1, 1)];
h_A = sound_system(imp, hc_A, [], 0, L);
h_B = sound_system(imp, hc_B, [], 0, L);

sigma_v = 0.015148904692141;
rng(29, 'twister');
[d_tr, xq_tr] = sound_system(x_cal, hc_A, [], sigma_v, P);
h_hat_A = ls_channel(xq_tr, d_tr, N, 0);

Nfft = 2^16; f_hz = (0:Nfft/2)' * (fs / Nfft);
H_A = fft(h_A, Nfft); H_A = H_A(1:Nfft/2+1);
[Hmax, idx_pk] = max(abs(H_A)); pk_dB = 20*log10(max(Hmax,1e-12));
f_howl_pred = f_hz(idx_pk); g_crit = 1/max(Hmax,1e-12);
avg_power_dB = 10*log10(mean(abs(H_A).^2) + 1e-24);
writetable(table(Hmax,pk_dB,f_howl_pred,avg_power_dB,g_crit,20*log10(g_crit), ...
    'VariableNames',{'Hmax','Peak_dB','Pred_Howl_Hz','Mean_Power_dB','g_crit','g_crit_dB'}), ...
    fullfile(phase_dir, 'Q45_roomA_response.csv'));
h_hat_pad = [h_hat_A(:); zeros(max(0, numel(h_A)-numel(h_hat_A)), 1)];
H_err = fft(h_A - h_hat_pad, Nfft); H_err = H_err(1:Nfft/2+1);
Emax = max(abs(H_err)); g_crit_can = 1/max(Emax,1e-12);
mis_dB = 20*log10(norm(h_A - h_hat_pad)/max(norm(h_A),1e-12));
margin_gain_dB = 20*log10(max(Hmax,1e-12)/max(Emax,1e-12));
writetable(table(mis_dB,Hmax,Emax,g_crit,g_crit_can,margin_gain_dB, ...
    'VariableNames',{'Misalignment_dB','Hmax','Emax','g_crit_no_canc','g_crit_canc','Margin_Gain_dB'}), ...
    fullfile(phase_dir, 'Q48_canceller_margin.csv'));

H_B = fft(h_B, Nfft); H_B = H_B(1:Nfft/2+1);
E_B = fft(h_B - h_hat_pad, Nfft); E_B = E_B(1:Nfft/2+1);
fprintf('Q45 peak=%.2f dB @ %.1f Hz | Q48 gain=%.2f dB | Q49 max|Hb|=%.4f, max|Hb-Ha|=%.4f\n', ...
    pk_dB, f_howl_pred, margin_gain_dB, max(abs(H_B)), max(abs(E_B)));

b_cum = 1; a_cum = 1; max_g_dB = zeros(9,1); H_cur = H_A;
max_g_dB(1) = -max(20*log10(max(abs(H_cur),1e-12)));
for k = 1:8
    [~, idx_m] = max(abs(H_cur));
    [bn_k, an_k] = notch_filter(f_hz(idx_m), 0.98, fs);
    b_cum = conv(b_cum, bn_k); a_cum = conv(a_cum, an_k);
    [Hk, ~] = freqz(b_cum, a_cum, f_hz, fs);
    H_cur = H_A .* Hk;
    max_g_dB(k+1) = -max(20*log10(max(abs(H_cur),1e-12)));
end
writetable(table((0:8)',max_g_dB,'VariableNames',{'Num_Notches','Max_Stable_Gain_dB'}), ...
    fullfile(phase_dir, 'Q51_notches.csv'));

frame_len = round(0.1*fs); t_fr = (0:frame_len-1)'/fs;
tone_fr = 0.2*sin(2*pi*f_howl_pred*t_fr);
st = []; dets = false(5,1);
for i = 1:5, [dets(i), ~, st] = howl_detect(tone_fr, st, fs); end
fprintf('Q52 detections: %s\n', mat2str(dets));

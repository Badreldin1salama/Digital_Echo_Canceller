function [detected, metrics, state] = howl_detect(frame, state, fs)
%HOWL_DETECT Frame-based acoustic howling / tonal feedback detector.
%   Uses spectral peak-to-median ratio (flatness/tonality) and inter-frame
%   growth rate in dB.

if nargin < 2 || isempty(state)
    state = struct('prev_rms', 1e-12, 'streak', 0, 'frame_idx', 0);
end
if nargin < 3 || isempty(fs), fs = 16000; end

x = frame(:);
N = numel(x);
state.frame_idx = state.frame_idx + 1;

rms_val = sqrt(mean(x.^2) + 1e-24);
growth_dB = 20 * log10(rms_val / max(state.prev_rms, 1e-12));
state.prev_rms = rms_val;

nfft = 2^nextpow2(max(512, N));
win = hann(N, 'periodic');
X = abs(fft(x .* win, nfft));
half = floor(nfft / 2) + 1;
mag = X(1:half);
freqs = (0:half-1)' * (fs / nfft);

[pk_mag, pk_idx] = max(mag);
med_mag = median(mag) + 1e-12;
tonality_dB = 20 * log10((pk_mag + 1e-12) / med_mag);
f_peak = freqs(pk_idx);

is_cand = (tonality_dB > 18) && (growth_dB > 1.5) && (rms_val > 1e-3);
if is_cand
    state.streak = state.streak + 1;
else
    state.streak = 0;
end

detected = state.streak >= 2;

metrics = struct( ...
    'rms_dB', 20 * log10(rms_val), ...
    'growth_dB', growth_dB, ...
    'tonality_dB', tonality_dB, ...
    'f_peak_Hz', f_peak, ...
    'streak', state.streak);
end

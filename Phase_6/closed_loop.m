function [e, d, y, states] = closed_loop(u, s, h_true, h_hat, g, D, use_canc, use_notch, notch_params)
%CLOSED_LOOP Discrete-time closed-loop acoustic echo / howling simulation.
%   Supports optional linear echo canceller h_hat and optional IIR notch filter.

if nargin < 7 || isempty(use_canc),  use_canc  = true;  end
if nargin < 8 || isempty(use_notch), use_notch = false; end
if nargin < 9, notch_params = []; end

u = u(:);
s = s(:);
M = numel(u);
if numel(s) < M
    s(end+1:M, 1) = 0;
else
    s = s(1:M);
end

% Normalize channel inputs to cell array (allows future time-varying room switch)
if iscell(h_true)
    h_cells = h_true;
else
    h_cells = {h_true(:)};
end
n_rooms = numel(h_cells);

h_hat = h_hat(:);
N_hat = numel(h_hat);

% Optional notch filter coefficients (b, a)
b_n = 1; a_n = 1;
if use_notch && ~isempty(notch_params)
    if isstruct(notch_params) && isfield(notch_params, 'b') && isfield(notch_params, 'a')
        b_n = notch_params.b(:).';
        a_n = notch_params.a(:).';
    elseif iscell(notch_params) && numel(notch_params) == 2
        b_n = notch_params{1}(:).';
        a_n = notch_params{2}(:).';
    end
end

e = zeros(M, 1);
d = zeros(M, 1);
y = zeros(M, 1);

% Delay buffer for loudspeaker signal y
D = max(0, round(D));
y_buf = zeros(D + 1, 1);

% Filter state histories (kept lightweight)
n_hist_x = max(1, max(cellfun(@numel, h_cells)));
x_hist = zeros(n_hist_x, 1);
hat_hist = zeros(max(1, N_hat), 1);

% Direct-form II transposed states for notch filter
nb = numel(b_n); na = numel(a_n);
n_zf = max(nb, na) - 1;
zf = zeros(max(0, n_zf), 1);

seg_len = ceil(M / n_rooms);
sat_count = 0;

for n = 1:M
    room_idx = min(n_rooms, floor((n - 1) / max(1, seg_len)) + 1);
    h_cur = h_cells{room_idx};
    Lh = numel(h_cur);

    % Loudspeaker drive after gain g and delay D
    if D == 0
        y_del = g * e(max(1, n-1)); % fallback if D=0
    else
        y_del = y_buf(end);
    end
    y_n = g * (u(n) + (n > 1) * 0); % far-end u enters loop via e below
    if n == 1
        y_n = g * u(1);
    else
        y_n = g * (u(n) + e(n-1));
    end

    % Update delay line
    if D > 0
        y_buf = [y_n; y_buf(1:end-1)];
        y_del = y_buf(end);
    else
        y_del = y_n;
    end

    % Room acoustic path convolution (sample-by-sample)
    x_hist = [y_del; x_hist(1:end-1)];
    d_n = sum(h_cur .* x_hist(1:Lh)) + s(n);

    % Echo canceller estimate (uses original h_hat length, no padding)
    if use_canc && N_hat > 0
        hat_hist = [y_del; hat_hist(1:end-1)];
        d_hat = sum(h_hat .* hat_hist(1:N_hat));
    else
        d_hat = 0;
    end

    e_n = d_n - d_hat;

    % Optional notch filter
    if use_notch && n_zf > 0
        b_pad = [b_n, zeros(1, n_zf + 1 - nb)];
        a_pad = [a_n, zeros(1, n_zf + 1 - na)];
        e_out = b_pad(1) * e_n + zf(1);
        for k = 1:n_zf-1
            zf(k) = b_pad(k+1) * e_n - a_pad(k+1) * e_out + zf(k+1);
        end
        zf(n_zf) = b_pad(n_zf+1) * e_n - a_pad(n_zf+1) * e_out;
        e_n = e_out;
    end

    % Mild clipping guard for numerical stability inspection
    if abs(e_n) > 1e6
        sat_count = sat_count + 1;
        e_n = sign(e_n) * 1e6;
    end

    y(n) = y_n;
    d(n) = d_n;
    e(n) = e_n;
end

states = struct('sat_count', sat_count, 'final_room_idx', n_rooms);
end

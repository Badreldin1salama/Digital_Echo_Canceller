function [b, a] = notch_filter(f0, r, fs)
%NOTCH_FILTER Second-order IIR notch filter placing zeros on unit circle at +/- f0.
%   [b, a] = notch_filter(f0, r, fs)

if nargin < 2 || isempty(r),  r  = 0.95;  end
if nargin < 3 || isempty(fs), fs = 16000; end

assert(r > 0 && r < 1, 'Pole radius r must satisfy 0 < r < 1.');
w0 = 2 * pi * f0 / fs;

% Zeros on unit circle at exp(+/- j*w0)
b = [1, -2 * cos(w0), 1];

% Poles radially inward at r * exp(+/- j*w0)
a = [1, -2 * r * cos(w0), r^2];

% Normalize DC gain to 1
dc_gain = sum(b) / sum(a);
if abs(dc_gain) > eps
    b = b / dc_gain;
end
end

function [h, X] = ls_channel(x, d, N, lambda)
%LS_CHANNEL  Least-squares (and ridge-regularised) FIR channel estimator.
%   h = ls_channel(x, d, N, lambda) computes the N-tap channel estimate
%   minimising ||d - X*h||^2 + lambda*||h||^2, where X is the M-by-N
%   lower-triangular Toeplitz convolution matrix of x.
%
%   Inputs:
%     x      - training input samples (column vector of length M)
%     d      - observed ADC output samples (column vector of length M)
%     N      - channel model length (taps)
%     lambda - regularisation parameter (default 0: unregularised LS)
%
%   Outputs:
%     h      - estimated N-by-1 channel impulse response
%     X      - M-by-N Toeplitz data matrix (optional second output)

if nargin < 4 || isempty(lambda)
    lambda = 0;
end

x = x(:);
d = d(:);
M = length(x);

if length(d) ~= M
    error('ls_channel:LengthMismatch', 'x and d must have the same length.');
end

% Lower-triangular Toeplitz convolution matrix (Eq. 5, Fig. 6)
X = toeplitz(x, [x(1); zeros(N - 1, 1)]);

if lambda == 0
    % QR-based solve avoids squaring cond(X) on ill-conditioned inputs (e.g. speech)
    h = X \ d;
else
    % Regularised normal equations (Eq. 8): (X'*X + lambda*I)*h = X'*d
    R = X.' * X;
    p = X.' * d;
    h = (R + lambda * eye(N)) \ p;
end
end

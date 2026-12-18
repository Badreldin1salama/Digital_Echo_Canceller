function y = to_fine_grid(x,R)
%TO_FINE_GRID Band-limited interpolation of a real recording by integer R.
% Treat the N input samples as one period. Keep the Fourier series
% coefficients and evaluate the same waveform at R times as many instants.
    assert(isvector(x) && isreal(x) && ~isempty(x),'Expected a real signal.');
    assert(isscalar(R) && isfinite(R) && R >= 1 && R == round(R), ...
           'The rate ratio must be a positive integer.');
    x = x(:);
    if R == 1
        y = x;
        return
    end

    N = numel(x);
    M = R*N;
    X = fft(x);
    Y = zeros(M,1,'like',X);

    % MATLAB stores DC and the positive frequencies at the start of X.
    % The negative frequencies belong at the END of the longer transform.
    K = floor((N-1)/2);
    Y(1:K+1) = X(1:K+1);
    Y(M-K+1:M) = X(N-K+1:N);

    % For even N, +fr/2 and -fr/2 used to share one DFT bin. On the
    % finer grid these are distinct. Split equally for a real cosine.
    if mod(N,2) == 0
        halfNyquist = real(X(N/2+1))/2;
        Y(N/2+1) = halfNyquist;
        Y(M-N/2+1) = halfNyquist;
    end

    % ifft divides by M, so multiply by M/N to preserve the amplitude.
    y = R * ifft(Y,'symmetric');
end

function y = gainless_quantise(x,B,G)
%GAINLESS_QUANTISE Shared by the ADC and DAC (Phase 1, Q7).
% B = Inf bypasses both rounding and clipping, even for abs(x) > 1.
    if isequal(B,Inf)
        y = x;
        return
    end
    validateattributes(B,{'numeric'},{'real','scalar','positive','integer','finite'});
    validateattributes(G,{'numeric'},{'real','scalar','positive','finite'});

    q = 2 / 2^B;                  % One step across a range of width 2
    u = G*x;                      % Place the signal in the quantiser range
    u = q*round(u/q);             % Round to the nearest level
    u = min(max(u,-1),1-q);       % Clip to the signed B-bit range
    y = u/G;                      % Restore the input scale
end

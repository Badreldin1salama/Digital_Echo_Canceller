function d = adc_model(mc,OSR,aa,B,G)
%ADC_MODEL Filter on the fine grid, sample at t = 0, Ts, ... and quantise.
% aa is a matrix of second-order sections, or [] for no filter.
    validateattributes(OSR,{'numeric'},{'real','scalar','integer','positive','finite'});
    mc = mc(:);
    if ~isempty(aa)
        mc = sosfilt(aa,mc);      % Initially at rest
    end

    samples = mc(1:OSR:end);     % The first MATLAB index corresponds to t = 0
    d = gainless_quantise(samples,B,G);
end

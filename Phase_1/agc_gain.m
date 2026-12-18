function G = agc_gain(w,p)
%AGC_GAIN Set one fixed gain from the calibration samples (Phase 1, Q7).
% p is the fraction allowed to exceed full scale in magnitude.
    validateattributes(p,{'numeric'},{'real','scalar','>=',0,'<',1});
    validateattributes(w,{'numeric'},{'vector','nonempty','real','finite'});

    magnitudes = sort(abs(w(:)));
    K = numel(magnitudes);
    allowed = floor(p*K);        % Number of samples allowed above 1
    index = K - allowed;         % Equivalent to ceil((1-p)*K)
    a = magnitudes(index);
    assert(a > 0,'The selected calibration level is zero. No finite gain maps it to 1.');
    G = 1/a;
end

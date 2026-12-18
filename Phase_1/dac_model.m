function [xc,xs,xq] = dac_model(x,OSR,rec,B,G)
%DAC_MODEL Quantise, hold each sample, then filter on the fine grid.
% rec is a matrix of second-order sections, or [] for no filter.
    validateattributes(OSR,{'numeric'},{'real','scalar','integer','positive','finite'});
    xq = gainless_quantise(x(:),B,G);
    xs = repelem(xq,OSR);         % Zero-order hold for one sample period

    if isempty(rec)
        xc = xs;
    else
        xc = sosfilt(rec,xs);     % Initially at rest
    end
end

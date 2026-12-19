function [d,xq,raw] = sound_system(x,hc,sc,sigma_v,P)
%SOUND_SYSTEM Sample-aligned near-end chain, initially at rest.
% Append zeros to x when the decay beyond its last sample is needed.
% Optional outputs are the actual DAC input and the pre-quantiser ADC samples.
    [xc,~,xq] = dac_model(x,P.OSR,P.rec,P.BD,P.GD);
    mc = room_conv(xc,hc);
    mc = mc(1:numel(xc));
    if ~isempty(sc)
        count = min(numel(mc),numel(sc));
        mc(1:count) = mc(1:count)+reshape(sc(1:count),[],1);
    end
    if sigma_v > 0
        mc = mc + sigma_v*randn(size(mc));
    elseif sigma_v < 0
        error('Noise standard deviation must be nonnegative.');
    end
    raw = adc_model(mc,P.OSR,P.aa,Inf,1);
    d = gainless_quantise(raw,P.BA,P.GA);
end

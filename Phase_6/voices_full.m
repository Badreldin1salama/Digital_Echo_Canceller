function [xAf,sBf,sNf] = voices_full(P,sigma_v)
% Whole recordings: far-end after the far-end ADC; near-end voice + mic noise after
% the near-end ADC; noise-only near-end (all at rate fs).
root=fileparts(fileparts(mfilename('fullpath')));
[A,fr]=audioread(fullfile(root,'Phase_0','ResearcherA.wav'));
ac=to_fine_grid(A(:,1),P.Fa/fr); clear A
ac=ac*(0.9/max(abs(ac)));
far=adc_model(ac,P.OSR,P.aa,Inf,1); clear ac
Gfar=agc_gain(far,0);
xAf=gainless_quantise(far,P.BA,Gfar); clear far
[B,~]=audioread(fullfile(root,'Phase_0','ResearcherB.wav'));
sc=to_fine_grid(B(:,1),P.Fa/fr); clear B
sc=sc*(0.2/max(abs(sc))); nfine=numel(sc);
rng(52,'twister');
sc=sc+sigma_v*randn(nfine,1);
sBf=gainless_quantise(adc_model(sc,P.OSR,P.aa,Inf,1),P.BA,P.GA); clear sc
nz=sigma_v*randn(nfine,1);
sNf=gainless_quantise(adc_model(nz,P.OSR,P.aa,Inf,1),P.BA,P.GA);
end
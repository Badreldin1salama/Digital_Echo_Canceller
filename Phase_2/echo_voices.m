function [xA,sB,Gfar] = echo_voices(P)
%ECHO_VOICES Apply Q6 scaling to the complete recordings before excerpting.
    root = fileparts(fileparts(mfilename('fullpath')));
    fileA = fullfile(root,'Phase_0','ResearcherA.wav');
    fileB = fullfile(root,'Phase_0','ResearcherB.wav');
    assert(isfile(fileA)&&isfile(fileB), ...
        'Place both original ResearcherA.wav and ResearcherB.wav in Phase_0.');
    [A,fr] = audioread(fileA);
    assert(fr==48000);
    ac = to_fine_grid(A(:,1),P.Fa/fr); clear A
    ac = ac*(0.9/max(abs(ac)));
    far = adc_model(ac,P.OSR,P.aa,Inf,1); clear ac
    Gfar = agc_gain(far,0);
    xA = gainless_quantise(far(60*P.fs+1:75*P.fs),P.BA,Gfar);
    clear far
    [B,frB] = audioread(fileB);
    assert(frB==fr);
    sc = to_fine_grid(B(:,1),P.Fa/fr); clear B
    sB = sc(122*P.Fa+1:137*P.Fa)*(0.2/max(abs(sc)));
end

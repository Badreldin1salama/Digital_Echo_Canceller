function [P,hc,x,cal,R] = echo_baseline()
%ECHO_BASELINE Table 3 and the three calibration steps before Q22.
% Run phase2 or phase3 to put the companion functions on the MATLAB path.
    here = fileparts(mfilename('fullpath'));
    R = load(fullfile(here,'room_A.txt'));
    P = struct('Fa',192000,'fs',16000,'fp',7200,'OSR',12,'BA',14, ...
        'BD',14,'N',1024,'GA',1,'GD',1,'p',0,'M',32000,'D',1600);
    [P.aa,P.order] = design_lowpass('ellip',P.fp,P.fs-P.fp,P.Fa);
    P.rec = P.aa;
    assert(P.order==5);
    stream = RandStream('mt19937ar','Seed',0);
    x = randn(stream,P.M,1);
    x = x*(0.25/sqrt(mean(x.^2)));
    rawRoom = room_grid(R(:,1),R(:,2),P.Fa);
    L = P; L.BA = Inf; L.BD = Inf;
    unscaled = sound_system(x,rawRoom,[],0,L);
    P.scale = 10^(-6/20)*norm(x)/norm(unscaled);
    hc = rawRoom*P.scale;
    P.GD = agc_gain(x,P.p);
    [~,~,mic] = sound_system(x,hc,[],0,P);
    P.GA = agc_gain(mic,P.p);
    [d,xq] = sound_system(x,hc,[],0,P);
    cal = table(P.scale,P.GD,P.GA,20*log10(norm(x)/norm(P.scale*unscaled)), ...
        20*log10(norm(x)/norm(d)),20*log10(norm(xq)/norm(d)), ...
        'VariableNames',{'Room_scale','GD','GA','ERL_linear_dB', ...
        'ERL_quantised_dB','ERL_DAC_reference_dB'});
    assert(abs(cal.ERL_quantised_dB-6)<0.01);
end

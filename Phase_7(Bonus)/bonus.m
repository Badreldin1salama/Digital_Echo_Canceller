%% B1-B9. Offline by default. No microphone, playback or hardware feedback.
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
for phase=0:6, addpath(fullfile(root,sprintf('Phase_%d',phase))); end
addpath(folder);
[P,~]=echo_baseline();
[xA,sB]=echo_voices(P);
fs=P.fs; N=P.N;
channels=readmatrix(fullfile(root,'Phase_3','Q25_channel.csv'));
ha=channels(1:N,3); hb=channels(1:N,4);
near=adc_model(sB,P.OSR,P.aa,Inf,1);
rng(707,'twister');
burst=randn(3*fs,1);
stim=[zeros(fs,1);0.3*burst/max(abs(burst));zeros(fs,1);xA(1:10*fs)];
% Synthetic check with exactly 1300 samples of buffer delay.
mic=[zeros(1300,1);filter(ha,1,[stim;zeros(fs,1)])];
mic=mic+0.0004*randn(size(mic));
sim=room_test(stim,mic,fs,folder,'Sim',NaN);
assert(abs(sim.peak-1300-26)<=2 && sim.erle>10);
local=fullfile(folder,'local');
if isfile(fullfile(local,'capture.mat'))
    rec=load(fullfile(local,'capture.mat'));
    assert(rec.fs==fs);
    realTest=room_test(rec.x,rec.d,fs,local,'Laptop',sim.erle);
    if isfile(fullfile(local,'live.mat'))
        live=load(fullfile(local,'live.mat'));
        fprintf('B9 live: %d underruns, %d overruns, max processing %.3f ms\n', ...
            sum(live.under),sum(live.over),max(live.ms));
    end
end
extensions(ha,hb,near,fs,folder);
disp('B1-B5 hardware results require local/capture.mat. B9 hardware uses live_bonus.');


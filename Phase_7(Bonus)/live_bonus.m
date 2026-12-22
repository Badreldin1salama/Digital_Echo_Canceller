function live_bonus(device,mode)
% Audio Toolbox, full-duplex device at 16 kHz. Explicit invocation only.
% live_bonus('your duplex device','capture') then bonus then 'live'.
assert(nargin==2 && ~isempty(device) && any(strcmp(mode,{'capture','live'})));
folder=fileparts(mfilename('fullpath')); root=fileparts(folder);
for k=0:6, addpath(fullfile(root,sprintf('Phase_%d',k))); end
out=fullfile(folder,'local'); if ~isfolder(out), mkdir(out); end
[P,~]=echo_baseline(); fs=P.fs; L=fs/100;
live=strcmp(mode,'live');
if live
    model=load(fullfile(out,'model.mat'));
    h=[zeros(model.result.bulk,1);model.result.h];
    history=zeros(numel(h)-1,1);
end
[xA,~]=echo_voices(P);
rng(707,'twister'); v=randn(3*fs,1);
x=[zeros(fs,1);0.3*v/max(abs(v));zeros(fs,1);xA(1:10*fs)];
play=[x;zeros(fs,1)]; d=zeros(size(play)); e=d;
n=numel(play)/L; over=zeros(n,1); under=over; ms=over;
file=fullfile(out,[mode '.mat']);
assert(~isfile(file),'Archive the previous local MAT file first.');
io=audioPlayerRecorder('Device',device,'SampleRate',fs,'PlayerChannelMapping',1,'RecorderChannelMapping',1);
cleanup=onCleanup(@() release(io));
% Never feed captured or cancelled samples back to the speaker.
for j=1:n
    ix=(j-1)*L+(1:L);
    [frame,under(j),over(j)]=io(play(ix));
    d(ix)=frame;
    if live
        start=tic;
        [e(ix),history]=cancel_frame(play(ix),frame,h,history);
        ms(j)=1000*toc(start);
    end
end
clear cleanup
if any(over) || any(under)
    error('Dropped audio samples. Check buffer size and device load, then repeat.');
end
save(file,'x','d','e','fs','device','under','over','ms');
if live
    idx=5*fs+model.result.bulk+(1:10*fs);
    assert(idx(end)<=numel(d),'Capture tail too short for latency.');
    fprintf('B9 live speech ERLE %.2f dB, max frame computation %.3f ms\n', ...
        20*log10(norm(d(idx))/norm(e(idx))),max(ms));
    audiowrite(fullfile(out,'live_out.wav'),e/max(1,max(abs(e))),fs);
end
end

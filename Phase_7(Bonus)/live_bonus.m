function live_bonus(device,mode)
% Windows DirectSound, Realtek input and output at 16 kHz. Explicit invocation only.
% live_bonus('Realtek','capture') then bonus then 'live'.
assert(strcmpi(device,'Realtek') && nargin==2 && ~isempty(device) && any(strcmp(mode,{'capture','live'})));
folder=fileparts(mfilename('fullpath')); root=fileparts(folder);
for k=0:6, addpath(fullfile(root,sprintf('Phase_%d',k))); end
out=fullfile(folder,'local'); if ~isfolder(out), mkdir(out); end
[P,~]=echo_baseline(); fs=P.fs; L=fs/100;
live=strcmp(mode,'live');
if live
    model=load(fullfile(out,'model.mat'));
    state.h=model.result.h; state.bulk=model.result.bulk;
    state.margin=model.result.peak-state.bulk;
    state.history=zeros(numel(state.h)-1,1);
end
[xA,~]=echo_voices(P);
rng(707,'twister'); v=randn(3*fs,1);
x=[zeros(fs,1);0.3*v/max(abs(v));zeros(fs,1);xA(1:10*fs)];
playback=[x;zeros(fs,1)]; d=zeros(size(playback)); e=d;
n=numel(playback)/L; over=zeros(n,1); under=over; ms=over;
file=fullfile(out,[mode '.mat']);
assert(~isfile(file),'Archive the previous local MAT file first.');
% Windows shared audio. Check physical endpoints before recording.
cards=audiodevinfo;
disp({cards.input.Name}); disp({cards.output.Name});
mic=find(contains({cards.input.Name},'Realtek','IgnoreCase',true) & ...
    contains({cards.input.Name},'Mic','IgnoreCase',true),1);
spk=find(contains({cards.output.Name},'Realtek','IgnoreCase',true) & ...
    contains({cards.output.Name},'Speaker','IgnoreCase',true),1);
assert(~isempty(mic)&&~isempty(spk),'No built-in Realtek pair found.');
rec=audiorecorder(fs,16,1,cards.input(mic).ID);
player=audioplayer(x,fs,16,cards.output(spk).ID);
cleanup=onCleanup(@() stop_audio(rec,player));
record(rec,16); play(player); j=0; clock=tic;
while j<n
    available=rec.TotalSamples;
    if available>=(j+1)*L
        data=getaudiodata(rec);
        while (j+1)*L<=numel(data) && j<n
            j=j+1; ix=(j-1)*L+(1:L); d(ix)=data(ix);
            if live
                start=tic;
                [e(ix),state]=stream_step(playback,d,ix,state,fs);
                ms(j)=1000*toc(start);
            end
        end
    else
        if toc(clock)>19, error('Incomplete microphone capture.'); end
        pause(0.002);
    end
end
clear cleanup
under(:)=NaN; over(:)=NaN; % shared audio API has no dropout counters
save(file,'x','d','e','fs','device','under','over','ms');
if live
    idx=5*fs+state.bulk+(1:10*fs);
    assert(idx(end)<=numel(d),'Capture tail too short for latency.');
    fprintf('B9 live speech ERLE %.2f dB, max frame computation %.3f ms\n', ...
        20*log10(norm(d(idx))/norm(e(idx))),max(ms));
    audiowrite(fullfile(out,'live_out.wav'),e/max(1,max(abs(e))),fs);
end
end

function stop_audio(rec,player)
stop(player); stop(rec);
end

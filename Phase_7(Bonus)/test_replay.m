% Compare original fixed latency to causal tracking on the same live trial.
r=load('local/live.mat'); a=load('local/model.mat'); fs=r.fs;
state.h=a.result.h; state.bulk=a.result.bulk; state.margin=a.result.peak-state.bulk;
state.history=zeros(numel(state.h)-1,1);
x=[r.x;zeros(fs,1)]; y=zeros(size(x)); L=fs/100; times=zeros(numel(x)/L,1);
for j=1:numel(times)
    ix=(j-1)*L+(1:L); tick=tic;
    [y(ix),state]=stream_step(x,r.d,ix,state,fs);
    times(j)=1000*toc(tick);
end
ix=5*fs+state.bulk+(1:10*fs);
before=20*log10(norm(r.d(ix))/norm(r.e(ix)));
after=20*log10(norm(r.d(ix))/norm(y(ix)));
disp([a.result.bulk state.bulk before after max(times) times(301)]);
writetable(array2table([a.result.bulk state.bulk before after max(r.ms) max(times) times(301)], ...
    'VariableNames',{'Training_bulk','Trial_bulk','Fixed_ERLE_dB','Replay_ERLE_dB','Live_max_ms','Replay_max_ms','Delay_update_ms'}),'local/B9_replay.csv');

function [e,state]=stream_step(x,d,ix,state,fs)
% Only completed frames enter the delay measurement. No future mic samples.
if ix(1)==3*fs+1
    n=2^nextpow2(4*fs);
    c=real(ifft(fft(d(1:3*fs),n).*conj(fft(x(fs+(1:fs)),n))));
    [~,peak]=max(abs(c(fs+1:2*fs)));
    state.bulk=max(0,peak-1-state.margin);
    state.history=x(ix(1)-state.bulk-numel(state.h)+1:ix(1)-state.bulk-1);
end
src=ix-state.bulk; u=zeros(numel(ix),1);
u(src>0)=x(src(src>0));
if ix(1)>3*fs && ix(end)<=4*fs
    [state.h,state.history,e]=nlms_frame(u,d(ix),state.h,state.history,0.55);
else
    [e,state.history]=cancel_frame(u,d(ix),state.h,state.history);
end
end

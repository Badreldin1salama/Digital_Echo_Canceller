function result=room_test(x,d,fs,out,tag,baseline)
% B1: matched filter using only the known white burst.
x=x(:); d=d(:); tr=fs+(1:3*fs); speech=5*fs+(1:10*fs);
burst=x(tr); nfft=2^nextpow2(numel(d)+numel(burst));
c=real(ifft(fft(d,nfft).*conj(fft(burst,nfft))));
[pk,i]=max(abs(c(fs+1:end-numel(x)+1)));
result.peak=i-1;
assert(pk/(norm(burst)*norm(d(tr+result.peak)))>0.025,'No reliable burst. Check playback and input.');
margin=round(0.002*fs); bulk=max(0,result.peak-margin);
aligned=d(bulk+(1:numel(x)));
ns=[256;1024;2048]; erle=zeros(3,1); t60=NaN;
for j=1:3
    h=ls_channel(burst,aligned(tr),ns(j),0);
    e=aligned-filter(h,1,x);
    erle(j)=20*log10(norm(aligned(speech))/norm(e(speech)));
    if j==2, h0=h; residual=e; end
end
result.erle=erle(2); result.h=h0; result.bulk=bulk;
[~,direct]=max(abs(h0)); t=(0:1023)'/fs*1000;
edc=flipud(cumsum(flipud(h0.^2))); edc=10*log10(edc/edc(1)+eps);
sel=edc<=-5 & edc>=-25 & t>=t(direct) & t<0.9*t(end);
if nnz(sel)>20 && min(edc(sel))<-24
    fit=polyfit(t(sel),edc(sel),1); t60=-60/fit(1);
end
F=65536; f=(0:F/2)'*fs/F; H=fft(h0,F);
mag=10*log10(movmean(abs(H(1:numel(f))).^2,401)+eps);
[~,center]=max(mag); keep=mag>=max(mag)-20;
lo=find(~keep(1:center),1,'last'); if isempty(lo), lo=0; end
hi=find(~keep(center:end),1); if isempty(hi), hi=numel(f)-center+2; end
band=[f(lo+1) f(center+hi-2)];
fig=echo_figure([tag ' B2'],720); tiledlayout(3,1);
nexttile; plot(t,h0); xline(t(direct),'r:'); ylabel('Amplitude'); xlabel('Time (ms)'); grid on
title([tag ' | Aligned impulse response, strongest arrival marked']);
nexttile; plot(t,edc); yline(-5,':'); yline(-25,':'); ylabel('Energy (dB)'); xlabel('Time (ms)'); grid on
nexttile; plot(f,mag-max(mag)); xline(band(1),':'); xline(band(2),':'); ylabel('Relative gain (dB)'); xlabel('Frequency (Hz)'); grid on
echo_export(fig,out,[tag '_B2']);
% B4: include removed I/O latency in the simulated feedback delay.
D=1600+bulk; F=2^nextpow2(256*(D+1024)); H=fft(h0,F);
f=(0:F/2)'*fs/F; loop=H(1:numel(f)).*exp(-2i*pi*f*D/fs);
k=find(imag(loop(1:end-1)).*imag(loop(2:end))<=0 & real(loop(1:end-1))>0);
p=imag(loop(k))./(imag(loop(k))-imag(loop(k+1))+eps);
[peak,m]=max(real(loop(k)).*(1-p)+real(loop(k+1)).*p);
fc=f(k(m))+p(m)*fs/F; gc=1/peak;
rng(704); v=0.001*randn(12*fs,1);
g=gc*10^(6/20);
[~,~,raw]=closed_loop(zeros(size(v)),v,h0,0,g,D,1,1,1);
[flag,tones]=run_detector(raw,fs/10,fs); j=find(flag,1);
detect=NaN; tone=NaN; guarded=raw;
if ~isempty(j)
    detect=j/10; tone=tones(j);
    % Replaying the same excitation with causal 12 dB loss after detection.
    fb=[raw(1:j*fs/10);zeros(numel(raw)-j*fs/10,1)];
    for n=j*fs/10+1:D:numel(v)
        ix=n:min(n+D-1,numel(v)); past=max(1,n-1023):ix(end);
        src=past-D; u=zeros(numel(src),1); valid=src>=1;
        u(valid)=g*fb(src(valid)); z=filter(h0,1,max(-1,min(1,u)));
        guarded(ix)=max(-1,min(1,z(end-numel(ix)+1:end)+v(ix)));
        fb(ix)=guarded(ix)*10^(-12/20);
    end
end
level=@(z) 10*log10(mean(z(end-fs+1:end).^2)+eps);
stats=[result.peak bulk result.peak-bulk direct-1 t60 band erle(2) baseline gc fc detect tone level(raw) level(guarded)];
writetable(array2table(stats,'VariableNames',{'Peak_lag','Bulk','Margin','Direct_proxy','T60_ms','Low_Hz','High_Hz','ERLE_dB','Sim_reference_dB','Critical_gain','Mode_Hz','Detection_s','Detected_Hz','Raw_dB','Guarded_dB'}),fullfile(out,[tag '_B1_B4.csv']));
writetable(table(ns,erle,'VariableNames',{'Taps','Speech_ERLE_dB'}),fullfile(out,[tag '_B5.csv']));
if strcmp(tag,'Laptop')
    save(fullfile(out,'model.mat'),'result','fs');
    scale=max([1;abs(x);abs(aligned);abs(residual)]);
    audiowrite(fullfile(out,'far.wav'),x/scale,fs);
    audiowrite(fullfile(out,'mic.wav'),aligned/scale,fs);
    audiowrite(fullfile(out,'out.wav'),residual/scale,fs);
end
end

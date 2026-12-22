function [howl,f0,state,m] = howl_detect(frame,state,fs)
if nargin<2||isempty(state)
    state=struct('prev_f',NaN,'prev_a',NaN,'streak',0,'latched',false,'gstreak',0);
end
th=struct('frac',0.80,'rms',1e-3,'df',3,'K',4,'grow',0.5,'loud_dB',-15, ...
          'lvl_dB',-10,'KL',2);   % starting values, tuned with Q52 data
x=frame(:); n=numel(x); rms_v=sqrt(mean(x.^2)); lv=20*log10(rms_v+eps);
nfft=4096; w=hann(n,'periodic');
Pw=abs(fft((x-mean(x)).*w,nfft)).^2; Pw=Pw(1:nfft/2+1);
[pk,k]=max(Pw); dk=0;
if k>1 && k<numel(Pw)                       % parabolic interpolation of the peak (log power)
    a1=log(Pw(k-1)+eps); b1=log(pk+eps); c1=log(Pw(k+1)+eps);
    dk=0.5*(a1-c1)/(a1-2*b1+c1);
end
f0=(k-1+dk)*fs/nfft;
band=max(1,k-8):min(numel(Pw),k+8);
frac=sum(Pw(band))/(sum(Pw)+eps);
amp=10*log10(sum(Pw(band))+eps);

% path 1: stable tone
stable=~isnan(state.prev_f) && abs(f0-state.prev_f)<th.df;
rising=~isnan(state.prev_a) && (amp-state.prev_a)>th.grow;   % dB per 100 ms frame
loud=lv>th.loud_dB;
if frac>th.frac && rms_v>th.rms && stable && (rising || loud)
    state.streak=state.streak+1;
else
    state.streak=0;
end
if frac>th.frac, state.prev_f=f0; else, state.prev_f=NaN; end
state.prev_a=amp;

% path 2: level far above anything a normal call produces
if lv>th.lvl_dB, state.gstreak=state.gstreak+1; else, state.gstreak=0; end

if state.streak>=th.K || state.gstreak>=th.KL, state.latched=true; end
howl=state.latched;                           % stays true until the caller resets state=[]
m=struct('frac',frac,'rms_dB',lv,'f',f0,'amp_dB',amp);
end
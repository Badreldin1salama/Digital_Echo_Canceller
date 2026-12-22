%% Phase 6 - Closed loop (Q45-Q53)
phase_dir = fileparts(mfilename('fullpath'));
if isempty(phase_dir), phase_dir = pwd; end
root_dir  = fileparts(phase_dir);
addpath(genpath(root_dir));
[P,hc_A,x_cal]=echo_baseline();
fs=P.fs; Fa=P.Fa; N=P.N; D=P.D;
L=P; L.BD=Inf; L.BA=Inf; L.GA=1; L.GD=1;
R_B=load(fullfile(root_dir,'Phase_2','room_B.txt'));
hc_B=P.scale*room_grid(R_B(:,1),R_B(:,2),Fa);
imp=[1;zeros(2*N-1,1)];
hA=sound_system(imp,hc_A,[],0,L);  hB=sound_system(imp,hc_B,[],0,L);
% Same white-input calibration as Q29, including the ADC noise bandwidth.
aaGain=norm(sosfilt(P.aa,[1;zeros(16383,1)]));
sigma_v=0.25*norm(hA)*10^(-30/20)/aaGain;
[xA,sB,~]=echo_voices(P);
rng(29,'twister'); [d_tr,xq_tr]=sound_system(x_cal,hc_A,[],sigma_v,P);
hhat1=ls_channel(xq_tr,d_tr,N,0);                 % baseline estimate (2 s noise)
Nfft=2^16; f=(0:Nfft/2)'*fs/Nfft;

%% Q47 - toy loop
ht=[0 .7 0 -.5 .3]; Dt=8;
pol=@(g) roots([1 zeros(1,8) -.7*g 0 .5*g -.3*g]);
gct=fzero(@(g) max(abs(pol(g)))-1,[0.3 3]);
w=linspace(1e-4,pi,2^17)'; lp=polyval(fliplr(ht),exp(-1j*w)).*exp(-1j*w*Dt);
kk=find(imag(lp(1:end-1)).*imag(lp(2:end))<0 & real(lp(1:end-1))>0);
uu=imag(lp(kk))./(imag(lp(kk))-imag(lp(kk+1)));
re=real(lp(kk)).*(1-uu)+real(lp(kk+1)).*uu; wk=w(kk).*(1-uu)+w(kk+1).*uu;
[rmax,ii]=max(re); gct_f=1/rmax; w_h=wk(ii);
pc=pol(gct); [~,jj]=max(abs(pc));
fprintf('Q47: gcrit poles %.4f | freq. response %.4f | critical pole angle %.4f rad | crossing %.4f rad\n', ...
    gct,gct_f,abs(angle(pc(jj))),w_h);
fig=echo_figure('Q47 - toy loop poles',420); tiledlayout(1,3); cc=exp(1j*linspace(0,2*pi,400));
growth=zeros(3,3); row=0;
for c=[0.6 1 1.4]
    % Impulse response of the unclipped recursion. Estimate the envelope
    % slope after the faster modes decay, averaging over many cycles.
    den=[1 zeros(1,Dt-1) -c*gct*ht];
    sim=filter(1,den,[1;zeros(1599,1)]);
    fit=polyfit((801:1600)',log(movmax(abs(sim(801:end)),15)),1);
    row=row+1;
    growth(row,:)=[c max(abs(roots(den))) exp(fit(1))];
    nexttile; p=pol(c*gct); plot(real(cc),imag(cc),'k:'); hold on; plot(real(p),imag(p),'x','LineWidth',1.5);
    axis equal; grid on; xlabel('Real'); ylabel('Imag'); title(sprintf('g = %.1f g_{crit}, max|p| = %.4f',c,max(abs(p))));
end
assert(max(abs(growth(:,2)-growth(:,3)))<0.001,'Q47 growth mismatch');
writetable(array2table(growth,'VariableNames',{'Gain_ratio','Pole_radius','Measured_factor'}),fullfile(phase_dir,'Q47_growth.csv'));
echo_export(fig,phase_dir,'Q47_poles');

%% Q45 - room A: |H|, peak, exact gcrit, howl frequency
HA=fft(hA,Nfft); HA=HA(1:Nfft/2+1); [Hmax,ip]=max(abs(HA));
[gc,fm,effLag]=critical_mode(hA,D,fs);
fprintf('Q45: peak %.4f (%.2f dB) @ %.1f Hz | mean power %.2f dB | gcrit 1/peak=%.4f, exact=%.4f (%.2f dB) @ %.2f Hz | eff. lag %.0f\n', ...
    Hmax,20*log10(Hmax),f(ip),10*log10(mean(abs(HA).^2)),1/Hmax,gc,20*log10(gc),fm,effLag);
fig=echo_figure('Q45 - |H|',420); plot(f/1e3,20*log10(abs(HA))); hold on
yline(10*log10(mean(abs(HA).^2)),'k--','mean'); plot(f(ip)/1e3,20*log10(Hmax),'ro');
grid on; xlabel('Frequency (kHz)'); ylabel('|H(e^{j\omega})| (dB)'); title('Q45 - baseline room A');
echo_export(fig,phase_dir,'Q45_response');

%% Q46 - loop without canceller/guard
K=10*fs; rng(46,'twister');
sN=sound_system(zeros(K,1),hc_A,[],sigma_v,P);
wd=round(.5*fs); [~,i0]=max(movsum(xA.^2,wd)); seg=xA(max(1,i0-wd+1):i0);
u=zeros(K,1); u(1:numel(seg))=seg;
offs=[-6 -1 1 6]; nb=floor(K/D); tb=((0:nb-1)'+.5)*D/fs; lev=zeros(nb,4); fh=nan(1,4);
for q=1:4
    [~,d]=closed_loop(u,sN,hA,0,gc*10^(offs(q)/20),D,1,1,1);
    lev(:,q)=10*log10(mean(reshape(d(1:nb*D),D,nb).^2)'+1e-20);
    if offs(q)>0, S=abs(fft(d(end-fs+1:end).*hann(fs),2^16)); [~,im]=max(S(1:2^15)); fh(q)=(im-1)*fs/2^16; end
end
fprintf('Q46 howl freq (+1,+6 dB): %.1f, %.1f Hz\n',fh(3),fh(4));
fig=echo_figure('Q46 - levels',420); plot(tb,lev); grid on; xlabel('Time (s)'); ylabel('Level of d[n] (dB)');
legend(arrayfun(@(o) sprintf('%+d dB',o),offs,'UniformOutput',false)); title('Q46 - closed loop, no canceller, no guard');
echo_export(fig,phase_dir,'Q46_levels_vs_gcrit');
tone=exp(-2i*pi*fm*(0:D-1)/fs);
for o=[1 3 6]
    [~,d]=closed_loop(zeros(K,1),sN,hA,0,gc*10^(o/20),D,1,1,Inf);
    md=20*log10(2*abs(tone*reshape(d(1:nb*D),D,nb))'/D+realmin);
    sel=md>-45 & md<-9; pf=polyfit(tb(sel),md(sel),1);
    fprintf('Q46 growth +%d dB: measured %.2f dB/s | predicted %.2f dB/s\n',o,pf(1),o*fs/effLag);
end


[~,d]=closed_loop(zeros(K,1),sN,hA,0,gc*10^(6/20),D,1,1,1);
lv6=10*log10(mean(reshape(d(1:nb*D),D,nb).^2)'+1e-20); k1=find(lv6>-20,1);
if ~isempty(k1)
    seg2=d(max(1,(k1-5)*D+1):k1*D); 
    S2=abs(fft(seg2.*hann(numel(seg2)),2^16)); [~,im]=max(S2(1:2^15));
    fprintf('Q46 +6 dB, frequency during growth: %.1f Hz\n',(im-1)*fs/2^16);
else
    fprintf('Q46 +6 dB: level never exceeded -20 dB before clipping\n');
end

%% Q48 - margin vs training length, and simulation at g = 1, 10
fig=echo_figure('Q48 - margin',460); plot(f/1e3,20*log10(abs(HA)),'k'); hold on
Ks=6*fs; sN6=sN(1:Ks); u6=xA(1:Ks);


for g=[1 10]
    [~,dd]=closed_loop(u6,sN6,hA,0,g,D,1,1,1);
    fprintf('Q48 no canceller g=%2d: last second %.1f dB\n',g,10*log10(mean(dd(end-fs+1:end).^2)+1e-20));
end

% Include the actual Q29 baseline in addition to the length sweep.
for M_N=[P.M/N 2 8 32]
    if M_N==P.M/N
        hh=hhat1;
    else
        rng(480+M_N,'twister'); x=randn(M_N*N,1); x=x*.25/sqrt(mean(x.^2));
        [d,xq]=sound_system(x,hc_A,[],sigma_v,P); hh=ls_channel(xq,d,N,0);
    end
    E=fft(hA-[hh;zeros(numel(hA)-N,1)],Nfft); E=E(1:Nfft/2+1); plot(f/1e3,20*log10(abs(E)));
    gcw=1/max(abs(E)); % Conservative bound for the training sweep
    mis=20*log10(norm(hA-[hh;zeros(numel(hA)-N,1)])/norm(hA));
    fprintf('Q48 M=%gN: mis %.1f dB | max|E| %.4f | gcrit %.2f | gain %.1f dB\n',M_N,mis,max(abs(E)),1/max(abs(E)),20*log10(Hmax/max(abs(E))));
    for g=[1 10 0.8*gcw 1.3*gcw]
        [~,dd]=closed_loop(u6,sN6,hA,hh,g,D,1,1,1);
        fprintf('     g=%5.2f: level of last second %.1f dB\n',g,10*log10(mean(dd(end-fs+1:end).^2)+1e-20));
    end
end
grid on; xlabel('Frequency (kHz)'); ylabel('dB'); legend('|H|','Baseline residual','M=2N','M=8N','M=32N');
echo_export(fig,phase_dir,'Q48_margin_vs_training');

%% Q49 - stale estimate and room change at 4 s, g = 1
HB=fft(hB,Nfft); HB=HB(1:Nfft/2+1); hpad=[hhat1;zeros(numel(hB)-N,1)];
ES=fft(hB-hpad,Nfft); ES=ES(1:Nfft/2+1);
[gc_s,fm_s]=critical_mode(hB-hpad,D,fs);
fprintf('Q49: max|Hb| %.4f | max|Hb-Ha| %.4f | gcrit(stale) %.3f @ %.1f Hz\n',max(abs(HB)),max(abs(ES)),gc_s,fm_s);
K49=12*fs; rng(49,'twister'); s49=sound_system(zeros(K49,1),hc_A,[],sigma_v,P);
st=call_sim(xA(1:K49),s49,{hA,hB},4*fs,hhat1,1,D,@(k,st) struct());
lv=10*log10(mean(reshape(st.d,D,[]).^2)'+1e-20); t49=((1:numel(lv))'-.5)*D/fs;
on=find(t49>4 & lv>max(lv(t49<4))+10,1);
S=abs(fft(st.d(end-fs+1:end).*hann(fs),2^16)); [~,im]=max(S(1:2^15));
fprintf('Q49: howl starts at about %.1f s, frequency %.1f Hz\n',t49(on),(im-1)*fs/2^16);
fig=echo_figure('Q49 - room change',420); plot(t49,lv); xline(4,'k:','room change'); grid on;
xlabel('Time (s)'); ylabel('Level of d[n] (dB)'); title('Q49 - stale canceller, g = 1');
echo_export(fig,phase_dir,'Q49_room_change');

%% Q50 - notch: f0 = 1 kHz, r = 0.90 and 0.98
f0=1000; rs=[0.90 0.98]; Nf=2^16; fz=(0:Nf/2)'*fs/Nf;
fig=echo_figure('Q50 - notch',760); tiledlayout(3,2);
for q=1:2
    r=rs(q); [b,a]=notch_filter(f0,r,fs);
    nexttile(q); zplane(b,a); title(sprintf('Poles and zeros, r = %.2f',r));
    Hn=abs(freqz(b,a,fz,fs));
    nexttile(2+q); plot(fz,20*log10(Hn+1e-12)); grid on; xlim([0 4000]); ylim([-60 5]);
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); title('Magnitude response');
    nexttile(4+q); stem(0:399,filter(b,a,[1;zeros(399,1)]),'.'); grid on;
    xlabel('n'); ylabel('h[n]'); title('Impulse response');
    ii=find(Hn<1/sqrt(2)); bw=fz(ii(end))-fz(ii(1));
    fprintf('Q50 r=%.2f: measured -3 dB bandwidth %.1f Hz | formula fs(1-r)/pi = %.1f Hz | gain at DC %.4f, at fs/2 %.4f\n', ...
        r,bw,fs*(1-r)/pi,Hn(1),Hn(end));
end
echo_export(fig,phase_dir,'Q50_notch');
[bu,au]=notch_filter(f0,1.02,fs); hu=filter(bu,au,[1;zeros(399,1)]);
fprintf('Q50 r=1.02: pole radius %.2f, |h[399]| = %.1f (grows like r^n)\n',1.02,abs(hu(end)));

%% Q51 - notches in the loop (no canceller), each at the strongest remaining mode
nmax=8; bc=1; ac=1; maxg=zeros(nmax+1,1); fn=zeros(nmax,1);
BC=cell(nmax+1,1); AC=BC; BC{1}=1; AC{1}=1;
% Recheck phase after each added notch, including its own group delay.
for k=1:nmax+1
    [modesHz,modeGain]=loop_modes(hA,D,fs,bc,ac);
    [peak,im]=max(modeGain);
    maxg(k)=-20*log10(peak);
    if k>nmax, break; end
    fn(k)=modesHz(im);
    [b1,a1]=notch_filter(fn(k),0.98,fs); bc=conv(bc,b1); ac=conv(ac,a1);
    BC{k+1}=bc; AC{k+1}=ac;
end
rel=maxg-maxg(1);
fprintf('Q51 gain vs gcrit (dB) for 0..8 notches: %s\n',mat2str(round(rel',2)));
fprintf('Q51 notch frequencies (Hz): %s\n',mat2str(round(fn',1)));
writetable(table((0:nmax)',rel,[NaN;fn],'VariableNames',{'Num_Notches','Gain_vs_gcrit_dB','Added_notch_Hz'}),fullfile(phase_dir,'Q51_notches.csv'));
fig=echo_figure('Q51 - notches',420); plot(0:nmax,rel,'o-'); yline(2,'r--','+2 dB'); grid on;
xlabel('Number of notches'); ylabel('Max stable gain relative to g_{crit} (dB)'); title('Q51 - loop without canceller');
echo_export(fig,phase_dir,'Q51_notches');
g2=gc*10^(2/20); nneed=find(rel>=2,1)-1;
if isempty(nneed), disp('Q51: +2 dB is not reachable with 8 notches');
else
    fprintf('Q51: notches needed for +2 dB: %d\n',nneed);
    for n=unique(max([nneed-1 nneed],0))
        [~,d]=closed_loop(u,sN,hA,0,g2,D,BC{n+1},AC{n+1},1);
        fprintf('Q51: %d notches, g = gcrit + 2 dB -> last second %.1f dB\n',n,10*log10(mean(d(end-fs+1:end).^2)+1e-20));
    end
end
%% Q52 - detector statistics, false alarms, detection delay
% Recompute so changes to recordings and converter settings cannot use stale data.
[xAf,sBf,sNf]=voices_full(P,sigma_v);
Kv=min([numel(xAf) numel(sBf) numel(sNf)]); xAf=xAf(1:Kv); sBf=sBf(1:Kv); sNf=sNf(1:Kv); Zv=zeros(Kv,1);
gA=gc*10^(-3/20);
cases={'far-end only, no canceller',    xAf,sNf,0,    gA;
       'near-end only, no canceller',   Zv, sBf,0,    gA;
       'alternating talk, no canceller',xAf,sBf,0,    gA;
       'double talk, canceller, g=1',   xAf,circshift(sBf,90*fs),hhat1,1;
       'far-end only, canceller, g=1',  xAf,sNf,hhat1,1};
nfa=0; secs=0;
[~,~,nf,~,nl]=run_detector(sNf,D,fs);
stats52=feature_summary('Noise only',nf,nl);
howlFrac=[]; howlLevel=[];
for q=1:size(cases,1)
    [~,~,e]=closed_loop(cases{q,2},cases{q,3},hA,cases{q,4},cases{q,5},D,1,1,1);
    [flag,~,frc,stk,rmsdB]=run_detector(e,D,fs);
    stats52=[stats52;feature_summary(cases{q,1},frc,rmsdB)];
    na=sum(diff([0;flag])==1); nfa=nfa+na; secs=secs+numel(frc)*D/fs;
    v=sort(frc); p=v(max(1,ceil([.5 .95 .99 .999 1]*numel(v)))); tonal=frc>0.8;
    fprintf('Q52 %-32s | %4.0f s | frac 50/95/99/99.9/max: %.2f %.2f %.2f %.2f %.2f | max streak %d | loudest tonal frame %.1f dB | false alarms %d\n', ...
        cases{q,1},numel(frc)*D/fs,p,max(stk),max([rmsdB(tonal);-Inf]),na);
end
fprintf('Q52 total: %.0f s of calls without howling, %d false alarms\n',secs,nfa);

[fmod,gmod]=loop_modes(hA,D,fs); [gs,io]=sort(gmod,'descend'); nm=min(5,numel(gs));
fprintf('Q52 loop modes (Hz): %s | dB below the strongest: %s\n',mat2str(round(fmod(io(1:nm))',1)),mat2str(round(20*log10(gs(1:nm)'/gs(1)),2)));
dBs=[1 2 3 4 6 8]; reg=[20 100]; Kh=10*fs; nbh=floor(Kh/D); wd=round(.5*fs);
tn=exp(-2i*pi*fm*(0:D-1)/fs); res=[];
for ib=1:2
    rg=xAf(reg(ib)*fs+(1:10*fs)); [~,i0]=max(movsum(rg.^2,wd)); bst=rg(max(1,i0-wd+1):i0);
    for ig=1:numel(dBs)
        uh=zeros(Kh,1); uh(1:numel(bst))=bst;
        sn=sNf(((ib-1)*6+ig-1)*Kh+(1:Kh));
        [~,~,e]=closed_loop(uh,sn,hA,0,gc*10^(dBs(ig)/20),D,1,1,1);
        [flag,f0s,frac52,~,rmsdB]=run_detector(e,D,fs);
        amp=20*log10(2*abs(tn*reshape(e(1:nbh*D),D,nbh))'/D+realmin);
        jon=find((1:nbh)'>6 & amp>-50,1); jdet=find(flag,1);
        if ~isempty(jon)
            howlFrac=[howlFrac;frac52(jon:end)];
            howlLevel=[howlLevel;rmsdB(jon:end)];
        end
        unst=fmod(gmod*gc*10^(dBs(ig)/20)>1);
        if isempty(jdet), res(end+1,:)=[dBs(ig) NaN NaN NaN NaN NaN numel(unst)];
        else
            dly=NaN; if ~isempty(jon), dly=(jdet-jon)*D/fs; end
            res(end+1,:)=[dBs(ig) dly f0s(jdet) rmsdB(jdet) jdet*D/fs double(min(abs(f0s(jdet)-unst))<15) numel(unst)];
        end
    end
end
stats52=[stats52;feature_summary('Unstable after onset',howlFrac,howlLevel)];
writetable(stats52,fullfile(phase_dir,'Q52_features.csv'));
writetable(array2table(res,'VariableNames',{'excess_dB','delay_s','f_detect_Hz','level_dB','t_detect_s','at_unstable_mode','n_unstable'}),fullfile(phase_dir,'Q52_onsets.csv'));
det=~isnan(res(:,3)); ok=res(:,6)==1; dl=res(ok & ~isnan(res(:,2)),2);
fprintf('Q52 howl onsets: %d | detected: %d (at an unstable mode: %d) | missed: %d\n',size(res,1),sum(det),sum(ok),sum(~det));
if ~isempty(dl), fprintf('Q52 delay min %.1f, median %.1f, max %.1f s\n',min(dl),median(dl),max(dl)); end

%% Q52 figure - feature distributions and detection delays
writetable(array2table(res,'VariableNames', ...
    {'excess_dB','delay_s','f_detect_Hz','level_dB','t_detect_s','at_unstable_mode','n_unstable'}), ...
    fullfile(phase_dir,'Q52_detection.csv'));

fr_sp=[]; lv_sp=[]; fr_nz=[]; lv_nz=[]; fr_hw=[]; lv_hw=[];
for q=1:size(cases,1)
    [~,~,e]=closed_loop(cases{q,2},cases{q,3},hA,cases{q,4},cases{q,5},D,1,1,1);
    [~,~,frc,~,rmsdB]=run_detector(e,D,fs);
    if q==5
        fr_nz=frc; lv_nz=rmsdB;
    else
        fr_sp=[fr_sp;frc]; lv_sp=[lv_sp;rmsdB];
    end
end

for ib=1:2
    rg=xAf(reg(ib)*fs+(1:10*fs));
    [~,i0]=max(movsum(rg.^2,wd));
    bst=rg(max(1,i0-wd+1):i0);
    for ig=1:numel(dBs)
        uh=zeros(Kh,1); uh(1:numel(bst))=bst;
        sn=sNf(((ib-1)*6+ig-1)*Kh+(1:Kh));
        [~,~,e]=closed_loop(uh,sn,hA,0,gc*10^(dBs(ig)/20),D,1,1,1);
        [~,~,frc,~,rmsdB]=run_detector(e,D,fs);
        amp=20*log10(2*abs(tn*reshape(e(1:nbh*D),D,nbh))'/D+realmin);
        jon=find((1:nbh)'>6 & amp>-50,1);
        if ~isempty(jon)
            fr_hw=[fr_hw;frc(jon:end)];
            lv_hw=[lv_hw;rmsdB(jon:end)];
        end
    end
end

fig=echo_figure('Q52 - detector features',460); tiledlayout(1,3);
nexttile; hold on; eg=0:.05:1;
histogram(fr_nz,eg,'Normalization','probability');
histogram(fr_sp,eg,'Normalization','probability');
histogram(fr_hw,eg,'Normalization','probability');
xline(0.8,'k--','threshold 0.8'); grid on;
xlabel('frac: power within \pm31 Hz of the peak'); ylabel('Fraction of frames');
legend('noise (residual)','speech calls','howling','Location','north'); title('Tonality');

nexttile; hold on; eg=-100:2:10;
histogram(lv_nz,eg,'Normalization','probability');
histogram(lv_sp,eg,'Normalization','probability');
histogram(lv_hw,eg,'Normalization','probability');
xline(-10,'k--','-10 dB'); grid on;
xlabel('Frame level of e[n] (dB)'); title('Level');

nexttile; plot(res(1:6,1),res(1:6,2),'o-',res(7:12,1),res(7:12,2),'s-'); grid on;
xlabel('Excess over g_{crit} (dB)'); ylabel('Detection delay (s)');
legend('excerpt 1','excerpt 2'); title('Detection delay');

echo_export(fig,phase_dir,'Q52_features');

%% Q53 - 16 s call, g = 1, four reactions to a detection
K53=16*fs; nb53=K53/D; rng(53,'twister');
par.D=D; par.fs=fs; par.N=N;
nz=randn(2*fs,1); par.noise =nz*0.25/sqrt(mean(nz.^2));
nz=randn(2*fs,1); par.noise2=nz*0.25/sqrt(mean(nz.^2));
sc53=zeros(16*Fa,1); sc53(6*Fa+1:8*Fa)=sB(1:2*Fa);              % near-end talks 6-8 s
s53=sound_system(zeros(K53,1),hc_A,sc53,sigma_v,P);
u53=[zeros(2*fs,1); xA(1:14*fs)];                                % far-end speech from 2 s
modes={'none','notch','loss','retrain'};
names={'no reaction','notch at detected frequency','12 dB loss in send path','mute, retrain 2 s, resume'};
R=cell(4,1); Sg=cell(4,1);
for q=1:4
    R{q}=call_sim(u53,s53,{hA,hB},8*fs,0,1,D,@(k,st) hook53(k,st,modes{q},par));
    Sg{q}=hook53(0,[],modes{q},par);
end
erle_pre=erle_blk(R{1},26,60,D);                                 % far-end single talk, 2.5-6 s
xpre=mean(R{1}.x(25*D+1:60*D).^2);
fprintf('Q53 ERLE before the change (2.5-6 s): %.1f dB (far-end power %.4f)\n',erle_pre,xpre);
tb53=((1:nb53)'-.5)*D/fs;
fig=echo_figure('Q53 - reactions',820); tiledlayout(4,1);
metrics=zeros(4,5);
for q=1:4
    st=R{q}; trec=Inf;
    for j=85:nb53                                                % 0.3 s windows after the change
        ix=(j-3)*D+1:j*D;
        if mean(st.x(ix).^2)>0.1*xpre && erle_blk(st,j-2,j,D)>=erle_pre-3, trec=j*D/fs; break; end
    end
    nfa=sum(Sg{q}.dets(:,1)<=8.0); id=find(Sg{q}.dets(:,1)>8,1);
    tdet=NaN; if ~isempty(id), tdet=Sg{q}.dets(id,1)-8; end
    tfs=sum(abs(st.x)>=0.999)/fs;
    ok=(nfa==0)&&(tfs<0.5)&&(trec-8<=3);
    metrics(q,:)=[nfa tdet tfs trec-8 ok];
    fprintf('Q53 %-28s | false alarms before 8 s: %d | detection %.1f s after change | x at full scale %.2f s | ERLE back after %.1f s | ERLE last 2 s %.1f dB | spec: %d\n', ...
        names{q},nfa,tdet,tfs,trec-8,erle_blk(st,141,160,D),ok);
    nexttile; plot(tb53,10*log10(mean(reshape(st.e(1:nb53*D),D,nb53).^2)'+1e-20),'LineWidth',1.1); hold on
    xline(8,'k:','room change'); if ~isempty(Sg{q}.dets), xline(Sg{q}.dets(:,1),'r--'); end
    grid on; ylim([-90 5]); ylabel('Level of e[n] (dB)'); title(names{q}); if q==4, xlabel('Time (s)'); end
    audioTag=modes{q};
    if strcmp(audioTag,'retrain'), audioTag='retrain_2s'; end
    audiowrite(fullfile(phase_dir,sprintf('Q53_call_%s.wav',audioTag)),0.3*st.r/max(abs(st.r)),fs);
end
results53=array2table(metrics,'VariableNames',{'False_alarms','Detection_s','Full_scale_s','Recovery_s','Pass'});
results53.Mode=modes';
writetable(results53,fullfile(phase_dir,'Q53_results.csv'));
echo_export(fig,phase_dir,'Q53_reactions');

for q=1:4
    st=R{q}; xb=mean(reshape(st.x(1:nb53*D),D,nb53).^2)';
    db_=sum(reshape(st.d(1:nb53*D),D,nb53).^2)'; eb_=sum(reshape(st.e(1:nb53*D),D,nb53).^2)';
    sel=(1:nb53)'>=111 & xb>0.1*xpre;
    fprintf('%-28s ERLE after 11 s, far-end active frames: %.1f dB (%d frames)\n',names{q},10*log10(sum(db_(sel))/sum(eb_(sel))),sum(sel));
end

function [gc,fm,lag]=critical_mode(h,D,fs)
    h=h(:); Nf=2^19; H=fft(h,Nf); H=H(1:Nf/2+1); f=(0:Nf/2)'*fs/Nf;
    lp=H.*exp(-2i*pi*f*D/fs);
    k=find(imag(lp(1:end-1)).*imag(lp(2:end))<0 & real(lp(1:end-1))>0);
    u=imag(lp(k))./(imag(lp(k))-imag(lp(k+1)));
    re=real(lp(k)).*(1-u)+real(lp(k+1)).*u; [~,b]=max(re); j=k(b);
    lagv=(0:numel(h)-1)'+D; Hl=@(fr) sum(h.*exp(-2i*pi*fr*lagv/fs));
    fm=fzero(@(fr) imag(Hl(fr)),[f(j) f(j+1)]); gc=1/real(Hl(fm));
    lag=real(sum(lagv.*h.*exp(-2i*pi*fm*lagv/fs))/Hl(fm));
end
function [fmodes,gm]=loop_modes(h,D,fs,bc,ac)
    Nf=2^19; H=fft(h(:),Nf); H=H(1:Nf/2+1); f=(0:Nf/2)'*fs/Nf;
    if nargin==5, H=H.*freqz(bc,ac,f,fs); end
    lp=H.*exp(-2i*pi*f*D/fs);
    k=find(imag(lp(1:end-1)).*imag(lp(2:end))<0 & real(lp(1:end-1))>0);
    u=imag(lp(k))./(imag(lp(k))-imag(lp(k+1)));
    gm=real(lp(k)).*(1-u)+real(lp(k+1)).*u; fmodes=f(k).*(1-u)+f(k+1).*u;
end
function a = hook53(k,st,mode,par)
persistent S
if k==0, a=S; return; end
D=par.D; fs=par.fs; N=par.N; nTr=20;                     % training = 20 blocks = 2 s
nRt=numel(par.noise2)/D;  % Q53: use the complete two-second burst
if k==1, S=struct('det',[],'nf',[],'bn',1,'an',1,'rt0',0,'done',false,'dets',zeros(0,2)); end
a=struct();
if k<=nTr                                                 % initial burst, send path muted
    a.xforce=par.noise((k-1)*D+(1:D)); a.mute=true; return
end
if k==nTr+1                                               % first estimate, from the burst only
    a.hhat=ls_channel(st.x(1:nTr*D),st.d(1:nTr*D),N,0); a.mute=false; return
end
if S.rt0>0                                                % retraining in progress
    j=k-S.rt0;
    if j<nRt
        a.xforce=par.noise2(j*D+(1:D)); a.mute=true;
    else
        i1=(S.rt0-1)*D+1; i2=(S.rt0+nRt-1)*D;
        a.hhat=fit_ls(st.x(i1:i2),st.d(i1:i2),N,2*N); a.mute=false;
        S.rt0=0; S.det=[];
    end
    return
end
fr=st.e((k-2)*D+(1:D));                                   % e[n] of the last finished block
[howl,f0,S.det]=howl_detect(fr,S.det,fs);
if ~howl, return, end
S.dets(end+1,:)=[(k-1)*D/fs f0]; S.det=[];
switch mode
    case 'notch'
        if numel(S.nf)<4 && (isempty(S.nf)||min(abs(f0-S.nf))>40)
            [b1,a1]=notch_filter(f0,0.98,fs); S.bn=conv(S.bn,b1); S.an=conv(S.an,a1);
            S.nf(end+1)=f0; a.bn=S.bn; a.an=S.an;
        end
    case 'loss'
        if ~S.done, a.bn=10^(-12/20); a.an=1; S.done=true; end
    case 'retrain'
        S.rt0=k; a.mute=true; a.xforce=par.noise2(1:D);
end
end

function h=fit_ls(x,d,N,skip)
% least squares that ignores the first rows, where the echo of earlier samples is still running
X=toeplitz(x,[x(1);zeros(N-1,1)]); h=X(skip+1:end,:)\d(skip+1:end);
end

function v=erle_blk(st,b1,b2,D)
ix=(b1-1)*D+1:b2*D; v=10*log10(sum(st.d(ix).^2)/sum(st.e(ix).^2));
end
function t=feature_summary(label,frac,level)
% Nearest-rank percentiles of the measured detector inputs.
v=sort(frac); w=sort(level); n=numel(v); ix=max(1,ceil([.5 .95 .99]*n));
t=table(string(label),n,v(ix(1)),v(ix(2)),v(ix(3)),w(ix(1)),w(ix(2)),w(ix(3)), ...
    'VariableNames',{'Case','Frames','Frac50','Frac95','Frac99','Level50_dB','Level95_dB','Level99_dB'});
end

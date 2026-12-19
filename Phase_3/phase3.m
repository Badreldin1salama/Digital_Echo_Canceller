%% Phase 3 - Equivalent discrete-time channel (Q24-Q30)
% This script needs both room files and the Phase 1 converter functions.
% No speech recordings are required for these impulse and noise experiments.
out3=fileparts(mfilename('fullpath'));
root3=fileparts(out3);
addpath(out3,fullfile(root3,'Phase_1'),fullfile(root3,'Phase_2'));
[P,hc,xTrain,cal3,R3]=echo_baseline();
fs=P.fs; Fa=P.Fa; N=P.N; M=P.M;
L3=P; L3.BD=Inf; L3.BA=Inf; L3.GA=1; L3.GD=1;
R3B=load(fullfile(root3,'Phase_2','room_B.txt'));
hcB=P.scale*room_grid(R3B(:,1),R3B(:,2),Fa);

%% Q24 - Eq. 2 from the sampled response of each shifted DAC pulse
% With common clocks and LTI blocks each shifted pulse produces htot(t-kTs).
% At t=nTs its contribution is x[k] htot((n-k)Ts). Sum over all k.
% Here x denotes the actual DAC code value. See the results notes for assumptions.
imp3=[1;zeros(2*N-1,1)];
h=sound_system(imp3,hc,[],0,L3);
hB=sound_system(imp3,hcB,[],0,L3);
pulse3=[ones(P.OSR,1);zeros(length(imp3)*P.OSR-P.OSR,1)];
tot3=sosfilt(P.aa,room_conv(sosfilt(P.rec,pulse3),hc));
hs3=tot3(1:P.OSR:numel(pulse3));
assert(norm(hs3-h)/norm(h)<1e-11,'Q24: sampled pulse differs.');

%% Q25 - Measure the impulse response and locate the strongest tap
[~,idx3]=max(abs(h)); n3=(0:numel(h)-1)';
dir3=R3(1,1); peak3=(idx3-1)/fs;
T25=table(dir3*1e3,dir3*fs,idx3-1,idx3,h(idx3),1e3*peak3,1e3*(peak3-dir3), ...
    db3(h(N+1:end),h),'VariableNames',{'Direct_ms','Direct_samples','Peak_n','MATLAB_index', ...
    'Peak_value','Peak_ms','Offset_ms','Tail_after_1024_dB'});
disp(T25); writetable(T25,fullfile(out3,'Q25_peak.csv'));
writetable(table(n3,1000*n3/fs,h,hB,'VariableNames',{'n','Time_ms','h_A','h_B_same_scale'}), ...
    fullfile(out3,'Q25_channel.csv'));
fig3=echo_figure('Q25 - Channel and paths',680);
tl3=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
title(tl3,'Q25    |    Acoustic paths and measured impulse response');
for limit3=[65 5]
    nexttile
    stem(1000*R3(:,1),R3(:,2)*P.scale,'Marker','none','LineWidth',1.05); hold on
    stem(1e3*n3/fs,h,'.','LineWidth',.75,'MarkerSize',6);
    xlim([0 limit3]); grid on; xlabel('Delay (ms)'); ylabel('Gain');
    if limit3==65
        legend('Scaled room paths','h[n]','Location','northeast');
        title('Full room response');
    else
        title(sprintf('Largest tap at n = %d    /    %.4f ms',idx3-1,1000*peak3));
        xline(dir3*1e3,'--','Direct path','LabelHorizontalAlignment','left');
    end
end
echo_export(fig3,out3,'Q25_impulse');

%% Q26 - White-noise comparison. Re-measure h when bypassing the AA filter.
stream3=RandStream('mt19937ar','Seed',26);
test3=randn(stream3,M,1); test3=.25*test3/sqrt(mean(test3.^2));
rel3=zeros(2,1); short3=rel3; max3=rel3;
for k3=1:2
    S3=L3;
    if k3==2, S3.aa=[]; end
    current3=sound_system(imp3,hc,[],0,S3);
    target3=sound_system(test3,hc,[],0,S3);
    err3=target3-filter(current3,1,test3);
    rel3(k3)=db3(err3,target3);
    short3(k3)=db3(target3-filter(current3(1:N),1,test3),target3);
    max3(k3)=max(abs(err3));
end
T26=table(["AA enabled";"AA bypassed"],rel3,short3,max3,'VariableNames', ...
    {'Case','Error_2048_dB','Error_1024_dB','Max_abs_2048'});
disp(T26); writetable(T26,fullfile(out3,'Q26_equivalence.csv'));
assert(all(rel3 < -210),'Q26: converter and FIR outputs do not match.');

%% Q27 - Compare continuous, grid and alias-inclusive frequency responses
Nfft3=8192; f3=(-Nfft3/2+1:Nfft3/2-1)'*(fs/Nfft3);
H3=fftshift(fft(h,Nfft3)); H3=H3(2:end);
exactRoom3=P.scale*path_response(f3,R3(:,1),R3(:,2));
filters3=sos_response3(P.aa,f3,Fa).*sos_response3(P.rec,f3,Fa);
ideal3=sinc(f3/fs).*exp(-1i*pi*f3/fs).*exactRoom3.*filters3;
% Exact grid response before the decimator. The unnormalised hold has OSR samples.
fineLength3=Nfft3*P.OSR;
F3=fft(ones(P.OSR,1),fineLength3);
freqGrid3=(0:fineLength3-1)'*(Fa/fineLength3);
fine3=F3.*fft(hc,fineLength3).*sos_response3(P.rec,freqGrid3,Fa).* ...
    sos_response3(P.aa,freqGrid3,Fa)/P.OSR;
gridBase3=fine3(mod((-Nfft3/2+1:Nfft3/2-1)',fineLength3)+1);
alias3=fftshift(sum(reshape(fine3,Nfft3,P.OSR),2)); alias3=alias3(2:end);
masks3=[true(size(f3)) abs(f3)<=P.fp abs(f3)>P.fp];
errs3=zeros(3,3);
for j3=1:3
    sel3=masks3(:,j3);
    cmp3=[ideal3 gridBase3 alias3];
    for kk=1:3
        errs3(j3,kk)=db3(cmp3(sel3,kk)-H3(sel3),H3(sel3));
    end
end
T27=array2table(errs3,'VariableNames',{'CT_product_dB','Grid_baseband_dB','Grid_all_images_dB'});
T27.Band=["Full";"0 to 7200 Hz";"7200 to 8000 Hz"];
disp(T27); writetable(T27,fullfile(out3,'Q27_errors.csv'));
assert(errs3(1,3)<-190,'Q27: image sum is inconsistent.');
fig3=echo_figure('Q27 - Frequency responses',760);
tl3=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
title(tl3,'Q27    |    Equivalent channel and analog prediction');
nexttile; plot(f3/1e3,mag3(H3),'LineWidth',1); hold on
plot(f3/1e3,mag3(ideal3),'--','LineWidth',.9);
xlim([-8 8]); grid on; xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
legend('DTFT of h[n]','Continuous-time product','NumColumns',2,'Location','south');
nexttile; s3=f3>=0;
plot(f3(s3)/1000,mag3([H3(s3)-ideal3(s3) H3(s3)-gridBase3(s3) H3(s3)-alias3(s3)]),'LineWidth',.85);
xline(7.2,'--','Passband edge','LabelHorizontalAlignment','left','HandleVisibility','off');
xlim([0 8]); ylim([-320 5]); grid on; xlabel('Frequency (kHz)'); ylabel('Absolute error (dB)');
legend('CT product','Grid baseband only','Grid with all images','Location','west');
echo_export(fig3,out3,'Q27_response');

%% Q28 - Zeros of a 40-tap channel for the two-path room
room28=room_grid([0 .001],[1 .7],Fa);
h40=sound_system([1;zeros(39,1)],room28,[],0,L3);
zeros40=roots(h40);
idealZeros=.7^(1/16)*exp(1i*pi*(1:2:31)'/16);
notches=(500:1000:7500)';
nearZeros=zeros(8,1);
for k3=1:8
    [~,iz3]=min(abs(zeros40-idealZeros(k3))); nearZeros(k3)=zeros40(iz3);
end
T28=table(notches,fs*angle(nearZeros)/(2*pi),abs(nearZeros),abs(idealZeros(1:8)), ...
    'VariableNames',{'Ideal_Hz','Nearest_zero_Hz','Measured_radius','Ideal_radius'});
disp(T28); writetable(T28,fullfile(out3,'Q28_notches.csv'));
writetable(table(real(zeros40),imag(zeros40),abs(zeros40),angle(zeros40)*fs/(2*pi), ...
    'VariableNames',{'Real','Imag','Radius','Frequency_Hz'}),fullfile(out3,'Q28_zeros.csv'));
fig3=echo_figure('Q28 - Zeros',565);
tl3=tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
title(tl3,'Q28    |    Two-path room and 40-tap channel');
nexttile; circle3=exp(1i*linspace(0,2*pi,720));
plot(real(circle3),imag(circle3),'k:'); hold on;
plot(real(idealZeros),imag(idealZeros),'o','MarkerSize',8);
plot(real(zeros40),imag(zeros40),'x','MarkerSize',8,'LineWidth',1.6);
axis equal; xlim([-1.35 1.35]); ylim([-1.35 1.35]); grid on;
xlabel('Real part'); ylabel('Imaginary part'); title('Zeros near the unit circle');
legend('Unit circle','Two paths','40 taps','Location','southoutside','NumColumns',3);
nexttile; plot(real(zeros40),imag(zeros40),'x','MarkerSize',8); hold on
plot(real(circle3),imag(circle3),'k:'); grid on; axis equal; axis padded
xlabel('Real part'); ylabel('Imaginary part'); title(sprintf('All %d finite zeros',numel(zeros40)));
echo_export(fig3,out3,'Q28_zeros');

%% Q29 - ERL and microphone noise for a 30 dB output ENR
Lgain=L3; Lgain.GD=P.GD; Lgain.GA=P.GA;
hGain=sound_system(imp3,hc,[],0,Lgain);
agcError=max(abs(hGain-h));
assert(agcError<1e-11);
% Fixed gains also cancel explicitly for an unquantised linear chain.
explicit3=adc_model(room_conv(dac_model(imp3*P.GD,P.OSR,P.rec,Inf,1)/P.GD,hc)*P.GA, ...
    P.OSR,P.aa,Inf,1)/P.GA;
explicit3=explicit3(1:length(h));
agcExplicit=db3(explicit3-h,h);
[dClean,xqTrain]=sound_system(xTrain,hc,[],0,P);
yTrain=filter(h,1,xqTrain);
aaImpulse=sosfilt(P.aa,[1;zeros(16383,1)]);
adcNoiseGain=norm(aaImpulse);
sigma_v=.25*norm(h)*10^(-30/20)/adcNoiseGain;
saved3=rng; rng(29,'twister');
dTrain=sound_system(xTrain,hc,[],sigma_v,P);
rng(saved3);
vTrain=dTrain-yTrain;
ENR=db3(yTrain,vTrain);
ERL=db3(xqTrain,yTrain);
erlNorm=-20*log10(norm(h));
T29=table(erlNorm,ERL,cal3.ERL_quantised_dB,agcError,agcExplicit,adcNoiseGain,sigma_v,ENR, ...
    db3(yTrain,dClean-yTrain),'VariableNames',{'ERL_norm_dB','ERL_train_dB','ERL_quantised_dB', ...
    'AGC_max_abs','Explicit_gain_error_dB','AA_noise_gain','Sigma_v','ENR_train_dB','ENR_quantisation_only_dB'});
disp(T29); writetable(T29,fullfile(out3,'Q29_levels.csv'));
assert(abs(erlNorm-6)<.15 && abs(ENR-30)<.25);
P.sigma_v=sigma_v;
% Numeric CSV for teams working on channel estimation. x is the DAC reference.
writetable(table((0:M-1)',xTrain,xqTrain,dTrain,yTrain,vTrain,'VariableNames', ...
    {'n','DAC_input','x','d','echo','noise_plus_ADC_error'}),fullfile(out3,'Q29_training.csv'));

%% Q30 - Rebuild both filters and all delays for each fine-grid rate
rates3=1000*[64;96;192;384;768]; hs30=zeros(numel(h),5);
order30=zeros(5,1);
for k3=1:5
    T3=L3; T3.Fa=rates3(k3); T3.OSR=T3.Fa/fs;
    [T3.aa,order30(k3)]=design_lowpass('ellip',P.fp,fs-P.fp,T3.Fa);
    T3.rec=T3.aa;
    room30=room_grid(R3(:,1),P.scale*R3(:,2),T3.Fa);
    hs30(:,k3)=sound_system(imp3,room30,[],0,T3);
end
assert(norm(hs30(:,3)-h)<1e-10);
difference30=hs30(:,1:4)-hs30(:,5);
rel30=20*log10(vecnorm(difference30,2,1)'/norm(hs30(:,5)));
T30=table(rates3(1:4),rates3(1:4)/fs,order30(1:4),rel30,max(abs(difference30),[],1)', ...
    'VariableNames',{'Fa_Hz','OSR','Filter_order','Relative_error_dB','Peak_absolute_error'});
disp(T30); writetable(T30,fullfile(out3,'Q30_convergence.csv'));
fig3=echo_figure('Q30 - Fine grid convergence',665);
tl3=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
title(tl3,'Q30    |    Channel convergence against a 768 kHz reference');
nexttile; stem(n3(20:52),hs30(20:52,[1 3 5]),'.','MarkerSize',10); grid on
xlabel('Sample index n'); ylabel('Tap gain'); title('First arrival');
legend('64 kHz','192 kHz','768 kHz','Location','northeast','NumColumns',3);
nexttile; plot(rates3(1:4)/1e3,rel30,'-o','MarkerFaceColor',[.03 .31 .56]); hold on
plot(192,rel30(3),'o','MarkerSize',9,'MarkerFaceColor',[.88 .31 .08]);
grid on; xlim([42 407]); xticks(rates3(1:4)/1e3); xlabel('Fine-grid rate (kHz)');
ylabel('Relative error (dB)'); title('Relative L2 error at the same 16 kHz sampling clock');
echo_export(fig3,out3,'Q30_convergence');

function result=db3(a,b)
    result=20*log10(max(norm(a),realmin)/norm(b));
end

function d=mag3(x)
    d=20*log10(max(abs(x),1e-16));
end

function H=sos_response3(sos,f,Fa)
    z=exp(-2i*pi*f(:)/Fa); H=ones(size(z));
    for q=1:size(sos,1)
        b=sos(q,1:3); a=sos(q,4:6);
        H=H.*(b(1)+z.*(b(2)+z*b(3)))./(a(1)+z.*(a(2)+z*a(3)));
    end
end

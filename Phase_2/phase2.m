%% Phase 2 - The room (Q17-Q23)
% Put the two original WAV files under Phase_0 before running this script.
out2 = fileparts(mfilename('fullpath'));
root2 = fileparts(out2);
addpath(out2,fullfile(root2,'Phase_0'),fullfile(root2,'Phase_1'),fullfile(root2,'Phase_3'));
[P,hc,xTrain,calibration,R2] = echo_baseline();
Fa=P.Fa; fs=P.fs; fp=P.fp; tau=R2(:,1); a=R2(:,2);
hcRaw=room_grid(tau,a,Fa);
RB=load(fullfile(out2,'room_B.txt'));
hcB=P.scale*room_grid(RB(:,1),RB(:,2),Fa);
[xA,sB,Gfar]=echo_voices(P);
assert(abs(Gfar-1.16511657210356)<1e-8,'Check the Q6 voice and the Phase 1 filter.');
fprintf('Phase 2, raw paths for Q17-Q21, calibrated room for Q22-Q23.\n');

%% Q17 - Geometric paths and their grid locations
pathTable=table(["A";"B"],[tau(1);RB(1,1)]*1e3,[tau(1);RB(1,1)]*fs, ...
    [tau(1);RB(1,1)]*Fa,round([tau(1);RB(1,1)]*Fa), ...
    'VariableNames',{'Room','Direct_ms','Sampling_periods','Grid_periods','Grid_index_zero_based'});
disp(pathTable); writetable(pathTable,fullfile(out2,'Q17_paths.csv'));
fig2=echo_figure('Q17 - Room A',650);
tl2=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
title(tl2,'Q17    |    Room A before level calibration');
nexttile; stem(1000*tau,a,'.','MarkerSize',6,'LineWidth',0.8); grid on
xlabel('Path delay (ms)'); ylabel('Path gain'); xlim([0 60]); ylim([-.52 1.13]);
title(sprintf('Direct path and %d reflections',length(a)-1));
nexttile; stem(1000*tau(5:end),a(5:end),'.','MarkerSize',6,'LineWidth',0.7);
grid on; xlabel('Path delay (ms)'); ylabel('Path gain'); xlim([10 60]); title('Late reflections');
echo_export(fig2,out2,'Q17_paths');

%% Q18 - Compare the dry excerpt, the baseline room and three two-path rooms
% The first path is at zero in the two-path experiments.
spacing2=[1 30 300];
save_listen2(sB,'Q18_dry',out2,P);
save_listen2(room_conv(sB,hcRaw),'Q18_room_A',out2,P);
fig2=echo_figure('Q18 - Two-path rooms',820);
tl2=tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
title(tl2,'Q18    |    Two paths, gains 1 and 0.7');
for k2=1:3
    dt=spacing2(k2)/1000;
    hpair=room_grid([0 dt],[1 .7],Fa);
    save_listen2(room_conv(sB,hpair),sprintf('Q18_%dms',spacing2(k2)),out2,P);
    nexttile; stem([0 dt*1000],[1 .7],'filled'); grid on
    xlim([-0.12 1.18]*dt*1000); ylim([0 1.17]); xlabel('Delay (ms)'); ylabel('Gain');
    title(sprintf('Delay  %g ms',spacing2(k2)));
    f2=linspace(0,5/dt,1601)';
    nexttile; plot(f2,20*log10(abs(1+.7*exp(-2i*pi*f2*dt)))); grid on
    xlim([0 5/dt]); ylim([-12 6]); xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    title(sprintf('Comb spacing  %.3f Hz',1/dt));
end
echo_export(fig2,out2,'Q18_rooms');

%% Q19 - CTFT of the exact paths and the rounded fine-grid model
f2=(0:fs/2)';
exact2=path_response(f2,tau,a);
grid2=fft(hcRaw,Fa); grid2=grid2(1:numel(f2));
[fpk,pk]=peak2(f2,exact2,tau,a,fp);
[fg,pg]=peak2(f2,grid2,round(tau*Fa)/Fa,a,fp);
rel2=20*log10(norm(exact2-grid2)/norm(exact2));
peakTable=table(["Exact delays";"Grid delays"],[fpk;fg],[pk;pg],20*log10([pk;pg]), ...
    'VariableNames',{'Model','Peak_Hz','Magnitude','Peak_dB'});
disp(peakTable); writetable(peakTable,fullfile(out2,'Q19_peaks.csv'));
fprintf('Q19: relative response error to 8 kHz %.4f dB.\n',rel2);
notch2=(500:1000:fs/2)';
comb2=fft(room_grid([0 .001],[1 .7],Fa),Fa);
meas2=abs(comb2(notch2+1));
assert(max(abs(meas2-0.3))<1e-10);
writetable(table(notch2,meas2,20*log10(meas2),'VariableNames', ...
    {'Frequency_Hz','Magnitude','Magnitude_dB'}),fullfile(out2,'Q19_notches.csv'));
fig2=echo_figure('Q19 - Acoustic responses',835);
tl2=tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
title(tl2,'Q19    |    Exact and sampled acoustic paths');
nexttile; plot(f2/1e3,20*log10(abs([exact2 grid2])),'LineWidth',.85);
hold on; plot(fpk/1e3,20*log10(pk),'ko','MarkerFaceColor',[1 .72 .12]);
grid on; xlim([0 8]); ylabel('Magnitude (dB)'); xlabel('Frequency (kHz)');
legend('Exact delays','192 kHz grid','Largest passband peak','NumColumns',3,'Location','southwest');
nexttile; plot(f2/1e3,20*log10(max(1e-6,abs(exact2-grid2))),'LineWidth',.85);
grid on; xlim([0 8]); ylim([-80 0]); ylabel('Absolute error (dB)'); xlabel('Frequency (kHz)');
title(sprintf('Relative complex-response error  %.2f dB',rel2));
nexttile; plot(f2/1e3,20*log10(abs(comb2(1:numel(f2))))); hold on
plot(notch2/1e3,20*log10(meas2),'o'); grid on; xlim([0 8]); ylim([-12 6]);
title('Two paths separated by 1 ms'); ylabel('Magnitude (dB)'); xlabel('Frequency (kHz)');
echo_export(fig2,out2,'Q19_response');

%% Q20 - Complex gain from an integer number of steady-state cycles
n2=(0:round(.20*Fa)-1)'; t2=n2/Fa;
in2=cos(2*pi*1000*t2); out20=room_conv(in2,hcRaw);
ix2=(round(.10*Fa)+1):numel(t2);
z20=2*mean(out20(ix2).*exp(-2i*pi*1000*t2(ix2)));
ref20=[exact2(1001);grid2(1001);z20];
assert(abs(z20-ref20(2))<1e-10);
toneTable=table(["Exact paths";"Grid paths";"Measured"],abs(ref20),angle(ref20)*180/pi, ...
    'VariableNames',{'Model','Amplitude','Phase_deg'});
disp(toneTable); writetable(toneTable,fullfile(out2,'Q20_tone.csv'));
fig2=echo_figure('Q20 - Eigenfunction',455);
show2=ix2(1:round(.004*Fa)+1);
plot(1000*t2(show2),[in2(show2),out20(show2)]); hold on
plot(1000*t2(show2),real(ref20(2)*exp(2i*pi*1000*t2(show2))),'k--','LineWidth',1);
xlabel('Time (ms)'); ylabel('Amplitude'); axis tight; grid on
title('Q20    |    Steady-state response at 1 kHz'); legend('Input','Measured','Grid prediction','Location','best');
echo_export(fig2,out2,'Q20_tone');

%% Q21 - Unit square wave with exactly 50 percent duty cycle
per2=Fa/500;
sq2=2*double(mod(n2,per2)<per2/2)-1;
ysq2=room_conv(sq2,room_grid([0 .001],[1 .7],Fa));
orders2=(1:2:9)'; freq2=orders2*500;
proj2=exp(-2i*pi*freq2*t2(ix2).')*(2/numel(ix2));
input2=abs(proj2*sq2(ix2)); output2=abs(proj2*ysq2(ix2));
ct2=4./(pi*orders2); pred2=4./(per2*sin(pi*orders2/per2));
assert(max(abs([input2-pred2;output2-.3*pred2]))<1e-10);
oddTable=table(orders2,freq2,ct2,0.3*ct2,pred2,input2,0.3*pred2,output2, ...
    'VariableNames',{'Harmonic','Frequency_Hz','CT_in','CT_out','Grid_in','Measured_in','Grid_out','Measured_out'});
disp(oddTable); writetable(oddTable,fullfile(out2,'Q21_harmonics.csv'));
fig2=echo_figure('Q21 - Square wave',615);
tl2=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
title(tl2,'Q21    |    500 Hz square wave in the 1 ms room');
nexttile; plot(1e3*t2(show2),[sq2(show2),ysq2(show2)]); axis tight; ylim([-1.3 1.3]);
xlabel('Time (ms)'); ylabel('Amplitude'); grid on; legend('Input','Output');
nexttile; stem(freq2,[input2 output2],'filled'); hold on
plot(freq2,[ct2 .3*ct2],'kx','MarkerSize',10,'LineWidth',1.3); grid on
xlabel('Frequency (Hz)'); ylabel('Harmonic amplitude'); xlim([100 4900]);
legend('Input','Output','CT predictions','Location','northeast');
echo_export(fig2,out2,'Q21_harmonics');

%% Q22 - Static AGCs, talker echo and listening sweep
calibration.Gfar=Gfar; calibration.Q19_relative_error_dB=rel2;
disp(calibration); writetable(calibration,fullfile(out2,'Q22_calibration.csv'));
[xMic,xRef]=sound_system(xA,hc,[],0,P);
erlA=20*log10(norm(xA)/norm(xMic));
fprintf('Q22: speech ERL %.4f dB before DAC, %.4f dB with DAC reference.\n', ...
    erlA,20*log10(norm(xRef)/norm(xMic)));
delayMs=[20;repelem([100;300],5)]; extraDB=[0;repmat((0:10:40)',2,1)];
nCase=numel(delayMs); lframe=zeros(nCase,1);
audiowrite(fullfile(out2,'Q22_direct.wav'),xA,fs,'BitsPerSample',24);
for k2=1:nCase
    delay=round(delayMs(k2)*fs/1000);
    heard=[xA;zeros(delay,1)]+[zeros(delay,1);xMic]*10^(-extraDB(k2)/20);
    lframe(k2)=max(1,max(abs(heard)));
    file2=sprintf('Q22_%03dms_%02ddB.wav',delayMs(k2),extraDB(k2));
    audiowrite(fullfile(out2,file2),heard/lframe(k2),fs,'BitsPerSample',24);
end
talkTable=table(delayMs,extraDB,erlA+extraDB,lframe, ...
    'VariableNames',{'Delay_ms','Extra_loss_dB','Total_loss_dB','Playback_divisor'});
writetable(talkTable,fullfile(out2,'Q22_talker_echo.csv'));
fig2=echo_figure('Q22 - Talker echo',660);
tl2=tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
title(tl2,sprintf('Q22    |    Direct and returned speech    /    ERL %.2f dB',erlA));
for delayMs2=[20 100 300]
    nd2=round(fs*delayMs2/1000);
    sig2=[[xA;zeros(nd2,1)] [zeros(nd2,1);xMic]];
    block2=round(.01*fs);
    env2=10*log10(max(1e-10,squeeze(mean(reshape(sig2,block2,[],2).^2,1))));
    nexttile; plot(((1:length(env2))-.5)/100,env2,'LineWidth',1); grid on;
    xlim([0 15.3]); ylim([-85 0]); ylabel('RMS (dB re 1)'); xlabel('Time (s)');
    title(sprintf('%d ms return delay',delayMs2)); if delayMs2==20, legend('Direct','Echo','NumColumns',2); end
end
echo_export(fig2,out2,'Q22_talker_echo');

%% Q23 - Repeatable 10-second feedback trials
[howlingTable,threshold23]=howling_test(P,hc,sB,out2);
disp(threshold23); disp(howlingTable);

function save_listen2(y,name,out,P)
    play=adc_model(y,P.Fa/48000,[],Inf,1);
    audiowrite(fullfile(out,[name '.wav']),play/max(1,max(abs(play))),48000,'BitsPerSample',24);
end

function [f0,p0]=peak2(f,H,tau,a,fp)
    domain=find(f<fp); [~,idx]=max(abs(H(domain)));
    seed=f(domain(idx));
    fun=@(x) -abs(path_response(x,tau,a));
    [f0,y]=fminbnd(fun,max(0,seed-1),min(fp,seed+1),optimset('TolX',1e-8));
    p0=-y;
end

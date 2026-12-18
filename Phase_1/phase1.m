%% Phase 1 - The converters (Q7 to Q16)
% Q7 and Q8 need no voice files. Q9 auto-runs phase0 if its data are absent.
% Phase_0 contains phase0.m, to_fine_grid.m and the original recordings.
% Requires sosfilt from the Signal Processing Toolbox. Handout, pp. 12-15.

phase0Folder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Phase_0');
if isfolder(phase0Folder)
    addpath(phase0Folder);
end

%% Q7 - Compare all nine rows of the handout with the converter outputs
verify_q7();

%% Q8 - Sample five zero-phase cosines without an anti-aliasing filter
Fa = 192000;                      % Fine grid, Hz
fs8 = 8000;                       % Converter rate for Q8 only, Hz
OSR8 = Fa/fs8;                    % 24 fine-grid points per sample period
toneHz = [1000 3000 5000 7000 9000];
duration8 = 0.5;
tFine8 = (0:round(Fa*duration8)-1)'/Fa;
tSample8 = (0:round(fs8*duration8)-1)'/fs8;
fineTones = zeros(numel(tFine8),numel(toneHz));
sampledTones = zeros(numel(tSample8),numel(toneHz));

for k = 1:numel(toneHz)
    fineTones(:,k) = 0.5*cos(2*pi*toneHz(k)*tFine8);
    % [] bypasses the filter, Inf bypasses quantisation, G = 1.
    sampledTones(:,k) = adc_model(fineTones(:,k),OSR8,[],Inf,1);
end

%% Q8 - Fold each frequency into [0, fs8/2] and check every sample
% Adding a multiple of fs8 adds a whole number of cycles at each sample.
% For a zero-phase cosine a negative frequency gives the same sequence.
aliasHz = abs(mod(toneHz + fs8/2,fs8) - fs8/2);
predicted8 = 0.5*cos(2*pi*tSample8*aliasHz);
maxError8 = max(abs(sampledTones-predicted8),[],1);
assert(all(maxError8 < 1e-10),'Q8: incorrect sampled cosine.');
fprintf('\nQ8: fs = %d Hz, OSR = %d, %d samples per tone\n',fs8,OSR8,numel(tSample8));
disp(table(toneHz',aliasHz',maxError8','VariableNames', ...
    {'Input_Hz','Sampled_Hz','Max_error'}));
for f8 = unique(aliasHz)
    fprintf('Identical at zero phase: %s Hz -> %d Hz\n', ...
        mat2str(toneHz(aliasHz == f8)),f8);
end

%% Q8 - Plot the same 2 ms interval for all five inputs
outFolder1 = fileparts(mfilename('fullpath'));
fig8 = figure('Name','Q8 - Sampling and aliasing','Color','w', ...
              'Position',[40 40 1120 850]);
layout8 = tiledlayout(5,1,'TileSpacing','compact','Padding','compact');
title(layout8,'Sampling at 8 kHz without an anti-aliasing filter','FontSize',16);
xlabel(layout8,'Time (ms)');
ylabel(layout8,'Amplitude');
fineView8 = tFine8 <= 0.002;
sampleView8 = tSample8 <= 0.002;
for k = 1:numel(toneHz)
    nexttile;
    hFine8 = plot(1000*tFine8(fineView8),fineTones(fineView8,k), ...
                  'LineWidth',1.5,'Color',[0.03 0.33 0.60]);
    hold on
    hSamples8 = stem(1000*tSample8(sampleView8),sampledTones(sampleView8,k), ...
                     'filled','LineWidth',1.1,'MarkerSize',5, ...
                     'Color',[0.83 0.29 0.06],'BaseValue',0);
    hSamples8.BaseLine.Visible = 'off';
    xlim([0 2]); xticks(0:0.25:2);
    ylim([-0.65 0.65]); yticks([-0.5 0 0.5]);
    grid on
    set(gca,'FontSize',10,'Box','off');
    title(sprintf('%g kHz input     |     %g kHz after sampling', ...
          toneHz(k)/1000,aliasHz(k)/1000),'FontSize',11);
    if k < numel(toneHz)
        xticklabels({});
    end
end
key8 = legend([hFine8 hSamples8],{'Fine grid (192 kHz)','Samples (8 kHz)'}, ...
              'Orientation','horizontal','Box','off');
key8.Layout.Tile = 'south';
exportgraphics(fig8,fullfile(outFolder1,'Q8_aliasing.png'),'Resolution',150);

%% Q8 - Phase matters when a frequency folds
% cos(2*pi*(fs-f)*n/fs + phi) = cos(2*pi*f*n/fs - phi).
% For f + m*fs the phase stays the same. For -f + m*fs it reverses.
phi8 = pi/3;
shifted7 = adc_model(0.5*cos(2*pi*7000*tFine8+phi8),OSR8,[],Inf,1);
shifted1 = 0.5*cos(2*pi*1000*tSample8-phi8);
fprintf('7 kHz (+pi/3) vs 1 kHz (0): max difference %.4g\n', ...
        max(abs(shifted7-sampledTones(:,1))));
fprintf('7 kHz (+pi/3) vs 1 kHz (-pi/3): max difference %.4g\n', ...
        max(abs(shifted7-shifted1)));
assert(max(abs(shifted7-shifted1)) < 1e-10,'Q8: phase reflection failed.');

%% Q8 - Fundamental period in samples
% A discrete cosine repeats if f0/fs is rational. Reduce the fraction.
% Its denominator is the smallest positive N with N*f0/fs an integer.
periodHz = [1000 1100];
periodN = fs8 ./ gcd(fs8,periodHz);
cycles8 = periodHz.*periodN/fs8;
disp(table(periodHz',periodN',cycles8',1000*periodN'/fs8, ...
    'VariableNames',{'Input_Hz','Period_samples','Cycles','Period_ms'}));

%% Q8 - Listening test in input order: 1, 3, 5, 7, 9 kHz
% Each tone lasts 0.5 s. Insert a 0.25 s pause only between tones.
gap8 = zeros(round(0.25*fs8),numel(toneHz));
audio8 = [sampledTones; gap8];
audio8 = audio8(:);                 % MATLAB reads one column at a time
audio8 = audio8(1:end-size(gap8,1));
audiowrite(fullfile(outFolder1,'Q8_tones.wav'),audio8,fs8,'BitsPerSample',24);
fprintf('Q8 listening order after sampling (Hz): %s\n',mat2str(aliasHz));
% To listen directly from the Command Window, run: sound(audio8,fs8)

%% Q8 - Extra listening examples, separate from the required 8 kHz file
% Take the originals directly from the 192 kHz grid. All five tones are
% below 24 kHz, so taking every fourth point preserves their frequencies.
playRate8 = 48000;
original8 = zeros(round(duration8*playRate8),numel(toneHz));
folded8 = zeros(size(original8));
for k = 1:numel(toneHz)
    original8(:,k) = adc_model(fineTones(:,k),Fa/playRate8,[],Inf,1);
    % Interpolate the actual 8 kHz samples only to match the playback rate.
    % Once folded, the 5, 7 and 9 kHz tones stay at 3, 1 and 1 kHz.
    folded8(:,k) = to_fine_grid(sampledTones(:,k),playRate8/fs8);
end

% Keep the same duration, level and gaps as Q8_tones.wav.
pause8 = zeros(round(0.25*playRate8),numel(toneHz));
reference8 = [original8; pause8];
reference8 = reference8(1:end-size(pause8,1));
audiowrite(fullfile(outFolder1,'Q8_tones_no_aliasing.wav'), ...
           reference8(:),playRate8,'BitsPerSample',24);

% One pair per column: original, 100 ms, sampled result, 500 ms.
% Soften both ends equally for 5 ms to suppress clicks in this demo only.
fade8 = 0.5-0.5*cos(linspace(0,pi,round(0.005*playRate8))');
env8 = ones(size(original8,1),1);
env8(1:numel(fade8)) = fade8;
env8(end-numel(fade8)+1:end) = flipud(fade8);
within8 = zeros(round(0.1*playRate8),numel(toneHz));
between8 = zeros(round(0.5*playRate8),numel(toneHz));
pairs8 = [original8.*env8; within8; folded8.*env8; between8];
pairs8 = pairs8(1:end-size(between8,1));
audiowrite(fullfile(outFolder1,'Q8_tones_comparison.wav'), ...
           pairs8(:),playRate8,'BitsPerSample',24);
% Listen in pairs: sound(pairs8(:),playRate8)

%% Q9 - Choose one ideal low-pass cutoff for BOTH full voices
% Reuse the complete Q5 energy curves and the Q6 fine-grid signals.
if ~exist('EA','var') || ~exist('EB','var') || ~exist('f','var') || ...
        ~exist('ac','var') || ~exist('sc','var') || ~exist('fr','var') || ...
        ~exist('Fa','var')
    phase0;
end
outFolder1 = fileparts(mfilename('fullpath'));
assert(Fa == 192000 && fr == 48000 && numel(ac) == numel(sc) && ...
       numel(f) == numel(EA) && numel(EA) == numel(EB) && ...
       numel(f) == floor(numel(sc)*fr/(2*Fa))+1,'Run phase0 again with the original voices.');

f99A = f(find(EA >= 0.99,1));
f99B = f(find(EB >= 0.99,1));
fp = 100*ceil(max(f99A,f99B)/100);
fprintf('\nQ9: 99%% crossings, A = %.3f Hz, B = %.3f Hz. Common fp = %d Hz\n', ...
        f99A,f99B,fp);
edges9 = [3400; 5000; fp-100; fp];
idx9 = arrayfun(@(fc) find(f <= fc,1,'last'),edges9);
kept9 = [EA(idx9), EB(idx9)];
assert(all(kept9(end,:) >= 0.99) && any(kept9(end-1,:) < 0.99), ...
       'Q9: fp must be the smallest passing multiple of 100 Hz.');
results9 = table(edges9,100*kept9(:,1),100*kept9(:,2), ...
    'VariableNames',{'Cutoff_Hz','A_kept_pct','B_kept_pct'});
disp(results9);
for k = 1:numel(edges9)
    fprintf('  %4d Hz: A %.6f%%, B %.6f%% retained\n',edges9(k),100*kept9(k,:));
end

%% Q9 - Listening only: B from 122 s up to, but excluding, 137 s
% Zero the DFT bins above each cutoff on BOTH sides. This ideal filter
% is used only in Q9. The unfiltered sc remains available for Q10.
startB = 122;
stopB = 137;
clipB9 = sc(startB*Fa+1:stopB*Fa);
cuts9 = [3400 5000 fp];
play9 = zeros((stopB-startB)*fr,4);
play9(:,1) = adc_model(clipB9,Fa/fr,[],Inf,1);
audiowrite(fullfile(outFolder1,'Q9_B_original.wav'),play9(:,1),fr,'BitsPerSample',24);
X9 = fft(clipB9);
for k = 1:numel(cuts9)
    lastBin9 = floor(cuts9(k)*numel(X9)/Fa);   % Zero-based bin at the edge
    Y9 = X9;
    Y9(lastBin9+2:end-lastBin9) = 0;           % Keep DC, +k and -k
    filtered9 = ifft(Y9,'symmetric');
    play9(:,k+1) = adc_model(filtered9,Fa/fr,[],Inf,1);
    wavName9 = sprintf('Q9_B_%dHz.wav',cuts9(k));
    audiowrite(fullfile(outFolder1,wavName9),play9(:,k+1),fr,'BitsPerSample',24);
end
clear X9 Y9 filtered9 clipB9
% Example: sound(play9(:,2),fr) plays the 3.4 kHz version.

%% Q10 - Unfiltered alias-to-signal ratio at the sampler input
% Use the full fine-grid signals. Each row refers to one converter rate.
rates10 = [8000; 12000; 16000; 24000];
nyquist10 = rates10/2;
asrA10 = sampler_asr(ac,Fa,nyquist10);
asrB10 = sampler_asr(sc,Fa,nyquist10);
results10 = table(rates10,nyquist10,asrA10,asrB10,'VariableNames', ...
                  {'fs_Hz','Nyquist_Hz','ASR_A_dB','ASR_B_dB'});
fprintf('\nQ10: no anti-aliasing filter, no quantisation\n');
disp(results10);

% Q5 check: E is a fraction. Scaling cancels in the ratio.
idx10 = arrayfun(@(edge) find(f <= edge,1,'last'),nyquist10);
below10 = [EA(idx10), EB(idx10)];
fromQ5 = 10*log10((1-below10)./below10);
for k = 1:numel(rates10)
    fprintf('  fs = %5d Hz: A %9.4f dB, B %9.4f dB. Q5 check %9.4f, %9.4f dB\n', ...
            rates10(k),asrA10(k),asrB10(k),fromQ5(k,:));
end

%% Q10 - Time-domain energy on each grid and unfiltered B at 8 kHz
% The factor 1/rate approximates dt. Similar total energy cannot establish
% that the sampled frequencies are correct (see the equal samples in Q8).
fs10 = 8000;
b8full = adc_model(sc,Fa/fs10,[],Inf,1);
energyFine10 = sum(sc.^2)/Fa;
energy8k10 = sum(b8full.^2)/fs10;
change10 = 100*(energy8k10/energyFine10-1);
fprintf('  B: fine-grid energy %.14g, 8 kHz energy %.14g, change %+.7f%%\n', ...
        energyFine10,energy8k10,change10);
b8clip = b8full(startB*fs10+1:stopB*fs10);
audiowrite(fullfile(outFolder1,'Q10_B_8k_no_filter.wav'),b8clip,fs10,'BitsPerSample',24);
% To listen at the actual converter rate: sound(b8clip,fs10)

%% Q9/Q10 - Short listening comparison, separate from the full excerpts
% Repeat 122.4-125.4 s with 0.4 s gaps. Order: original, 3.4 kHz, 5 kHz,
% fp, unfiltered 8 kHz. Interpolation makes the last clip playable in
% the same WAV file. Any aliasing that has already occurred remains.
ref8at48 = to_fine_grid(b8clip,fr/fs10);
shortIdx = round(0.4*fr)+(1:3*fr);
short10 = [play9(shortIdx,:),ref8at48(shortIdx)];
fade10 = 0.5-0.5*cos(linspace(0,pi,round(0.01*fr))');
short10(1:numel(fade10),:) = short10(1:numel(fade10),:).*fade10;
short10(end-numel(fade10)+1:end,:) = short10(end-numel(fade10)+1:end,:).*flipud(fade10);
gap10 = zeros(round(0.4*fr),size(short10,2));
compare10 = [short10;gap10];
compare10 = compare10(1:end-size(gap10,1));
audiowrite(fullfile(outFolder1,'Q9_Q10_compare.wav'),compare10(:),fr,'BitsPerSample',24);
clear ref8at48
show_aliasing_example(Fa,fp,outFolder1);

%% Q11 - Minimum filter orders (handout Eq. 4 and page 13)
% An input at fs-fp folds to fp. The band fs/2 ... fs-fp folds above
% the wanted band, leaving a transition width of fs-2*fp.
rates11 = [8000; 12000; 16000; 24000];
bands11 = [3400 fp];                  % Telephone and Q9 common audio band
orderButter11 = NaN(numel(rates11),numel(bands11));
orderEllip11 = orderButter11;
fprintf('\nQ11: minimum order, full passband loss <= 1 dB, stopband attenuation >= 40 dB\n');
fprintf('  fs (Hz)    fp (Hz)   fst (Hz)   Butterworth   Elliptic\n');
for j = 1:numel(bands11)
    pass11 = bands11(j);
    for i = 1:numel(rates11)
        stop11 = rates11(i)-pass11;
        fprintf('  %7d    %7d    %7d',rates11(i),pass11,stop11);
        if stop11 <= pass11
            fprintf('             -          -\n');
            continue
        end
        [~,orderButter11(i,j)] = design_lowpass('butter',pass11,stop11,Fa);
        [~,orderEllip11(i,j)] = design_lowpass('ellip',pass11,stop11,Fa);
        fprintf('   %11d   %8d\n',orderButter11(i,j),orderEllip11(i,j));
    end
end

%% Q11 - Compare the two filters at the baseline converter rate
% Keep the two SOS matrices available for the next questions.
fs11 = 16000;
fst11 = fs11-fp;
[sosButter,nButter] = design_lowpass('butter',fp,fst11,Fa);
[sosEllip,nEllip] = design_lowpass('ellip',fp,fst11,Fa);
f11 = (0:1:Fa/2)';                   % Include the exact band edges
Hbutter11 = sos_response(sosButter,f11,Fa);
Hellip11 = sos_response(sosEllip,f11,Fa);
response11 = 20*log10(max(abs([Hbutter11 Hellip11]),realmin));
passLoss11 = -min(response11(f11<=fp,:),[],1);
stopLoss11 = -max(response11(f11>=fst11,:),[],1);
sections11 = [size(sosButter,1); size(sosEllip,1)];
summary11 = table(["Butterworth";"Elliptic"],[nButter;nEllip],sections11, ...
    passLoss11',stopLoss11','VariableNames', ...
    {'Filter','Order','Sections','Max_pass_loss_dB','Min_stop_atten_dB'});
disp(summary11);
assert(all(passLoss11 <= 1+1e-6) && all(stopLoss11 >= 40-1e-6), ...
       'Q11: a baseline filter misses the specification.');
plot_filters11(f11,response11,fp,fst11,fs11,nButter,nEllip,outFolder1);

%% Q12 - Elliptic anti-aliasing filter BEFORE sampling (handout, page 14)
% The three rows specify the converter rate and passband edge in Hz.
rates12 = [8000; 16000; 24000];
pass12 = [3400; fp; fp];
stop12 = rates12-pass12;
[found12,rows12] = ismember(rates12,rates10);
assert(all(found12),'Q12 needs the corresponding unfiltered Q10 results.');
before12 = [asrA10(rows12),asrB10(rows12)];
after12 = zeros(size(before12));
filters12 = cell(3,1);
orders12 = zeros(3,1);
lossNyquist12 = zeros(3,1);
clips12 = cell(3,1);
fprintf('\nQ12: baseline SOS rows [b0 b1 b2 1 a1 a2]\n');
disp(sosEllip);
for k = 1:numel(rates12)
    fs12 = rates12(k);
    [aa12,orders12(k)] = design_lowpass('ellip',pass12(k),stop12(k),Fa);
    filters12{k} = aa12;
    % The specified 40 dB rejection begins at fst, beyond fs/2.
    atEdges12 = sos_response(aa12,[fs12/2; stop12(k)],Fa);
    lossNyquist12(k) = -20*log10(abs(atEdges12(1)));

    % Keep all samples at Fa for the ratio. Filtering one recording at a
    % time also avoids storing six long fine-grid outputs in the workspace.
    filtered12 = sosfilt(aa12,ac);
    after12(k,1) = sampler_asr(filtered12,Fa,fs12/2);
    clear filtered12
    filtered12 = sosfilt(aa12,sc);
    after12(k,2) = sampler_asr(filtered12,Fa,fs12/2);

    % Filtering the full B voice first preserves the filter state at 122 s.
    % [] avoids applying the filter twice. Inf isolates sampling from rounding.
    bSampled12 = adc_model(filtered12,Fa/fs12,[],Inf,1);
    clips12{k} = bSampled12(startB*fs12+1:stopB*fs12);
    name12 = sprintf('Q12_B_%dkHz.wav',fs12/1000);
    audiowrite(fullfile(outFolder1,name12),clips12{k},fs12,'BitsPerSample',24);
    clear filtered12 bSampled12
end

improvement12 = before12-after12;      % Positive = lower ASR after filtering
results12 = table(rates12,pass12,stop12,orders12,lossNyquist12, ...
    before12(:,1),after12(:,1),improvement12(:,1), ...
    before12(:,2),after12(:,2),improvement12(:,2), ...
    'VariableNames',{'fs_Hz','fp_Hz','fst_Hz','Order','Loss_at_Nyquist_dB', ...
    'A_before_dB','A_after_dB','A_reduction_dB','B_before_dB','B_after_dB','B_reduction_dB'});
disp(results12);
for k = 1:numel(rates12)
    fprintf('  %d Hz: A %.4f -> %.4f dB, B %.4f -> %.4f dB, loss at Nyquist %.3f dB\n', ...
            rates12(k),before12(k,1),after12(k,1),before12(k,2),after12(k,2),lossNyquist12(k));
end

%% Q12 - Quick listening comparison in addition to the three native WAVs
% The unfiltered fine-grid reference is Q9_B_original.wav, played at fr.
% Repeat the same 3 seconds of B: original, then 8, 16 and 24 kHz.
% Use Q6 interpolation only for shared-rate playback, after all measurements.
short12 = zeros(numel(shortIdx),4);
short12(:,1) = play9(shortIdx,1);
for k = 1:numel(rates12)
    at48k12 = to_fine_grid(clips12{k},fr/rates12(k));
    short12(:,k+1) = at48k12(shortIdx);
end
short12(1:numel(fade10),:) = short12(1:numel(fade10),:).*fade10;
short12(end-numel(fade10)+1:end,:) = short12(end-numel(fade10)+1:end,:).*flipud(fade10);
gap12 = zeros(round(0.4*fr),size(short12,2));
compare12 = [short12;gap12];
compare12 = compare12(1:end-size(gap12,1));
audiowrite(fullfile(outFolder1,'Q12_compare.wav'),compare12(:),fr,'BitsPerSample',24);
% Listen to one complete excerpt with sound(clips12{k},rates12(k)), k = 1,2,3.
clear at48k12

%% Q13 - Staircase images before and after the reconstruction filter
% Table 3 uses 14-bit ADC and DAC, p = 0. Calibrate the far-end ADC on
% its sampled voice and the DAC once on training noise. A private random
% stream makes the run reproducible without changing the user's RNG.
startA = 60; stopA = 75;
rates13 = rates12(2:3);
stream13 = RandStream('mt19937ar','Seed',0);
training13 = randn(stream13,32000,1);
training13 = 0.25*training13/sqrt(mean(training13.^2));
GD13 = agc_gain(training13,0);
audioAA13 = design_lowpass('ellip',20000,fr-20000,Fa);
names13 = {'Q13_A_16k_hold','Q13_A_16k_filtered', ...
           'Q13_A_24k_hold','Q13_A_24k_filtered'};
clips13 = zeros((stopA-startA)*fr,4);
GA13 = zeros(2,1);
image13 = zeros(2,2);
psd13 = cell(2,2); freq13 = cell(2,1);
edgeRec13 = zeros(2,1);
droop13 = 20*log10(abs(sinc(fp./rates13)));       % Equation (3), DC = 0 dB
gridDroop13 = droop13 - 20*log10(abs(sinc(fp/Fa)));
for k = 1:2
    fs13 = rates13(k);
    osr13 = Fa/fs13;
    rec13 = filters12{k+1};                      % Same design for AA and REC
    raw13 = adc_model(ac,osr13,rec13,Inf,1);
    GA13(k) = agc_gain(raw13,0);
    far13 = gainless_quantise(raw13,14,GA13(k));
    if k == 1
        x15 = raw13;                             % Pre-quantiser samples for Q15
    end
    % Identical quantised input for both outputs. The second output of
    % dac_model is exactly the waveform obtained when rec = [].
    [recon13,hold13] = dac_model(far13,osr13,rec13,14,GD13);
    [image13(k,1),freq13{k},psd13{k,1}] = image_level13(hold13,Fa,fs13,fp);
    [image13(k,2),~,psd13{k,2}] = image_level13(recon13,Fa,fs13,fp);
    h13 = sos_response(rec13,[0;fp],Fa);
    edgeRec13(k) = 20*log10(abs(h13(2)));       % Insertion gain at fp

    % The playback low-pass is applied AFTER all measurements. Run it
    % from time zero so the excerpt begins with the proper filter state.
    listen13 = adc_model(hold13,Fa/fr,audioAA13,Inf,1);
    clips13(:,2*k-1) = listen13(startA*fr+1:stopA*fr);
    listen13 = adc_model(recon13,Fa/fr,audioAA13,Inf,1);
    clips13(:,2*k) = listen13(startA*fr+1:stopA*fr);
    clear hold13 recon13 listen13 raw13 far13
end
results13 = table(rates13,GA13,droop13,gridDroop13,edgeRec13, ...
    droop13+edgeRec13,image13(:,1),image13(:,2),image13(:,1)-image13(:,2), ...
    'VariableNames',{'fs_Hz','Far_ADC_gain','ZOH_edge_dB','Grid_hold_edge_dB', ...
    'Rec_edge_dB','ZOH_plus_rec_edge_dB','First_image_hold_dB', ...
    'First_image_filtered_dB','Image_reduction_dB'});
fprintf('\nQ13: DAC gain %.9f, first image relative to the same output baseband\n',GD13);
disp(results13);
writetable(results13,fullfile(outFolder1,'Q13_images.csv'));
plot_images13(freq13,psd13,rates13,fp,Fa,image13,outFolder1);
write_clips1(clips13,names13,fr,'Q13_compare',outFolder1);

%% Q14 - Delay of reconstruction, hold and anti-aliasing at 1 kHz
% The filters have identical designs. Compute group delay from the local
% phase slope and phase delay for the 1 kHz sinusoid from unwrapped phase.
% Equation (3) contributes Ts/2 to both. The finite-grid sample centres
% of repelem are at 0, 1/Fa, ..., (OSR-1)/Fa. Also report that convention.
f014 = 1000;
test14 = (0:1:f014+1)';
types14 = {'butter','ellip'};
group14 = zeros(3,2); phase14 = zeros(3,2); order14 = zeros(3,2);
hold14 = 1000./(2*rates12);                      % ms, continuous hold
for k = 1:3
    for j = 1:2
        [sos14,order14(k,j)] = design_lowpass(types14{j},pass12(k),stop12(k),Fa);
        phi14 = unwrap(angle(sos_response(sos14,test14,Fa)));
        slope14 = (phi14(end)-phi14(end-2))/(test14(end)-test14(end-2));
        group14(k,j) = hold14(k) - 2*1000*slope14/(2*pi);
        phase14(k,j) = hold14(k) - 2*1000*phi14(end-1)/(2*pi*f014);
    end
end
gridGroup14 = group14 - 1000/(2*Fa);
results14 = table(rates12,pass12,hold14,group14(:,1),group14(:,2), ...
    phase14(:,1),phase14(:,2),gridGroup14(:,1),gridGroup14(:,2), ...
    'VariableNames',{'fs_Hz','fp_Hz','Hold_ms','Group_Butter_ms','Group_Ellip_ms', ...
    'Phase_Butter_ms','Phase_Ellip_ms','Grid_group_Butter_ms','Grid_group_Ellip_ms'});
fprintf('\nQ14: complete converter chain at 1000 Hz, delays in ms\n');
disp(results14);
writetable(results14,fullfile(outFolder1,'Q14_delay.csv'));

%% Q15 - Static AGC and gainless quantisation on the FULL voice A
fs15 = rates13(1);                              % 16 kHz
p15 = [10.^(-1:-1:-6) 0]';
sweep15 = 8:2:16;
gain15 = zeros(size(p15));
over15 = zeros(size(p15));
snr15 = zeros(numel(p15),numel(sweep15));
power15 = sum(x15.^2);
for k = 1:numel(p15)
    gain15(k) = agc_gain(x15,p15(k));           % One gain for every bit depth
    % Count strict exceedances at the actual order statistic. Forming
    % 1/G a second time can move the boundary by one floating-point ulp.
    if k == 1
        ranked15 = sort(abs(x15));
    end
    limit15 = ranked15(numel(x15)-floor(p15(k)*numel(x15)));
    over15(k) = nnz(abs(x15)>limit15);
    for j = 1:numel(sweep15)
        y15 = gainless_quantise(x15,sweep15(j),gain15(k));
        snr15(k,j) = 10*log10(power15/sum((y15-x15).^2));
    end
end
[bestSNR15,idxBest15] = max(snr15,[],1);
results15 = array2table([p15 gain15 over15 snr15], ...
    'VariableNames',{'p','Gain','Above_range','SNR_8_dB','SNR_10_dB', ...
                      'SNR_12_dB','SNR_14_dB','SNR_16_dB'});
fprintf('\nQ15: SNR in dB, clipping and rounding included, %d input samples\n',numel(x15));
disp(results15);
disp(table(sweep15',p15(idxBest15(:)),bestSNR15', ...
    'VariableNames',{'Bits','Best_p','Best_SNR_dB'}));
writetable(results15,fullfile(outFolder1,'Q15_AGC.csv'));

%% Q15 - Minimum integer bit depth for a 60 dB target
% Choose p = 0 to protect peaks. For the DAC, test the same floating-point
% voice independently with its fixed training gain. A cascade comparison
% would mix the errors of two converters.
pChosen15 = 0;
GA15 = gain15(p15==pChosen15);
bits15 = (4:16)';
reference15 = 6.02*bits15+1.76;
adcSNR15 = zeros(size(bits15)); dacSNR15 = zeros(size(bits15));
for k = 1:numel(bits15)
    y15 = gainless_quantise(x15,bits15(k),GA15);
    adcSNR15(k) = 10*log10(power15/sum((y15-x15).^2));
    y15 = gainless_quantise(x15,bits15(k),GD13);
    dacSNR15(k) = 10*log10(power15/sum((y15-x15).^2));
end
minBA15 = bits15(find(adcSNR15>=60,1));
minBD15 = bits15(find(dacSNR15>=60,1));
assert(~isempty(minBA15) && ~isempty(minBD15),'No depth tested reaches 60 dB.');
BA15 = 14; BD15 = 14;                           % Common baseline, Table 3
bitsTable15 = table(bits15,adcSNR15,dacSNR15,reference15, ...
    'VariableNames',{'Bits','ADC_dB','DAC_dB','Full_scale_sine_dB'});
disp(bitsTable15);
fprintf('p = 0, minimum ADC %d bits, minimum DAC %d bits. Selected %d and %d bits.\n', ...
    minBA15,minBD15,BA15,BD15);
fprintf('ADC input rms %.8f, peak %.8f, crest factor %.3f dB\n', ...
    sqrt(mean(x15.^2)),max(abs(x15)),20*log10(max(abs(x15))/sqrt(mean(x15.^2))));
writetable(bitsTable15,fullfile(outFolder1,'Q15_bits.csv'));
plot_snr15(sweep15,snr15,bits15,adcSNR15,reference15,minBA15,outFolder1);

%% Q15 - Listening only, same interval and level in all six files
excerpt15 = x15(startA*fs15+1:stopA*fs15);
clips15 = zeros(numel(excerpt15),6);
clips15(:,1) = excerpt15;
clips15(:,2) = gainless_quantise(excerpt15,BA15,gain15(p15==0.01));
clips15(:,3) = gainless_quantise(excerpt15,BA15,GA15);
clips15(:,4) = gainless_quantise(excerpt15,8,GA15);
clips15(:,5) = gainless_quantise(excerpt15,4,GA15);
clips15(:,6) = clips15(:,5)-excerpt15;
names15 = {'Q15_A_reference','Q15_A_clip_1pct',sprintf('Q15_A_%dbit',BA15), ...
           'Q15_A_8bit','Q15_A_4bit','Q15_A_4bit_error'};
write_clips1(clips15,names15,fs15,'Q15_compare',outFolder1);
q4zero15 = mean(gainless_quantise(x15,4,GA15)==0);
fprintf('Fraction of the full voice mapped to zero at 4 bits: %.4f %%\n',100*q4zero15);
clear y15

%% Q16 - Compare bandwidth, delay, aliasing, data rate and 64 ms FIR cost
idx16 = arrayfun(@(fc) find(f <= fc,1,'last'),pass12);
kept16 = [EA(idx16), EB(idx16)];                % Original spectral fractions
taps16 = ceil(0.064*rates12);                    % 64 ms of past samples
mult16 = taps16.*rates12;                        % Direct FIR, one output per Ts
data16 = rates12*BA15;                           % One mono ADC stream
results16 = table(rates12,pass12,100*kept16(:,1),100*kept16(:,2),orders12, ...
    group14(:,2),after12(:,1),after12(:,2),data16/1000,taps16,mult16/1e6, ...
    'VariableNames',{'fs_Hz','fp_Hz','Energy_A_pct','Energy_B_pct','Ellip_order', ...
    'Group_ms','ASR_A_dB','ASR_B_dB','Rate_kbit_s','Taps','Million_mult_s'});
fprintf('\nQ16: energy in the chosen band, elliptic chain and mono FIR cost\n');
disp(results16);
writetable(results16,fullfile(outFolder1,'Q16_tradeoffs.csv'));
% Save the selected design in one workspace structure for later phases.
choice16 = find(rates12==16000,1);
config1 = struct('Fa',Fa,'fs',rates12(choice16),'fp',pass12(choice16), ...
    'OSR',Fa/rates12(choice16),'aa',filters12{choice16},'rec',filters12{choice16}, ...
    'p',pChosen15,'BA',BA15,'BD',BD15,'N',taps16(choice16));
disp(config1);

%% Local functions for Q13 and Q15
function [level,centres,avgPSD] = image_level13(y,Fa,fs,fp)
    % One-sided PSD in amplitude^2/Hz. All output lengths here are even.
    n = numel(y);
    assert(mod(n,2)==0 && fs+fp<Fa/2);
    full = abs(fft(y)).^2;
    P = full(1:n/2+1)/(Fa*n);
    clear full
    P(2:end-1) = 2*P(2:end-1);
    df = Fa/n;
    last = floor(fp*n/Fa)+1;
    firstImage = ceil((fs-fp)*n/Fa)+1;
    lastImage = floor((fs+fp)*n/Fa)+1;
    basePower = sum(P(1:last))*df;
    imagePower = sum(P(firstImage:lastImage))*df;
    level = 10*log10(imagePower/basePower);
    assert(abs(sum(P)*df-mean(y.^2))<1e-8*mean(y.^2),'Check PSD scaling.');
    % Average into approximately 20 Hz display bins AFTER integration.
    width = round(20/df);
    blocks = floor(numel(P)/width);
    avgPSD = mean(reshape(P(1:blocks*width),width,blocks),1)';
    centres = ((0:blocks-1)'*width+(width-1)/2)*df;
    if blocks*width<numel(P)
        avgPSD(end+1,1) = mean(P(blocks*width+1:end));
        centres(end+1,1) = (blocks*width+n/2)*df/2;
    end
end

function plot_images13(freq,P,rates,fp,Fa,levels,folder)
    blue = [0.05 0.34 0.65]; orange = [0.86 0.32 0.05]; teal = [0 0.42 0.35];
    fig = figure('Name','Q13 - DAC spectra','Color','w','Position',[35 45 1170 810]);
    tl = tiledlayout(2,1,'TileSpacing','loose','Padding','compact');
    title(tl,'Researcher A   |   DAC spectra and ideal hold response','FontSize',16);
    for k = 1:2
        nexttile; fs = rates(k); band = (fs+[-fp fp])/1000;
        yyaxis left; hold on
        patch(band([1 2 2 1]),[-200 -200 -20 -20],[0.92 0.94 0.97],'EdgeColor','none');
        hh = plot(freq{k}/1000,10*log10(max(P{k,1},1e-24)),'Color',blue,'LineWidth',1.1);
        hr = plot(freq{k}/1000,10*log10(max(P{k,2},1e-24)),'Color',orange,'LineWidth',1.1);
        ylabel('One-sided PSD (dB/Hz)'); ylim([-200 -20]); yticks(-200:30:-20);
        set(gca,'YColor',[0.14 0.18 0.24]); grid on
        yyaxis right; ff = (0:10:Fa/2)';
        hs = plot(ff/1000,10*log10(max(sinc(ff/fs).^2,1e-12)), ...
            'Color',teal,'LineWidth',1.4);
        ylim([-120 0]); yticks(-120:20:0); ylabel('Hold power gain (dB)');
        set(gca,'YColor',teal,'FontSize',11,'Box','off','Layer','top');
        xlim([0 Fa/2000]); xticks(0:8:Fa/2000); xlabel('Frequency (kHz)');
        title(sprintf('%g kHz sampling   |   First image %.1f to %.1f kHz   |   %.2f dB before, %.2f dB after', ...
              fs/1000,band(1),band(2),levels(k,1),levels(k,2)),'FontSize',12);
    end
    key = legend([hh hr hs],{'Hold PSD','Filtered PSD','|sinc(f/f_s)|^2'}, ...
                 'Orientation','horizontal','Box','off');
    key.Layout.Tile = 'south';
    exportgraphics(fig,fullfile(folder,'Q13_DAC_spectra.png'),'Resolution',150);
end

function plot_snr15(depths,snrGrid,bits,measured,ref,minBits,folder)
    fig = figure('Name','Q15 - AGC and SNR','Color','w','Position',[50 55 1130 760]);
    tl = tiledlayout(2,1,'TileSpacing','loose','Padding','compact');
    title(tl,'Researcher A   |   Quantisation and clipping at 16 kHz','FontSize',16);
    nexttile; hold on
    palette = [0.52 0.18 0.47;0.85 0.33 0.08;0.1 0.38 0.7;0.05 0.52 0.38;0.11 0.17 0.24];
    for j = numel(depths):-1:1
        curves(j) = plot(1:7,snrGrid(:,j),'-o','LineWidth',1.8,'Color',palette(j,:), ...
                         'MarkerFaceColor',palette(j,:));
    end
    yline(60,'--','60 dB','LabelHorizontalAlignment','left');
    xticks(1:7); xticklabels({'10^{-1}','10^{-2}','10^{-3}','10^{-4}','10^{-5}','10^{-6}','0'});
    xlim([0.9 7.1]); ylim([0 90]); grid on
    xlabel('Allowed fraction p above full scale (seven settings)'); ylabel('SNR (dB)');
    legend(curves,compose('%d bits',depths),'Location','northoutside', ...
        'Orientation','horizontal','Box','off'); set(gca,'FontSize',11,'Box','off');
    nexttile; hold on
    hm = plot(bits,measured,'-o','Color',palette(3,:),'LineWidth',2,'MarkerFaceColor',palette(3,:));
    ht = plot(bits,ref,'--','Color',palette(2,:),'LineWidth',2);
    yline(60,':','60 dB','LabelHorizontalAlignment','left');
    plot(minBits,measured(bits==minBits),'o','Color',palette(4,:),'MarkerSize',13,'LineWidth',2);
    text(minBits-0.25,measured(bits==minBits)+4,sprintf('First pass at %d bits',minBits), ...
         'HorizontalAlignment','right','FontWeight','bold','Color',palette(4,:));
    xticks(bits); xlim([4 16]); ylim([0 105]); grid on
    xlabel('ADC resolution B_A (bits)'); ylabel('SNR (dB)');
    legend([hm ht],{'Measured voice, p = 0','Full-scale sine, 6.02B_A + 1.76'}, ...
        'Location','northoutside','Orientation','horizontal','Box','off');
    set(gca,'FontSize',11,'Box','off');
    exportgraphics(fig,fullfile(folder,'Q15_SNR.png'),'Resolution',150);
end

function write_clips1(clips,names,rate,label,folder)
    % Full excerpts retain their original levels. Use a shared safety gain
    % only if a sample exceeds full scale. Only the quick demo has fades.
    clips = clips/max(1,max(abs(clips),[],'all'));
    for j = 1:size(clips,2)
        audiowrite(fullfile(folder,[names{j} '.wav']),clips(:,j),rate,'BitsPerSample',24);
    end
    % Use the loudest 3-second interval of the first clip for every variant.
    power = sum(reshape(clips(:,1).^2,rate,[]),1);
    [~,start] = max(conv(power,ones(1,3),'valid'));
    demo = clips((start-1)*rate+(1:3*rate),:);
    ramp = 0.5-0.5*cos(linspace(0,pi,round(0.005*rate))');
    demo(1:numel(ramp),:) = demo(1:numel(ramp),:).*ramp;
    demo(end-numel(ramp)+1:end,:) = demo(end-numel(ramp)+1:end,:).*flipud(ramp);
    gap = zeros(round(0.4*rate),size(clips,2));
    demo = [demo;gap];
    audiowrite(fullfile(folder,[label '.wav']),demo(1:end-size(gap,1)),rate,'BitsPerSample',24);
    fprintf('%s.wav: excerpt at %d to %d s, order %s\n',label,59+start,62+start,strjoin(names,', '));
end

%% Local functions for Q11
function H = sos_response(sos,freq,Fa)
    % Multiplication of section responses is equivalent to cascading them.
    H = ones(numel(freq),1);
    for section = 1:size(sos,1)
        b = sos(section,1:3);
        a = sos(section,4:6);
        H = H .* freqz(b,a,freq(:),Fa);
    end
end

function plot_filters11(freq,db,fp,fst,fs,nB,nE,folder)
    blue = [0.02 0.33 0.62];
    orange = [0.82 0.29 0.04];
    green = [0.00 0.42 0.34];
    red = [0.63 0.16 0.26];
    p = fp/1000; s = fst/1000;
    fig11 = figure('Name','Q11 - Low-pass filters','Color','w', ...
                   'Position',[45 45 1120 795]);
    tl = tiledlayout(2,1,'TileSpacing','loose','Padding','compact');
    title(tl,sprintf('Low-pass filters for a %g kHz converter',fs/1000),'FontSize',16);
    for panel = 1:2
        nexttile; hold on
        if panel == 1
            band = freq<=24000;
            xlim([0 24]); ylim([-100 7]); xticks(0:2:24);
            patch([p s s p],[-100 -100 7 7],[0.94 0.95 0.97],'EdgeColor','none');
            plot([0 p],[-1 -1],'--','Color',green,'LineWidth',1.6);
            plot([s 24],[-40 -40],'--','Color',red,'LineWidth',1.6);
            xline(p,':','Color',green,'LineWidth',1.2);
            xline(s,':','Color',red,'LineWidth',1.2);
            text(p-0.3,-16,sprintf('Passband to %.1f kHz',p), ...
                 'HorizontalAlignment','right','Color',green,'FontWeight','bold');
            text(s+0.35,-15,sprintf('Stopband from %.1f kHz',s), ...
                 'Color',red,'FontWeight','bold');
            text(23.7,-35,'Limit  -40 dB','Color',red,'HorizontalAlignment','right');
        else
            band = freq<=fp;
            xlim([0 p]); ylim([-1.12 0.12]); xticks([0:1:floor(p-0.45) p]);
            yticks(-1:0.2:0);
            yline(-1,'--','Color',green,'LineWidth',1.6);
            title('Passband detail   |   Maximum permitted loss of 1 dB','FontSize',13);
        end
        hB = plot(freq(band)/1000,db(band,1),'Color',blue,'LineWidth',2);
        hE = plot(freq(band)/1000,db(band,2),'Color',orange,'LineWidth',1.9);
        if panel == 1
            legend([hB hE],{sprintf('Butterworth   (order %d)',nB), ...
                   sprintf('Elliptic   (order %d)',nE)},'Location','northoutside', ...
                   'Orientation','horizontal','Box','off');
        end
        xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
        set(gca,'FontSize',11,'Box','off','Layer','top'); grid on
    end
    exportgraphics(fig11,fullfile(folder,'Q11_filters.png'),'Resolution',150);
end

%% Local functions for Q10 and Q12
function ratioDB = sampler_asr(x,Fa,edges)
    % The unshifted FFT stores negative frequencies at its end. Count
    % the Nyquist boundary in E(edge) as in Q5. Sum the out-of-band bins
    % directly to preserve accuracy when E(edge) is very close to 1.
    powerBins = abs(fft(x)).^2;
    M = numel(x);
    ratioDB = zeros(size(edges));
    for j = 1:numel(edges)
        m = floor(edges(j)*M/Fa);
        low = sum(powerBins(1:m+1)) + sum(powerBins(M-m+1:M));
        high = sum(powerBins(m+2:M-m));
        ratioDB(j) = 10*log10(high/low);
    end
end

function show_aliasing_example(Fa,fp,folder)
    % Teaching example, separate from the ASR measurements on speech.
    fs = 16000;
    t = (0:round(0.0005*Fa))'/Fa;
    x6 = cos(2*pi*6000*t);
    x10 = cos(2*pi*10000*t);
    d6 = adc_model(x6,Fa/fs,[],Inf,1);
    d10 = adc_model(x10,Fa/fs,[],Inf,1);
    assert(max(abs(d6-d10)) < 1e-10);
    navy = [0.03 0.31 0.59]; orange = [0.84 0.29 0.04];
    ink = [0.10 0.16 0.23]; teal = [0.01 0.44 0.38];
    fig = figure('Name','Q10 - Aliasing','Color','w','Position',[45 45 1100 760]);
    tiledlayout(2,1,'TileSpacing','loose','Padding','compact');
    nexttile;
    plot(1000*t,x6,'Color',navy,'LineWidth',2); hold on
    plot(1000*t,x10,'Color',orange,'LineWidth',1.8);
    plot(1000*(0:numel(d6)-1)/fs,d6,'o','MarkerFaceColor',ink, ...
         'MarkerEdgeColor','w','MarkerSize',9,'LineWidth',1);
    xlabel('Time (ms)'); ylabel('Amplitude');
    xlim([0 0.5]); ylim([-1.2 1.2]); xticks(0:0.05:0.5);
    title('A 6 kHz tone and a 10 kHz tone give the same samples at 16 kHz','FontSize',14);
    legend('6 kHz input','10 kHz input','Shared samples','Orientation','horizontal', ...
           'Box','off','Location','northoutside');
    set(gca,'Box','off','FontSize',11); grid on
    nexttile; hold on
    edge = fp/1000; stop = (fs-fp)/1000;
    patch([0 16 16 0],[0 0 edge edge],[0.91 0.97 0.95],'EdgeColor','none');
    plot([0 8],[0 8],'Color',navy,'LineWidth',2.6);
    plot([8 16],[8 0],'Color',orange,'LineWidth',2.6);
    plot([6 6 10 10],[0 6 6 0],'--','Color',ink,'LineWidth',1.1);
    plot([6 10],[6 6],'o','MarkerSize',8,'MarkerFaceColor',ink,'MarkerEdgeColor','w');
    text(8,5.58,'Both appear at 6 kHz','HorizontalAlignment','center','FontWeight','bold','Color',ink);
    xline(8,':','Nyquist  8 kHz','LabelVerticalAlignment','bottom','LabelHorizontalAlignment','left');
    plot([edge stop],[edge edge],'o','MarkerSize',7,'MarkerFaceColor',teal,'MarkerEdgeColor','w');
    text(edge-0.18,edge+0.42,sprintf('Passband to %.1f kHz',edge), ...
         'HorizontalAlignment','right','Color',teal,'FontWeight','bold');
    text(stop+0.18,edge+0.42,sprintf('Stopband from %.1f kHz',stop), ...
         'HorizontalAlignment','left','Color',teal,'FontWeight','bold');
    text(0.45,5.9,'Wanted audio band','Color',teal,'FontWeight','bold');
    xlabel('Input frequency (kHz)'); ylabel('Apparent frequency (kHz)');
    title('Frequencies above Nyquist fold back into the audio band','FontSize',14);
    xlim([0 16]); ylim([0 8.7]); xticks(0:2:16); yticks([0 2 4 6 8]);
    set(gca,'Box','off','FontSize',11,'Layer','top'); grid on
    exportgraphics(fig,fullfile(folder,'Q10_aliasing.png'),'Resolution',150);
end

%% Local functions for Q7
function verify_q7()
    sos = [0.5 0.5 0 1 0 0];
    mc = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';
    w = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';
    fprintf('\nQ7: converter checks from page 12\n');

    % DAC, rows 1-3. Check both outputs in row 1.
    x = [1; -0.5; 0.25];
    [xc,xs] = dac_model(x,3,[],Inf,1);
    held = [1 1 1 -0.5 -0.5 -0.5 0.25 0.25 0.25]';
    assert(isequal(xs,held),'Q7: incorrect hold output xs.');
    check_row(1,'DAC hold',xc,held);
    xc = dac_model(x,3,sos,Inf,1);
    check_row(2,'DAC filter',xc,[0.5 1 1 0.25 -0.5 -0.5 -0.125 0.25 0.25]');
    [~,~,xq] = dac_model([0.3;-0.71;1.2],1,[],3,1.5);
    check_row(3,'DAC quantiser',xq,[1/3; -2/3; 0.5]);

    % ADC, rows 4-8. The ideal sampler must preserve -1.30.
    check_row(4,'ADC sampling',adc_model(mc,2,[],Inf,1),[0.3 -0.42 -1.3 0.9]');
    check_row(5,'ADC 3 bits',adc_model(mc,2,[],3,1),[0.25 -0.5 -1 0.75]');
    check_row(6,'ADC filter',adc_model(mc,2,sos,Inf,1),[0.15 0.145 -0.175 0.48]');
    check_row(7,'ADC 4 bits',adc_model(mc,2,sos,4,1),[0.125 0.125 -0.125 0.5]');
    check_row(8,'ADC gain 2',adc_model(mc,2,[],3,2),[0.25 -0.375 -0.5 0.375]');

    % AGC, row 9. Use exact levels instead of the table's rounded gains.
    gains = [agc_gain(w,0.1); agc_gain(w,0.3); agc_gain(w,0)];
    check_row(9,'AGC',gains,[1/0.45; 1/0.35; 1/0.5]);
    fprintf('Q7: all 9 checks passed.\n');
end

function check_row(row,name,actual,expected)
    assert(isequal(size(actual),size(expected)) && max(abs(actual-expected)) < 1e-12, ...
        'Q7 row %d (%s) failed. Expected %s, got %s.', ...
        row,name,mat2str(expected'),mat2str(actual'));
    fprintf('  %d  %-14s PASS   %s\n',row,name,mat2str(actual',5));
end

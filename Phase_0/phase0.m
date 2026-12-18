%% Phase 0 - The two voices
% Q1 to Q6. Keep to_fine_grid.m beside this script. Put both original WAV
% files here or in the MATLAB current folder. Figures are saved here too.
% Phase 1 inputs left in the workspace: ac, sc and Fa.

%% Q1 - Inspect the recordings before selecting one channel
voiceFolder = fileparts(mfilename('fullpath'));
if ~isfile(fullfile(voiceFolder, 'ResearcherA.wav'))
    voiceFolder = pwd;
end

[A, frA] = read_voice(fullfile(voiceFolder, 'ResearcherA.wav'));
[B, frB] = read_voice(fullfile(voiceFolder, 'ResearcherB.wav'));
assert(frA == frB, 'The recordings have different sampling rates.');
assert(numel(A) == numel(B), 'The recordings have different lengths.');
fr = frA;  % Recording rate. The converter rate fs is chosen in Phase 1.

%% Q2 - Time axis and speech activity
N = numel(A);
t = (0:N-1)' / fr;               % Sample 1 in MATLAB is at t = 0 s
duration_s = N / fr;

% Estimate voice activity independently for the two recordings.
frameLen = round(0.050 * fr);     % 50 ms = 2400 samples at 48 kHz
threshold_dB = -45;              % RMS relative to unit amplitude (dBFS)
numFrames = ceil(N / frameLen);
levelA = zeros(numFrames,1);
levelB = zeros(numFrames,1);

for k = 1:numFrames
    first = (k-1)*frameLen + 1;
    last = min(k*frameLen, N);    % Include the final partial frame
    levelA(k) = 10*log10(mean(A(first:last).^2) + eps);
    levelB(k) = 10*log10(mean(B(first:last).^2) + eps);
end

activeA = levelA > threshold_dB;
activeB = levelB > threshold_dB;
overlap = activeA & activeB;     % Test BEFORE grouping the speaking turns
fprintf('\nQ2: %d overlapping frames out of %d at %g dBFS.\n', ...
        nnz(overlap), numFrames, threshold_dB);
fprintf('A only: %d | B only: %d | Neither: %d\n', ...
        nnz(activeA & ~activeB), nnz(activeB & ~activeA), nnz(~activeA & ~activeB));

% Group consecutive active frames by speaker, ignoring pauses within a turn.
% 0 = quiet, 1 = A, 2 = B, 3 = both. Any overlap remains visible.
speaker = double(activeA) + 2*double(activeB);
idx = find(speaker > 0);
changes = find(diff(speaker(idx)) ~= 0);
firstFrame = idx([1; changes+1]);
lastFrame = idx([changes; numel(idx)]);
who = speaker(firstFrame);
start_s = (firstFrame-1) * frameLen / fr;
stop_s = min(lastFrame * frameLen / fr, duration_s);
names = ["A"; "B"; "Both"];
turns = table(names(who), start_s, stop_s, ...
              'VariableNames', {'Speaker','Start_s','End_s'});
disp(turns);

%% Q2 - Overlay the two recordings and enlarge the last few turns
fig = figure('Color','w','Position',[60 60 1280 680],'Name','Phase 0 - Q2');
tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
colors = [0.02 0.33 0.62; 0.81 0.30 0.05; 0.50 0.17 0.60];
nexttile([2 1]);
plot(t,A,'Color',colors(1,:));
hold on
plot(t,B,'Color',colors(2,:));
xlim([0 duration_s]);
ylim([-0.35 0.41]);
mark_turns(start_s,stop_s,who,colors,names,0.35,0.03);
title('Speaking turns over the full conversation','FontSize',15);
ylabel('Normalized amplitude');
xlabel('Time (s)');
legend('Researcher A','Researcher B','Location','southwest', ...
       'Orientation','horizontal','Box','off');
grid on
set(gca,'FontSize',11,'Box','off');

nexttile;
tail = t >= duration_s-9;
plot(t(tail),A(tail),'Color',colors(1,:));
hold on
plot(t(tail),B(tail),'Color',colors(2,:));
xlim([duration_s-9 duration_s]);
peak = max([abs(A(tail)); abs(B(tail))]);
ylim([-1.1 1.5]*peak);
mark_turns(start_s,stop_s,who,colors,names,1.12*peak,0.18*peak);
title('Final 9 seconds','FontSize',13);
ylabel('Normalized amplitude');
xlabel('Time (s)');
grid on
set(gca,'FontSize',11,'Box','off');
exportgraphics(fig,fullfile(fileparts(mfilename('fullpath')), ...
               'Q2_voices.png'),'Resolution',150);

%% Q3 - One-sided magnitude spectra of the full recordings
% The 50 ms frames were only used in Q2. Use all N samples for each FFT.
df = fr / N;                        % Frequency spacing in Hz
f = (0:floor(N/2))' * df;           % f(1) is DC, since MATLAB starts at 1
fprintf('\nQ3: N = %d, fr = %d Hz, duration = %.9f s\n',N,fr,N/fr);
fprintf('Bin spacing = %.10f Hz. One-sided bins = %d.\n',df,numel(f));

% Normalize by N. Keep nonnegative frequencies and combine each pair.
magA = abs(fft(A)) / N;
magB = abs(fft(B)) / N;
magA = magA(1:numel(f));
magB = magB(1:numel(f));
% DC has no partner. For even N the Nyquist bin has no partner either.
paired = 2:ceil(N/2);
magA(paired) = 2 * magA(paired);
magB(paired) = 2 * magB(paired);
clear paired

% A unit-amplitude cosine centered on a positive, non-Nyquist bin is 0 dB.
magA_dB = 20*log10(max(magA,eps));
magB_dB = 20*log10(max(magB,eps));

fig3 = figure('Color','w','Position',[60 60 1240 760],'Name','Phase 0 - Q3');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot_spectra(f,magA_dB,magB_dB,fr/2,10);
nexttile;
plot_spectra(f,magA_dB,magB_dB,1000,1);
exportgraphics(fig3,fullfile(fileparts(mfilename('fullpath')), ...
               'Q3_spectra.png'),'Resolution',150);

%% Q4 - Fundamental frequency of two voiced segments
% Use exactly 50 ms from the recording times specified in the handout.
L = round(0.050 * fr);
firstA = round(66.600 * fr) + 1;     % t = 0 corresponds to MATLAB index 1
firstB = round(173.075 * fr) + 1;
segA = A(firstA:firstA+L-1);
segB = B(firstB:firstB+L-1);

fig4 = figure('Color','w','Position',[50 50 1350 740],'Name','Phase 0 - Q4');
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
fprintf('\nQ4: %d samples per segment, native FFT spacing = %.1f Hz\n',L,fr/L);
[lagA,F0freqA] = measure_pitch(segA,fr,'A',66.600,[0.02 0.33 0.62]);
[lagB,F0freqB] = measure_pitch(segB,fr,'B',173.075,[0.81 0.30 0.05]);
T0_ms = 1000 * [lagA; lagB] / fr;
F0_time_Hz = fr ./ [lagA; lagB];
F0_spectrum_Hz = [F0freqA; F0freqB];
pitchResults = table(["A";"B"],[lagA;lagB],T0_ms,F0_time_Hz,F0_spectrum_Hz, ...
    'VariableNames',{'Researcher','Period_samples','T0_ms','F0_time_Hz','F0_spectrum_Hz'});
disp(pitchResults);
exportgraphics(fig4,fullfile(fileparts(mfilename('fullpath')), ...
               'Q4_pitch.png'),'Resolution',150);

%% Q5 - Cumulative energy of each FULL recording (reuse the FFT from Q3)
% EA and EB are fractions in [0,1]. The plot and table use percentages.
EA = cumulative_energy(magA,N);
EB = cumulative_energy(magB,N);

% Smallest actual DFT bin whose cumulative energy reaches 99 percent.
idx99A = find(EA >= 0.99,1,'first');
idx99B = find(EB >= 0.99,1,'first');
f99A = f(idx99A);
f99B = f(idx99B);

% For a cutoff between bins, include exactly those with |fk| <= cutoff.
i34 = find(f <= 3400,1,'last');
i40 = find(f <= 4000,1,'last');
kept34 = 100 * [EA(i34); EB(i34)];
above34 = 100 - kept34;
kept40 = 100 * [EA(i40); EB(i40)];
energyResults = table(["A";"B"],[f99A;f99B],kept34,above34,kept40, ...
    'VariableNames',{'Researcher','F99_Hz','UpTo3400_pct','Above3400_pct','UpTo4000_pct'});
fprintf('\nQ5: cumulative energy of the complete recordings\n');
disp(energyResults);

fig5 = figure('Color','w','Position',[60 60 1210 780],'Name','Phase 0 - Q5');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
% The DC bin is counted in the energy even though the log axis starts at 50 Hz.
plot_energy(f,EA,EB,[50 fr/2],[0 103],colors);
title('Cumulative energy of the full recordings');
subtitle(sprintf('Energy above 3400 Hz:   A  %.2f%%      B  %.2f%%',above34(1),above34(2)));
legend('Researcher A','Researcher B','Location','southeast','Box','off');

nexttile;
% Magnify the top of the same curves to show both 99 percent crossings.
zoomLow = 0.8 * min(f99A,f99B);
zoomHigh = min(fr/2,1.25 * max(f99A,f99B));
plot_energy(f,EA,EB,[zoomLow zoomHigh],[97 100.15],colors);
yline(99,'--','99%','LabelHorizontalAlignment','left', ...
      'LabelVerticalAlignment','bottom','HandleVisibility','off');
plot(f99A,100*EA(idx99A),'o','Color',colors(1,:), ...
    'MarkerSize',8,'MarkerFaceColor','w','LineWidth',2);
plot(f99B,100*EB(idx99B),'o','Color',colors(2,:), ...
    'MarkerSize',8,'MarkerFaceColor','w','LineWidth',2);
title('First frequency containing 99% of the energy');
subtitle(sprintf('Researcher A: %.1f Hz      Researcher B: %.1f Hz',f99A,f99B));
exportgraphics(fig5,fullfile(fileparts(mfilename('fullpath')), ...
               'Q5_energy.png'),'Resolution',150);

%% Q6 - Reconstruct both voices on the 192 kHz analog simulation grid
Fa = 192000;
R = Fa/fr;                          % Four grid points per recording sample
ac = to_fine_grid(A,R);
gainA = 0.9 / max(abs(ac));
ac = gainA * ac;
sc = to_fine_grid(B,R);
gainB = 0.2 / max(abs(sc));
sc = gainB * sc;

% Use the SAME gain on the recording and on its fine-grid representation.
errA = max(abs(ac(1:R:end) - gainA*A));
errB = max(abs(sc(1:R:end) - gainB*B));
fprintf('\nQ6: fr = %d Hz, Fa = %d Hz, R = %d, %d fine samples per voice\n', ...
        fr,Fa,R,numel(sc));
fprintf('A: gain %.10f, peak %.6f, max sample error %.3g\n', ...
        gainA,max(abs(ac)),errA);
fprintf('B: gain %.10f, peak %.6f, max sample error %.3g\n', ...
        gainB,max(abs(sc)),errB);
assert(max(errA,errB)<1e-10,'Original samples were not preserved.');

%% Q6a - Compare the B recording and the reconstructed curve
tStart = 173.075;
i0 = round(tStart*fr);              % Zero-based recording index
fig6a = figure('Color','w','Position',[60 60 1240 760],'Name','Q6 - Time');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
for span_ms = [20 1]
    nr = (0:round(span_ms*fr/1000)-1)';
    nf = (0:round(span_ms*Fa/1000)-1)';
    nexttile;
    stems = stem(1000*nr/fr,gainB*B(i0+nr+1),'Marker','none', ...
                 'Color',[0.91 0.57 0.28],'LineWidth',0.55);
    hold on
    curve = plot(1000*nf/Fa,sc(R*i0+nf+1),'Color',colors(1,:),'LineWidth',1.6);
    if span_ms == 1
        set(stems,'Marker','o','MarkerFaceColor',colors(2,:), ...
            'MarkerEdgeColor',colors(2,:),'MarkerSize',4);
        uistack(stems,'top');
    end
    xlim([0 span_ms]);
    ylim(1.3*[-1 1]*max(abs(sc(R*i0+nf+1))));
    title(sprintf('Researcher B   |   First %d ms starting at %.3f s',span_ms,tStart));
    xlabel('Time from segment start (ms)'); ylabel('Scaled amplitude');
    legend([curve stems],{'Fine grid (192 kHz)','Scaled samples (48 kHz)'}, ...
           'Location','northeastoutside','Box','off');
    grid on
    set(gca,'Box','off','FontSize',11);
end
exportgraphics(fig6a,fullfile(fileparts(mfilename('fullpath')), ...
               'Q6_time.png'),'Resolution',150);

%% Q6b and Q6c - Compare spectra and energies over the full B recording
% Divide each FFT by its own sampling rate (time step times the DFT).
% Duration is unchanged, so both spectra have the same bin spacing.
Erec = sum((gainB*B).^2)/fr;
Efine = sum(sc.^2)/Fa;
M = numel(sc);
magFine = abs(fft(sc))/Fa;
magRec = abs(fft(gainB*B))/fr;

% Bins strictly outside [-fr/2,+fr/2] form one contiguous block in the
% unshifted M-point DFT. Sum them directly to avoid cancellation in 1-E.
outside = sum(magFine(N/2+2:M-N/2).^2);
above24_dB = 10*log10(outside / sum(magFine.^2));
lowError = max(abs(magRec(1:N/2) - magFine(1:N/2)));
fprintf('Scaled B: energy at fr = %.14g, energy at Fa = %.14g\n',Erec,Efine);
fprintf('Relative energy difference: %.3g\n',abs(Efine-Erec)/Erec);
fprintf('Energy fraction above %.0f Hz = %.2f dB\n',fr/2,above24_dB);
fprintf('Max magnitude difference below %.0f Hz = %.3g\n',fr/2,lowError);

% The DTFT of the recording repeats every 48 kHz. Show its first two
% periods on the same 0 to 96 kHz axis as the fine-grid spectrum.
% Peak traces are for display only. All metrics above use EVERY DFT bin.
fig6b = figure('Color','w','Position',[60 60 1240 730],'Name','Q6 - Frequency');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
[fRecPlot,recPlot] = band_peaks([magRec;magRec;magRec(1)],fr/N);
[fFinePlot,finePlot] = band_peaks(magFine(1:M/2+1),Fa/M);
plot(fRecPlot,recPlot,'Color',colors(2,:),'LineWidth',2.2);
hold on
plot(fFinePlot,finePlot,'--','Color',colors(1,:),'LineWidth',1.5);
xline(fr/2,':','24 kHz','HandleVisibility','off');
xlim([0 Fa/2]); xticks(0:12000:Fa/2);
ax = gca; ax.XAxis.Exponent = 0;
title('Researcher B   |   Spectral copies of the recording');
subtitle('Full duration, peak per group of 512 bins for display');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB re 1 s)');
legend('48 kHz recording, periodic spectrum','192 kHz fine grid', ...
       'Location','east','Box','off');
grid on
set(gca,'Box','off','FontSize',11);

% Use all bins here. The traces coincide below the original Nyquist limit.
nexttile;
plot(f,20*log10(max(magRec(1:N/2+1),realmin)),'Color',colors(2,:));
hold on
plot(f,20*log10(max(magFine(1:N/2+1),realmin)), ...
     '--','Color',colors(1,:));
xlim([0 fr/2]); xticks(0:3000:fr/2);
ax = gca; ax.XAxis.Exponent = 0;
title('Original baseband   |   All DFT bins');
subtitle('The two spectra agree below 24 kHz. The old Nyquist coefficient is split at the boundary.');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB re 1 s)');
grid on
set(gca,'Box','off','FontSize',11);
exportgraphics(fig6b,fullfile(fileparts(mfilename('fullpath')), ...
               'Q6_spectrum.png'),'Resolution',150);
clear magFine magRec

%% Local functions
function [freqHz,peakDB] = band_peaks(mag,spacing)
    % Preserve narrow peaks when millions of values share a plot.
    groupSize = 512;
    count = numel(mag);
    pad = mod(-count,groupSize);
    blocks = reshape([mag; zeros(pad,1)],groupSize,[]);
    [peakValues,where] = max(blocks,[],1);
    freqHz = ((0:numel(where)-1)*groupSize + where-1)' * spacing;
    peakDB = 20*log10(max(peakValues',realmin));
end

function E = cumulative_energy(mag,N)
    % In Q3, each interior magnitude was doubled: mag = 2*abs(Xk)/N.
    % A conjugate pair contributes 2*abs(Xk/N)^2 = mag^2/2.
    % Leave DC and (for even N) Nyquist at their full squared values.
    binPower = mag.^2;
    binPower(2:ceil(N/2)) = binPower(2:ceil(N/2)) / 2;
    running = cumsum(binPower);
    E = running / running(end);     % The common scale cancels in the ratio
end

function plot_energy(f,EA,EB,xRange,yRange,colors)
    % Thin only the display on a logarithmic grid. All calculations use
    % every DFT bin. Keep the exact 99 percent crossings in the plot.
    first = find(f >= xRange(1),1);
    last = find(f <= xRange(2),1,'last');
    points = round(logspace(log10(first),log10(last),12000))';
    points = unique([points; find(EA>=0.99,1); find(EB>=0.99,1)]);
    semilogx(f(points),100*EA(points),'Color',colors(1,:),'LineWidth',2);
    hold on
    semilogx(f(points),100*EB(points),'Color',colors(2,:),'LineWidth',2);
    xlim(xRange); ylim(yRange);
    if xRange(1) == 50
        xticks([50 100 200 500 1000 2000 5000 10000 24000]);
        xline(3400,'--','3400 Hz','LabelOrientation','horizontal', ...
            'LabelHorizontalAlignment','left','LabelVerticalAlignment','middle', ...
            'HandleVisibility','off');
        xline(4000,':','4000 Hz','LabelOrientation','horizontal', ...
            'LabelHorizontalAlignment','right','LabelVerticalAlignment','middle', ...
            'LineWidth',1.4,'HandleVisibility','off');
    else
        ticks = ceil(xRange(1)/500)*500:500:xRange(2);
        xticks(ticks(1:ceil(numel(ticks)/10):end));
    end
    xticklabels(compose('%.0f',xticks));
    xlabel('Frequency (Hz)'); ylabel('Cumulative energy (%)');
    grid on
    set(gca,'FontSize',11,'Box','off','XMinorGrid','off');
end

function [lag,F0freq] = measure_pitch(x,fr,label,startTime,color)
    L = length(x);
    n = (0:L-1)';
    t_ms = 1000*n/fr;

    % (a) Which shift best aligns the waveform with a copy of itself?
    % Use the same broad voice range (85 to 255 Hz) for both recordings.
    lags = ceil(fr/255):floor(fr/85);
    similarity = zeros(size(lags));
    y = x - mean(x);
    for k = 1:numel(lags)
        d = lags(k);
        u = y(1:end-d);
        v = y(1+d:end);
        similarity(k) = (u' * v) / (norm(u) * norm(v));
    end
    [best,index] = max(similarity);
    lag = lags(index);
    period_ms = 1000*lag/fr;
    F0time = fr/lag;

    % (b) Independently estimate spacing from peaks in the spectrum.
    % A Hann window reduces leakage. Zero padding samples the spectrum
    % every 1 Hz, while the 50 ms observation still has 20 Hz native bins.
    window = 0.5 - 0.5*cos(2*pi*n/L);
    nfft = fr;
    freq = (0:1500)';
    X = fft(x .* window,nfft);
    amp = 2*abs(X(1:numel(freq))) / sum(window);
    amp(1) = amp(1)/2;
    spectrum = 20*log10(max(amp,eps));

    % For these clips, use prominent peaks within 20 dB of the strongest.
    % Keep the largest peak within +/-80 Hz to reject nearby small ripples.
    peakMask = (spectrum == movmax(spectrum,[80 80])) & ...
               (spectrum >= max(spectrum)-20) & (freq >= 85);
    harmonicHz = freq(peakMask);
    assert(numel(harmonicHz)>=2,'Too few harmonic peaks to measure spacing.');
    F0freq = mean(diff(harmonicHz));
    fprintf('%s: lag = %d samples, similarity = %.3f, peaks (Hz):',label,lag,best);
    fprintf(' %d',harmonicHz);
    fprintf('\n');

    % Mark a prominent feature and its counterpart one estimated period later.
    nexttile;
    plot(t_ms,x,'Color',color,'LineWidth',0.9);
    hold on
    middle = round(L/4):round(L/2);
    [~,p] = max(abs(x(middle)));
    marks = middle(p) + [0 lag];
    plot(t_ms(marks),x(marks),'o','Color',color,'MarkerFaceColor','w','LineWidth',1.6);
    for j = marks
        plot([t_ms(j) t_ms(j)],[x(j) 0.172],'--','Color',color);
    end
    plot(t_ms(marks),[0.172 0.172],'-|','Color',color,'LineWidth',1.5);
    text(mean(t_ms(marks)),0.19,sprintf('%.2f ms',period_ms), ...
        'HorizontalAlignment','center','FontWeight','bold','Color',color);
    xlim([0 50]); ylim([-0.17 0.21]); xticks(0:5:50);
    xlabel('Time from segment start (ms)'); ylabel('Normalized amplitude');
    title(sprintf('Researcher %s   |   Waveform at %.3f s',label,startTime));
    subtitle(sprintf('Repeat interval: %d samples     F_0 = %.2f Hz',lag,F0time));
    grid on
    set(gca,'Box','off','FontSize',11);

    nexttile;
    plot(freq,spectrum,'Color',color,'LineWidth',1.1);
    hold on
    peakDB = spectrum(peakMask);
    plot(harmonicHz,peakDB,'o','Color',color,'MarkerFaceColor','w','LineWidth',1.4);
    for j = 1:min(3,numel(harmonicHz))
        text(harmonicHz(j),peakDB(j)+4,sprintf('%d',harmonicHz(j)), ...
            'HorizontalAlignment','center','FontWeight','bold','Color',color);
    end
    xlim([0 1500]); ylim([-95 -10]); xticks(0:250:1500);
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB re 1)');
    title(sprintf('Researcher %s   |   Harmonic peaks',label));
    subtitle(sprintf('Mean spacing of %d marked peaks: %.2f Hz',numel(harmonicHz),F0freq));
    grid on
    set(gca,'Box','off','FontSize',11);
end

function plot_spectra(f,a,b,upperHz,bandHz)
    % Draw every FFT bin in the requested range. Add peak traces so that
    % the millions of overlapping points do not hide one recording.
    keep = f <= upperHz;
    hz = f(keep);
    a = a(keep);
    b = b(keep);
    plot(hz,a,'Color',[0.73 0.84 0.94]);
    hold on
    plot(hz,b,'Color',[0.98 0.84 0.72]);

    % Display only: the extra traces show the highest bin in each band.
    % This does not affect the FFT values, frequency axis or bin spacing.
    group = min(floor(hz / bandHz) + 1,ceil(upperHz / bandHz));
    centers = ((1:max(group))' - 0.5) * bandHz;
    pa = plot(centers,accumarray(group,a,[],@max),'Color',[0.02 0.33 0.62]);
    pb = plot(centers,accumarray(group,b,[],@max),'Color',[0.81 0.30 0.05]);
    set([pa pb],'LineWidth',0.9);
    xlim([0 upperHz]);
    ax = gca;
    ax.XAxis.Exponent = 0;           % Show Hz directly on the exported plot
    if upperHz == 24000
        xticks(0:3000:24000);
    end
    xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB re 1)');
    title(sprintf('One-sided spectrum   |   0 to %g Hz',upperHz));
    subtitle(sprintf('Light traces show all FFT bins. Dark traces show the peak in each %g Hz band.',bandHz));
    legend([pa pb],{'Researcher A','Researcher B'}, ...
           'Location','northeast','Orientation','horizontal','Box','off');
    grid on
    set(gca,'FontSize',11,'Box','off');
end

function mark_turns(starts,stops,who,colors,names,y,dy)
    limits = xlim;
    for j = 1:numel(who)
        left = max(starts(j),limits(1));
        right = min(stops(j),limits(2));
        if right <= left
            continue
        end
        c = colors(who(j),:);
        plot([left right],[y y],'Color',c,'LineWidth',4,'HandleVisibility','off');
        if right-left > 0.012*diff(limits)
            text((left+right)/2,y+dy,names(who(j)),'Color',c, ...
                'FontWeight','bold','HorizontalAlignment','center');
        end
    end
end

function [voice, fr] = read_voice(filename)
    info = audioinfo(filename);
    [samples, fr] = audioread(filename);
    [N, channels] = size(samples);
    duration_s = N / fr;

    % audioread returns normalized doubles for these signed PCM files.
    % A range of 2 divided into 2^bits steps gives the size of one LSB.
    step = 2 / 2^info.BitsPerSample;
    voice = samples(:, 1);
    [~, name, ext] = fileparts(filename);
    fprintf('\n%s%s\n', name, ext);
    fprintf('  Recording rate      %d Hz\n', fr);
    fprintf('  Samples per channel %d\n', N);
    fprintf('  Channels            %d\n', channels);
    fprintf('  Duration            %.9f s\n', duration_s);
    fprintf('  PCM resolution      %d bits\n', info.BitsPerSample);

    for c = 2:channels
        difference = abs(samples(:, c) - voice);
        fprintf('  Ch. %d vs 1          %d differences, maximum %.6g LSB\n', ...
            c, nnz(difference), max(difference) / step);
        assert(all(difference <= step), ...
            'Channel %d differs from channel 1 by more than one LSB.', c);
    end
    fprintf('  Using channel 1.\n');
end

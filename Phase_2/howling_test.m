function [trials,crit] = howling_test(P,hc,sB,folder)
%HOWLING_TEST Q23. Simulated feedback only. The same noise is used in each run.
    fs=P.fs; D=P.D; M=10*fs; K=M/D;
    L=P; L.BA=Inf; L.BD=Inf;
    h=sound_system([1;zeros(2*D-1,1)],hc,[],0,L);
    assert(norm(h(D+1:end))/norm(h)<1e-10);
    % The positive-real crossings of H(exp(jw))*exp(-jwD) are candidate modes.
    H=fft(h,2^19); H=H(1:end/2+1);
    f=(0:numel(H)-1)'*fs/2^19;
    loop=H.*exp(-2i*pi*f*D/fs);
    k=find(imag(loop(1:end-1))>=0 & imag(loop(2:end))<0 & real(loop(1:end-1))>0);
    u=imag(loop(k))./(imag(loop(k))-imag(loop(k+1)));
    gains=real(loop(k)).*(1-u)+real(loop(k+1)).*u;
    [~,best]=max(gains);
    j=k(best);
    lag=(0:numel(h)-1)'+D;
    Hloop=@(freq) sum(h.*exp(-2i*pi*freq*lag/fs));
    fmode=fzero(@(freq) imag(Hloop(freq)),[f(j),f(j+1)]);
    exact=-20*log10(real(Hloop(fmode)));
    [peak,ip]=max(abs(H));
    stream=RandStream('mt19937ar','Seed',23);
    mic=0.0152*randn(stream,M*P.OSR,1);
    mic(1:2*P.Fa)=mic(1:2*P.Fa)+sB(1:2*P.Fa);
    % Measure growth of the dominant mode after speech stops. A narrow
    % projection avoids confusing the noise floor with a growing tone.
    offsets=(-0.75:0.25:0.75)';
    sweep=exact+offsets;
    growth=zeros(size(sweep));
    for ii=1:numel(sweep)
        d=simulate_loop(10^(sweep(ii)/20),P,hc,mic);
        [~,~,t,mode]=trace_levels(d,P,fmode);
        growth(ii)=fit_line(t,mode,t>=2.4 & t<6.5);
    end
    ix=find(growth>0,1);
    assert(~isempty(ix)&&ix>1,'No transition in the Q23 sweep.');
    lo=sweep(ix-1); hi=sweep(ix);
    % The sweep brackets onset. Refine by enforcing the loop phase condition.
    assert(lo<=exact+0.25 && hi>=exact-0.25);
    gcrit=10^(exact/20);
    crit=table(gcrit,exact,fmode,lo,hi,f(ip),-20*log10(peak), ...
        'VariableNames',{'gcrit','gcrit_dB','Mode_Hz','Last_non_growing_dB', ...
        'First_growing_dB','Channel_peak_Hz','Inverse_peak_dB'});
    writetable(crit,fullfile(folder,'Q23_threshold.csv'));
    writetable(table(sweep,growth,'VariableNames',{'Gain_dB','Mode_growth_dB_s'}), ...
        fullfile(folder,'Q23_sweep.csv'));
    gainDB=[-6;-1;1;3]; gain=gcrit*10.^(gainDB/20);
    freq=nan(4,1); slope=freq; theory=freq; startSec=freq; stopSec=freq;
    levels=zeros(K,4); tones=levels;
    names={'minus6','minus1','plus1','plus3'};
    % Phase derivative includes acoustic and filter delays in addition to D.
    effectiveLag=real(sum(lag.*h.*exp(-2i*pi*fmode*lag/fs))/Hloop(fmode));
    for ii=1:4
        d=simulate_loop(gain(ii),P,hc,mic);
        [levels(:,ii),~,t,tones(:,ii)]=trace_levels(d,P,fmode);
        out=d/max(1,max(abs(d)));
        audiowrite(fullfile(folder,['Q23_' names{ii} 'dB.wav']),out,fs,'BitsPerSample',24);
        if gainDB(ii)>0
            first=find(t>=2,1);
            last=find(t>=2 & tones(:,ii)>-9,1);
            if isempty(last), last=K; else, last=last-1; end
            assert(last-first>=2,'Too few frames before saturation.');
            sel=first:last;
            startSec(ii)=(first-1)*D/fs; stopSec(ii)=last*D/fs;
            slope(ii)=fit_line(t,tones(:,ii),sel);
            theory(ii)=gainDB(ii)*fs/effectiveLag;
            % Use the final two seconds to resolve the sustained tone.
            seg=d(end-2*fs+1:end);
            win=0.5-0.5*cos(2*pi*(0:numel(seg)-1)'/(numel(seg)-1));
            F=abs(fft(win.*seg,2^18)); [~,imax]=max(F(2:2^17));
            freq(ii)=imax*fs/2^18;
        end
    end
    trials=table(gainDB,gain,freq,slope,theory,startSec,stopSec,'VariableNames', ...
        {'Offset_dB','Gain','Growing_tone_Hz','Measured_dB_s','Predicted_dB_s','Fit_start_s','Fit_stop_s'});
    writetable(trials,fullfile(folder,'Q23_howling.csv'));
    writetable(array2table([t levels tones],'VariableNames',{'Time_s','Level_m6','Level_m1', ...
        'Level_p1','Level_p3','Mode_m6','Mode_m1','Mode_p1','Mode_p3'}),fullfile(folder,'Q23_frames.csv'));
    fig=echo_figure('Q23 - Feedback',740);
    tl=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
    title(tl,sprintf('Q23    |    Feedback onset at %.2f dB    /    %.1f Hz',exact,fmode));
    nexttile; plot(t,levels); grid on; xlim([0 10]); ylim([-60 0]);
    ylabel('Frame RMS (dB re 1)'); xlabel('Time (s)');
    xline(2,'--','Speech ends','HandleVisibility','off');
    legend('-6 dB','-1 dB','+1 dB','+3 dB','Location','southeast','NumColumns',4);
    title('Microphone level in 100 ms frames');
    nexttile; plot(t,tones); grid on; xlim([2 10]); ylim([-110 0]);
    xlabel('Time (s)'); ylabel('Mode amplitude (dB re 1)');
    title('Tone growth before saturation');
    echo_export(fig,folder,'Q23_howling');
end

function d=simulate_loop(g,P,hc,mic)
    D=P.D; L=P.OSR*D; K=numel(mic)/L;
    d=zeros(D*K,1); prev=zeros(D,1); feed=prev; tail=zeros(L,1);
    for b=1:K
        ix=(b-1)*D+(1:D); jj=(b-1)*L+(1:L);
        x=min(1,max(-1,g*feed));
        now=mic(jj);
        pair=sound_system([prev;x],hc,[tail;now],0,P);
        feed=pair(D+1:end); d(ix)=feed;
        prev=x; tail=now;
    end
end

function [level,amp,t,mode]=trace_levels(d,P,fmode)
    blocks=reshape(d,P.D,[]);
    t=((0:size(blocks,2)-1)'+0.5)*P.D/P.fs;
    level=10*log10(mean(blocks.^2,1)'+realmin);
    tone=exp(-2i*pi*fmode*(0:P.D-1)/P.fs);
    amp=2*abs(tone*blocks)'/P.D;
    mode=20*log10(amp+realmin);
end

function slope=fit_line(t,y,sel)
    p=polyfit(t(sel),y(sel),1); slope=p(1);
end

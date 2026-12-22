function extensions(a,b,s,fs,out)
% B6: matched data for causal sample updates and periodic block replacement.
rng(706,'twister'); N=numel(a); M=2*fs; L=fs/100;
x=0.12*randn(4*M,1); y=filter(a,1,x); z=filter(b,1,x);
y(2*M+1:end)=z(2*M+1:end);
dt=M+(1:M); talk=s(1:M);
talk=talk*norm(y(dt))/norm(talk);
d=y+0.002*randn(size(x)); d(dt)=d(dt)+talk;
nf=numel(x)/L; score=zeros(nf,3); w=zeros(N,1); wb=w; frozen=w;
hist=zeros(N-1,1); mu=0.5;
for j=1:nf
    ix=(j-1)*L+(1:L); actual=a;
    if j>2*M/L, actual=b; end
    [w,hist]=nlms_frame(x(ix),d(ix),w,hist,mu);
    if mod(j*L,M)==0
        seg=j*L-M+(1:M);
        wb=ls_channel(x(seg),d(seg),N,0);
        if j*L~=2*M, frozen=wb; end
    end
    score(j,:)=20*log10(vecnorm([w wb frozen]-actual)/norm(actual)+eps);
end
t=(1:nf)'*L/fs;
writetable(array2table([t score],'VariableNames',{'Time_s','NLMS_dB','Block_dB','Block_skip_DT_dB'}),fullfile(out,'B6_tracking.csv'));
fig=echo_figure('B6',480);
stairs(t,score,'LineWidth',1.1); grid on; xlabel('Time (s)'); ylabel('Misalignment (dB)');
xline(2,':','Double talk'); xline(4,':','Room change'); xline(6,':','Block update');
legend('NLMS','Block LS','Block LS skipping double talk','Location','southwest');
title('B6 | Causal estimates, 2 s blocks and 10 ms checkpoints');
echo_export(fig,out,'B6_tracking');
% B7: no direct external far end in the unmodified PA loop.
D=80; g=0.55; K=3*fs; s=s(1:K); s=0.02*s/std(s);
noise=0.0004*randn(K,1); probe=0.04*randn(K,1);
trials=zeros(4,2);
for j=1:4
    drive=zeros(K,1); local=s+noise; gain=g;
    if j==1, drive=probe; gain=0; local=noise; end
    if j==3, drive=probe; end
    if j==4, local=noise; end
    [xx,dd]=closed_loop(drive,local,a,0,gain,D,1,1,Inf);
    est=ls_channel(xx,dd,N,0);
    trials(j,:)=[20*log10(norm(est-a)/norm(a)) cond(toeplitz(xx,[xx(1);zeros(N-1,1)]))];
end
cases=["Open noise";"Closed speech";"Closed speech plus probe";"Closed speech pause"];
writetable(table(cases,trials(:,1),trials(:,2),'VariableNames',{'Test','Misalignment_dB','Condition_X'}),fullfile(out,'B7_PA.csv'));
% B8: use two independent residual directions from noisy LS fits.
v=randn(M,1); u=randn(M,1);
ra=a-ls_channel(v,filter(a,1,v)+0.02*randn(M,1),N,0);
rb=b-ls_channel(u,filter(b,1,u)+0.02*randn(M,1),N,0);
ra=ra*norm(a)/norm(ra); rb=rb*norm(b)/norm(rb);
product=conv(ra,rb); peak=max(abs(fft(product,2^18)));
margin=[3;6;10]; sumMax=-margin-20*log10(peak);
writetable(table(margin,sumMax,sumMax/2,sumMax+10,'VariableNames', ...
    {'Margin_dB','Max_sum_dB','Equal_each_dB','Max_B_if_A_minus10_dB'}),fullfile(out,'B8_budget.csv'));
% Verify the delayed two-room recursion against a single product channel.
q=10^(sumMax(2)/40); D=1600; prev=zeros(D,1); xx=zeros(M,1);
za=zeros(N-1,1); zb=za;
for k=1:D:M
    ix=k:k+D-1; xx(ix)=v(ix)+prev;
    [ea,za]=filter(q*ra,1,xx(ix),za); [prev,zb]=filter(q*rb,1,ea,zb);
end
ref=closed_loop(v,zeros(M,1),q^2*product,0,1,D,1,1,Inf);
assert(norm(ref-xx)/norm(xx)<1e-10);
% B9 offline timing. Each frame carries its own input history.
hist=zeros(N-1,1); times=zeros(nf,1); e=zeros(size(d));
for j=1:nf
    ix=(j-1)*L+(1:L); clock9=tic;
    [e(ix),hist]=cancel_frame(x(ix),d(ix),a,hist);
    times(j)=1000*toc(clock9);
end
assert(max(abs(e-(d-filter(a,1,x))))<1e-10);
writetable(table(nf,median(times),max(times),sum(times>10),'VariableNames', ...
    {'Frames','Median_ms','Max_ms','Over_10ms'}),fullfile(out,'B9_offline.csv'));
assert(score(end,1)<-15 && trials(3,1)<trials(2,1));
end


function [x,d,e,r] = closed_loop(u,s,h,hhat,g,D,bn,an,cl,h_switch,k_switch)
%CLOSED_LOOP Two-way hands-free call, run in blocks of D samples.
% x[n]=clip(u[n]+g r[n-D]), d=h*x+s (clipped), e=d-hhat*x, r=guard*e.
% hhat=0 -> no canceller; bn=an=1 -> no guard; cl -> clipping limit (default 1).
% Optional: h_switch (new room IR) and k_switch (sample index to switch h).
    if nargin < 9 || isempty(cl), cl = 1; end
    if nargin < 10, h_switch = []; end
    if nargin < 11, k_switch = []; end
    u=u(:); s=s(:); h=h(:); hhat=hhat(:);
    if ~isempty(h_switch), h_switch = h_switch(:); end
    K=max(numel(u),numel(s));
    u(end+1:K)=0; s(end+1:K)=0;
    x=zeros(K,1); d=x; e=x; r=x;
    zh=zeros(max(numel(h),1)-1,1);          % room/channel memory
    zc=zeros(max(numel(hhat),1)-1,1);       % canceller memory
    zg=zeros(max(numel(an),numel(bn))-1,1); % guard memory
    rprev=zeros(D,1);                       % r of the previous block
    switched = false;
    for k0=1:D:K
        idx=k0:min(k0+D-1,K); m=numel(idx);
        if ~switched && ~isempty(h_switch) && ~isempty(k_switch) && idx(end) >= k_switch
            h = h_switch;
            zh = zeros(max(numel(h),1)-1,1);
            switched = true;
        end
        xb=max(min(u(idx)+g*rprev(1:m),cl),-cl);
        [yb,zh]=filter(h,1,xb,zh);
        db=max(min(yb+s(idx),cl),-cl);
        [yh,zc]=filter(hhat,1,xb,zc);
        eb=db-yh;
        [rb,zg]=filter(bn,an,eb,zg);
        x(idx)=xb; d(idx)=db; e(idx)=eb; r(idx)=rb;
        rprev=[rb; zeros(D-m,1)];
    end
end

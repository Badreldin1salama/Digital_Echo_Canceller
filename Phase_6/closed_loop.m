function [x,d,e,r] = closed_loop(u,s,h,hhat,g,D,bn,an,cl,h_switch,k_switch)
if nargin<7||isempty(bn), bn=1; end
if nargin<8||isempty(an), an=1; end
if nargin<9||isempty(cl), cl=1; end
if nargin<10, h_switch=[]; end
if nargin<11, k_switch=[]; end
u=u(:); s=s(:); h=h(:); hhat=hhat(:); h_switch=h_switch(:);
K=max(numel(u),numel(s)); u(end+1:K)=0; s(end+1:K)=0;
x=zeros(K,1); d=x; e=x; r=x;
Lh=max([numel(h) numel(h_switch) numel(hhat) 1]);
xh=zeros(Lh-1,1);                         % x history (not filter state)
zg=zeros(max(numel(an),numel(bn))-1,1);
rprev=zeros(D,1); switched=false;
for k0=1:D:K
    idx=k0:min(k0+D-1,K); m=numel(idx);
    if ~switched && ~isempty(h_switch) && ~isempty(k_switch) && idx(1)>=k_switch
        h=h_switch; switched=true;
    end
    xb=max(min(u(idx)+g*rprev(1:m),cl),-cl);
    yb=filter(h,1,[xh;xb]);    yb=yb(Lh:end);
    db=max(min(yb+s(idx),cl),-cl);
    yh=filter(hhat,1,[xh;xb]); yh=yh(Lh:end);
    eb=db-yh;
    [rb,zg]=filter(bn,an,eb,zg);
    x(idx)=xb; d(idx)=db; e(idx)=eb; r(idx)=rb;
    rprev=[rb; zeros(D-m,1)];
    xh=[xh;xb]; if Lh>1, xh=xh(end-Lh+2:end); end
end
end
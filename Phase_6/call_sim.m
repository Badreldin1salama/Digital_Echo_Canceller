function st = call_sim(u,s,hs,nsw,hhat,g,D,hook)
% hs={hA,hB}; room changes at the block starting after sample nsw.
% hook(k,st) runs before block k and may return fields:
%   bn,an (new guard)  mute  hhat (new canceller)  xforce (D samples replacing x)
u=u(:); s=s(:); K=numel(s); u(end+1:K)=0; hhat=hhat(:);
st=struct('x',zeros(K,1),'d',zeros(K,1),'e',zeros(K,1),'r',zeros(K,1),'D',D);
Lh=max([cellfun(@numel,hs) numel(hhat) 1]);
xh=zeros(Lh-1,1); rprev=zeros(D,1);
bn=1; an=1; zg=zeros(0,1); mute=false;
for k0=1:D:K
    k=(k0-1)/D+1; idx=k0:min(k0+D-1,K); m=numel(idx);
    a=hook(k,st);
    if isfield(a,'bn'),   bn=a.bn; an=a.an; zg=zeros(max(numel(bn),numel(an))-1,1); end
    if isfield(a,'mute'), mute=a.mute; end
    if isfield(a,'hhat'), hhat=a.hhat(:); end
    if isfield(a,'xforce'), xb=a.xforce(1:m);
    else, xb=max(min(u(idx)+g*rprev(1:m),1),-1); end
    y=filter(hs{1+(k0>nsw)},1,[xh;xb]); y=y(Lh:end);
    db=max(min(y+s(idx),1),-1);
    yh=filter(hhat,1,[xh;xb]); yh=yh(Lh:end);
    eb=db-yh;
    [rb,zg]=filter(bn,an,eb,zg);
    if mute, rb(:)=0; end
    st.x(idx)=xb; st.d(idx)=db; st.e(idx)=eb; st.r(idx)=rb;
    rprev=[rb; zeros(D-m,1)];
    xh=[xh;xb]; if Lh>1, xh=xh(end-Lh+2:end); end
end
end
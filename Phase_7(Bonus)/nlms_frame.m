function [w,history,e]=nlms_frame(x,d,w,history,mu)
N=numel(w); buf=[history;x]; e=zeros(size(x));
for k=1:numel(x)
    u=buf(k+N-1:-1:k);
    e(k)=d(k)-w'*u;
    w=w+(mu*e(k)/(1e-6+u'*u))*u;
end
history=buf(end-N+2:end);
end

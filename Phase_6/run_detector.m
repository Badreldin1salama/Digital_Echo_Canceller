function [flag,f0s,frc,stk,rmsdB]=run_detector(e,D,fs)
nb=floor(numel(e)/D); st=[]; flag=false(nb,1); f0s=zeros(nb,1); frc=zeros(nb,1); stk=zeros(nb,1); rmsdB=zeros(nb,1);
for j=1:nb
    [flag(j),f0s(j),st,m]=howl_detect(e((j-1)*D+(1:D)),st,fs);
    frc(j)=m.frac; stk(j)=st.streak; rmsdB(j)=m.rms_dB;
    if flag(j), st=[]; end
end
end
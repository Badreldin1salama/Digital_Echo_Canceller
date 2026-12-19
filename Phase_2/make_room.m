function [tau,a] = make_room(dist,T60,Tmax,K)
%MAKE_ROOM Handout section 6.3. Use only for additional synthetic rooms.
    t0 = dist/343;
    tau = t0 + [0 2.4 4.4 7.0]*1e-3;
    a = [1 0.55 -0.40 0.32];
    tl = t0+0.010+(Tmax-t0-0.010)*rand(1,K);
    al = 0.18*randn(1,K).*exp(-(tl-t0)/(T60/(3*log(10))));
    tau = [tau tl];
    a = [a al];
end

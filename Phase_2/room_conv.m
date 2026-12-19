function y = room_conv(x,hc)
%ROOM_CONV Full causal linear convolution by overlap-add on the fine grid.
    x = x(:); hc = hc(:);
    L = length(hc);
    K = 2^nextpow2(max(1024,min(length(x)+L-1,4*L)));
    step = K-L+1;
    H = fft(hc,K);
    y = zeros(length(x)+L-1,1);
    for first = 1:step:length(x)
        last = min(first+step-1,length(x));
        block = ifft(fft(x(first:last),K).*H,'symmetric');
        ii = first:last+L-1;
        y(ii) = y(ii)+block(1:length(ii));
    end
end

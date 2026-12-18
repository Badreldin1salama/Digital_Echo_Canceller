function [sos,n] = design_lowpass(type,fp,fst,Fa)
%DESIGN_LOWPASS Minimum-order low-pass on the analog simulation grid.
% fp, fst and Fa are in Hz. The converter rate determines fst, while
% Fa is the rate at which the filter itself operates (project Eq. 4).
    validateattributes(Fa,{'numeric'},{'real','finite','scalar','positive'});
    validateattributes(fp,{'numeric'},{'real','finite','scalar','positive'});
    validateattributes(fst,{'numeric'},{'real','finite','scalar','positive'});
    if fst <= fp || fst >= Fa/2
        error('design_lowpass:Edges','The edges must satisfy 0 < fp < fst < Fa/2.');
    end

    Rp = 1;                    % Maximum passband loss in dB
    Rs = 40;                   % Minimum stopband attenuation in dB
    Wp = fp/(Fa/2);
    Ws = fst/(Fa/2);
    switch lower(type)
        case 'butter'
            [n,Wn] = buttord(Wp,Ws,Rp,Rs);
            [z,p,k] = butter(n,Wn,'low');
        case 'ellip'
            [n,Wn] = ellipord(Wp,Ws,Rp,Rs);
            [z,p,k] = ellip(n,Rp,Rs,Wn,'low');
        otherwise
            error('design_lowpass:Type','Choose butter or ellip.');
    end

    % Never form one high-order denominator. Each row is [b0 b1 b2 1 a1 a2].
    [sos,g] = zp2sos(z,p,k);
    sos(1,1:3) = g*sos(1,1:3);
end

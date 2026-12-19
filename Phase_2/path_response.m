function H = path_response(f,tau,a)
%PATH_RESPONSE CTFT of the acoustic paths, with unrounded delays in seconds.
    f = f(:);
    H = complex(zeros(size(f)));
    for k = 1:512:numel(f)
        ix = k:min(numel(f),k+511);
        H(ix) = exp((-2i*pi)*f(ix)*tau(:).')*a(:);
    end
end

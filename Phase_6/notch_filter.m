function [b,a] = notch_filter(f0,r,fs)
if nargin<2||isempty(r), r=0.95; end
if nargin<3||isempty(fs), fs=16000; end
if r>=1, warning('r>=1: poles on/outside the unit circle (unstable).'); end
w0=2*pi*f0/fs;
b=[1 -2*cos(w0) 1];  a=[1 -2*r*cos(w0) r^2];
zi=1; if f0<fs/4, zi=-1; end              % z^-1 at DC, or at Nyquist for low f0
b=b*((a(1)+a(2)*zi+a(3)*zi^2)/(b(1)+b(2)*zi+b(3)*zi^2));
end
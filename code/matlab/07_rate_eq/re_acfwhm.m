function w = re_acfwhm(t, I)
% FWHM of the intensity autocorrelation of a pulse I(t): what a pulsed HBT g2(tau) peak measures
% (before the detector's own time response is added).
I = I(:)/max(I); n = numel(I); ac = zeros(2*n-1, 1);
F = fft([I; zeros(n, 1)]); a = real(ifft(F.*conj(F))); ac = [a(n+2:end); a(1:n)];
ac = ac/max(ac); k = find(ac >= 0.5); w = (k(end) - k(1))*(t(2) - t(1));
end

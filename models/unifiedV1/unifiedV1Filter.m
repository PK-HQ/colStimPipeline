function y = unifiedV1Filter(x,k)
% Explicit zero-padded linear convolution; odd kernels, MATLAB 'same' crop.
assert(ismatrix(x) && ismatrix(k) && all(mod(size(k),2)==1),'Invalid filter dimensions.');
outSize = size(x)+size(k)-1;
fftSize = 2.^nextpow2(outSize);
z = ifft2(fft2(x,fftSize(1),fftSize(2)).*fft2(k,fftSize(1),fftSize(2)));
start = (size(k)-1)/2+1;
y = z(start(1):start(1)+size(x,1)-1,start(2):start(2)+size(x,2)-1);
if isreal(x) && isreal(k), y = real(y); end
end

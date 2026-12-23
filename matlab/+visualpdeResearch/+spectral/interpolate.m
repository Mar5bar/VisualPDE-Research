function values = interpolate(u, d, symmetry, h, x)
%INTERPOLATE Evaluate a field's Fourier series at the distances x along dimension d from its start.

whole = visualpdeResearch.spectral.wholePeriod(u, d, symmetry);
count = size(whole, d);
k = 0:floor(count / 2);
waves = exp(2i * pi / (count * h) * x(:) * k) / count;
% Every mode but the mean and the sawtooth stands for its conjugate too.
doubled = k > 0 & 2 * k < count;
waves(:, doubled) = 2 * waves(:, doubled);
modes = fft(whole, [], d);
if d == 1
    values = real(waves * modes(k + 1, :));
else
    values = real(modes(:, k + 1) * waves.');
end
end

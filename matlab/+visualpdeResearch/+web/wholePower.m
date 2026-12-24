function r = wholePower(a, n)
%WHOLEPOWER a^n for a whole number n > 1, by multiplying, which is far faster than .^ is.
r = a .* a;
for k = 3:n
    r = r .* a;
end
end

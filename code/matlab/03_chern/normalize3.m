function n = normalize3(d)
% normalise a field of 3-vectors stored along dimension 3
n = d./sqrt(sum(d.^2, 3));
end

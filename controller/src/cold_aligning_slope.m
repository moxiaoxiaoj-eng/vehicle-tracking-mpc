function moment = cold_aligning_slope(alpha, C, fz, prior)
    % At zero slip, mu cancels in dMz/dalpha.
    persistent atZero delta co dims loadBreaks
    if isempty(atZero)
        ab = prior.alphaBreaks_rad(:);
        loadBreaks = prior.loadBreaks_N(:);
        atZero = discretize(0, ab);
        delta = -ab(atZero);
        dims = prior.coefficientShape(:)';
        co = reshape(prior.coefficients(:), dims);
    end
    y = min(loadBreaks(end), max(loadBreaks(1), fz(:)));
    iz = discretize(y, loadBreaks);
    dz = y-loadBreaks(iz);
    slope = zeros(size(y));
    ix = atZero*ones(size(iz));
    for p = 1:3
        row = zeros(size(y));
        for q = 1:4
            j = sub2ind(dims, ix, iz, p*ones(size(iz)), q*ones(size(iz)));
            row = row.*dz+co(j);
        end
        slope = slope.*delta+(4-p)*row;
    end
    moment = sum(2*reshape(slope, size(alpha)).*alpha.*(C(:)./prior.originC_NperRad(:)), 1);
end

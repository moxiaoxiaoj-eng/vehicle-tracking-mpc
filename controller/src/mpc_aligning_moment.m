function moment = mpc_aligning_moment(alpha, C, mu, fz, prior)
    x = alpha/mu.*(C(:)./prior.originC_NperRad(:));
    y = fz;
    ab = prior.alphaBreaks_rad(:);
    zb = prior.loadBreaks_N(:);
    sz = prior.coefficientShape(:)';
    co = reshape(prior.coefficients(:), sz);
    x = min(ab(end), max(ab(1), x));
    y = min(zb(end), max(zb(1), y));
    ia = discretize(x(:), ab);
    iz = discretize(y(:), zb);
    dx = x(:)-ab(ia);
    dz = y(:)-zb(iz);
    out = zeros(size(dx));
    for p = 1:4
        row = zeros(size(dx));
        for q = 1:4
            idx = sub2ind(sz, ia, iz, p*ones(size(ia)), q*ones(size(iz)));
            row = row.*dz+co(idx);
        end
        out = out.*dx+row;
    end
    out = reshape(out, size(alpha));
    moment = sum(2*mu*out, 1);
end

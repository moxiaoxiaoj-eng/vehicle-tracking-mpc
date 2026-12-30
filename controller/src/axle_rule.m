function [raw, trace] = axle_rule(f, x, v, kappa, mu)
    clip = @(z) min(1, max(0, z));
    a = f.calibration;

    d = v^2*max(abs(kappa))/(9.80665*mu);
    c = clip((d-a.c0)/a.cw);

    % Calibration uses mm for both G and E.
    Gmm = 1000*x.correctable;
    Emm = 1000*x.baseRms;
    u = clip(Gmm/a.Gmm)^a.power;
    b = c+(1-c)*u;

    h = a.lambda*clip((d-a.h0)/a.hw);
    p = (1-h)*b+h*Gmm/max(Emm, a.Emm);

    raw = [(a.Qlo+(a.Qhi-a.Qlo)*p)/f.trackingScale;
           (a.Rhi+(a.Rlo-a.Rhi)*p)/f.incrementScale];
    trace = struct('load', d, 'track', p, 'p', p, 'rP', p, 'useful', u, 'guard', 0, 'c', c, 'h', h);
end

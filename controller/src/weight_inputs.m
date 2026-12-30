function x = weight_inputs(s, P, f0, target, JJ, u0, B, previous, M)
    L = 2.910;
    lf = 1.049562958;
    g = 9.80665;
    mass = 1501;
    axleLoad = mass*g*[L-lf; lf]/L;
    peak = M.saturation(1:2);
    peak = peak(:).*axleLoad.*s.predictionMu;
    x.slope = s.predictionC(:);  % [front; rear], N/rad at reference load
    x.alpha = s.alpha(:);
    x.eta = max(x.slope.*abs(x.alpha)./peak);
    x.axleCapacity = M.saturation(1:2);
    x.axleCapacity = x.axleCapacity(:).*axleLoad;
    sy = M.saturation(:);
    x.shape = sy(3:4);
    x.curve = sy(5:6);
    x.prevSteer = previous;
    x.betaNow = s.vy/max(s.v, 1);
    x.betaEnd = f0(4*P.Np);
    x.endError = f0(P.Np)-target(P.Np);

    plan = B*u0;
    N = P.Np;
    rate = deg2rad(P.maxRateDegps)*P.Ts;
    angle = deg2rad(P.maxSteerDeg);
    % A common offset changes only the first steering increment.
    lo = max([-rate, -angle-min(plan), previous-rate-plan(1)]);
    hi = min([rate, angle-max(plan), previous+rate-plan(1)]);

    err = f0(1:N)-target(1:N);
    % All nodes move together, so their sensitivities add.
    dir = sum(JJ(1:N, :), 2);
    x.baseRms = sqrt(mean(err.^2));
    x.shift = 0;
    x.correctable = 0;
    if lo <= hi && dot(dir, dir) > 1e-14
        shift = max(lo, min(hi, -dot(dir, err)/dot(dir, dir)));
        x.shift = shift;
        x.correctable = max(0, x.baseRms-sqrt(mean((err+shift*dir).^2)));
    end
end

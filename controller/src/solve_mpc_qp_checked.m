function [x, status, check] = solve_mpc_qp_checked(H, f, A, b, lb, ub, x0)
    H = (H+H')/2;
    f = f(:);
    b = b(:);
    lb = lb(:);
    ub = ub(:);
    n = numel(f);
    d = 1./sqrt(max(diag(H), 1e-12));
    HS = (d.*H).*d';
    HS = (HS+HS')/2;
    [U, p] = chol(HS);
    if p == 0
        x = -d.*(U\(U'\(d.*f)));
        for k = 1:3
            x = x-d.*(U\(U'\(d.*(H*x+f))));
        end
        lambda = struct('inequality', zeros(size(b)), 'lower', zeros(n, 1), 'upper', zeros(n, 1));
        check = certificate(H, f, A, b, lb, ub, x, lambda, 1, 'feasible-unconstrained-cholesky', 0);
        if check.accepted
            status = 1;
            return;
        end
    end
    [x, status, check] = solve_checked_qp(H, f, A, b, lb, ub, x0);
    if check.accepted
        return;
    end
    % Retry without scaling the objective.
    persistent opt
    if isempty(opt)
        opt = optimoptions('quadprog', 'Display', 'off', 'Algorithm', 'interior-point-convex', ...
            'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10, 'StepTolerance', 1e-14, ...
            'MaxIterations', 5000);
    end
    AS = A.*d';
    row = max(max(abs(AS), [], 2), 1e-12);
    AS = AS./row;
    bs = b./row;
    try
        [z, ~, flag, out, lambda] = quadprog(HS, d.*f, AS, bs, [], [], lb./d, ub./d, [], opt);
        if ~isempty(z) && all(isfinite(z))
            candidate = d.*z;
            lam = struct('inequality', lambda.ineqlin./row, 'lower', lambda.lower./d, 'upper', ...
                lambda.upper./d);
            trial = certificate(H, f, A, b, lb, ub, candidate, lam, flag, ...
                'diagonal-interior-original-cost-scale', out.iterations);
            if trial.accepted
                x = candidate;
                status = flag;
                check = trial;
            end
        end
    catch
        % Keep the previous solver status.
    end
end

function check = certificate(H, f, A, b, lb, ub, x, lam, flag, method, iterations)
    grad = H*x+f;
    primal = max([0; A*x-b; lb-x; x-ub]);
    stationarity = norm(grad+A'*lam.inequality-lam.lower+lam.upper, Inf)/(1+norm(grad, Inf));
    complementarity = max([0; abs(lam.inequality.*(b-A*x)); abs(lam.lower.*(x-lb)); abs(lam.upper.*(ub-x))]);
    dualViolation = max([0; -lam.inequality; -lam.lower; -lam.upper]);
    accepted = flag > 0 && all(isfinite(x)) && primal <= 1e-7 && stationarity <= 1e-5 && ...
        complementarity <= 1e-6 && dualViolation <= 1e-8;
    check = struct('accepted', accepted, 'primal', primal, 'stationarity', stationarity, 'complementarity', ...
        complementarity, 'dualViolation', dualViolation, 'method', method, 'iterations', iterations, ...
        'objective', .5*x'*H*x+f'*x, 'lambdaOriginal', lam);
end

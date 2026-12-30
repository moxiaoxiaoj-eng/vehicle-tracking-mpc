function [x, status, check] = solve_checked_qp(H, f, A, b, lb, ub, x0)
    persistent op1 op2
    if isempty(op1)
        op1 = optimoptions('quadprog', 'Display', 'off', 'Algorithm', 'interior-point-convex', ...
            'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10, 'StepTolerance', 1e-14, ...
            'MaxIterations', 500);
        op2 = optimoptions('quadprog', 'Display', 'off', 'Algorithm', 'active-set', 'ConstraintTolerance', ...
            1e-10, 'OptimalityTolerance', 1e-10, 'MaxIterations', 500);
    end
    H = (H+H')/2;
    f = f(:);
    b = b(:);
    lb = lb(:);
    ub = ub(:);
    n = numel(f);
    d = 1./sqrt(max(diag(H), 1e-12));
    HS = (d.*H).*d';
    fs = d.*f;
    costScale = max([1; abs(fs)]);
    HS = HS/costScale;
    HS = (HS+HS')/2;
    fs = fs/costScale;
    AS = A.*d';
    row = max(max(abs(AS), [], 2), 1e-12);
    AS = AS./row;
    bs = b./row;
    if isempty(x0) || numel(x0) ~= n || any(~isfinite(x0))
        x0 = max(lb, min(ub, zeros(n, 1)));
    end
    zs = max(lb./d, min(ub./d, x0(:)./d));
    best = Inf;
    x = [];
    status = -99;
    check = struct('accepted', false, 'primal', Inf, 'stationarity', Inf, 'complementarity', Inf, ...
        'dualViolation', Inf, 'method', 'none', 'iterations', 0, 'objective', Inf, 'lambdaOriginal', ...
        struct('inequality', [], 'lower', [], 'upper', []));
    for attempt = 1:2
        if attempt == 1
            opt = op1;
            initial = [];
            method = 'scaled-interior';
        else
            opt = op2;
            initial = zs;
            method = 'scaled-active-set';
        end
        try
            [z, ~, flag, out, lambda] = quadprog(HS, fs, AS, bs, [], [], lb./d, ub./d, initial, opt);
        catch
            continue
        end
        if isempty(z) || numel(z) ~= n || any(~isfinite(z))
            continue;
        end
        % Undo the scaling before checking the KKT conditions.
        candidate = d.*z;
        li = costScale*lambda.ineqlin./row;
        ll = costScale*lambda.lower./d;
        lu = costScale*lambda.upper./d;
        grad = H*candidate+f;
        stationarity = norm(grad+A'*li-ll+lu, Inf)/(1+norm(grad, Inf));
        primal = max([0; A*candidate-b; lb-candidate; candidate-ub]);
        complementarity = max([0; abs(li.*(b-A*candidate)); abs(ll.*(candidate-lb)); abs(lu.*(ub-candidate))]);
        dualViolation = max([0; -li; -ll; -lu]);
        accepted = flag > 0 && primal <= 1e-7 && stationarity <= 1e-5 && complementarity <= 1e-6 && ...
            dualViolation <= 1e-8;
        score = max([primal/1e-7, stationarity/1e-5, complementarity/1e-6, dualViolation/1e-8]);
        if accepted || score < best
            best = score;
            x = candidate;
            status = flag;
            check = struct('accepted', accepted, 'primal', primal, 'stationarity', stationarity, ...
                'complementarity', complementarity, 'dualViolation', dualViolation, 'method', method, ...
                'iterations', out.iterations, 'objective', .5*x'*H*x+f'*x, 'lambdaOriginal', ...
                struct('inequality', li, 'lower', ll, 'upper', lu));
        end
        if accepted
            return;
        end
        zs = max(lb./d, min(ub./d, z));
    end
end

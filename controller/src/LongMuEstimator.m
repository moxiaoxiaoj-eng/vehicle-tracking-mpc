classdef LongMuEstimator < handle
    properties
        par;
        mu = .75;
        K = 1;
        last = -Inf;
        raw = zeros(0, 10);
        feature = zeros(0, 7);
        history = {};
        active = false;
        quiet = 0;
        peak = 0;
        log = zeros(0, 6);
        eventLog = {};
        output = [.75; 1; 0; 0; 0; 0];
        maxTime = 0;
    end

    methods
        function self = LongMuEstimator(par)
            self.par = par(:)';
        end

        function out = step(self, t, y)
            if t <= self.last+1e-9
                out = self.output;
                return;
            end
            timer = tic;
            self.last = t;
            y = y(:)';
            self.raw(end+1, :) = y;
            n = size(self.raw, 1);
            m = 1501;
            g = 9.80665;
            lf = 1.049562958;
            L = 2.910;
            h = .5069120586;
            Iyy = 2044.3154;
            R = .325;
            J = 1.6;
            v = y(1)/3.6;
            om = (y(2)+y(3))*pi/60;
            tb = (y(6)+y(7))/2;
            ax = y(8)*g;
            az = y(9)*g;
            q = y(10)*pi/180;
            qd = 0;
            Hd = 0;
            if n > 10
                old = self.raw(n-10, :);
                qd = (y(10)-old(10))*pi/180/.01;
                Hd = J*sum(y(2:5)-old(2:5))*pi/30/.01;
            end
            fz = max(200, (m*(g+az)*lf+m*h*ax+Iyy*qd+Hd)/(2*L));
            vw = v+(R-h)*q;
            kap = (R*om-vw)/max(vw, 1);
            rr = fz*(.0038+.000026*v*3.6);
            self.feature(end+1, :) = [t, om, tb, fz, kap, rr, v];
            updated = 0;
            info = 0;
            res = 0;
            if n >= 21 && mod(round(t*1000), 20) == 0
                z = self.feature(n-20:n, :);
                weight = ones(21, 1)/20;
                weight([1, end]) = weight([1, end])/2;
                b = struct('t', t, 'force', (sum(z(:, 3).*weight)-J*(z(end, 2)-z(1, 2))/.02)/R-sum(z(:, ...
                    6).*weight), 'kappa', z(:, 5), 'fz', z(:, 4), 'weight', weight);
                if abs(tb) > 20 && ~self.active
                    self.active = true;
                    self.quiet = 0;
                    self.peak = 0;
                    self.history = {};
                end
                if self.active
                    self.peak = max(self.peak, max(abs(b.kappa)));
                    keep = cellfun(@(a)a.t >= t-1.2, self.history);
                    self.history = self.history(keep);
                    if min(b.kappa) > -.35 && max(b.kappa) < -.003 && mean(b.fz) > 300
                        self.history{end+1} = b;
                    end
                    if abs(tb) < 30 && abs(kap) < .008
                        self.quiet = self.quiet+1;
                    else
                        self.quiet = 0;
                    end
                    if self.quiet >= 2
                        if self.peak >= .04 && numel(self.history) >= 6
                            ev = self.fit();
                            ev.t = t;
                            ev.peak_slip = self.peak;
                            info = ev.conditional_information;
                            res = ev.relative_force_residual;
                            if ev.accept
                                self.mu = ev.mu;
                                self.K = ev.Kscale;
                                updated = 1;
                            end
                        else
                            ev = struct('t', t, 'accept', false, 'reason', 'insufficient excitation', ...
                                'peak_slip', self.peak, 'blocks', numel(self.history));
                        end
                        self.eventLog{end+1} = ev;
                        self.active = false;
                        self.history = {};
                        self.quiet = 0;
                    end
                end
                self.log(end+1, :) = [t, self.mu, self.K, updated, double(self.active), self.peak];
            end
            self.output = [self.mu; self.K; updated; info; res; double(self.active)];
            self.maxTime = max(self.maxTime, toc(timer));
            out = self.output;
        end

        function ev = fit(self)
            starts = [self.mu, self.K; .4, 1; .9, 1];
            best = Inf;
            options = optimoptions('lsqnonlin', 'Display', 'off', 'MaxFunctionEvaluations', 900, ...
                'MaxIterations', 150, 'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
                'OptimalityTolerance', 1e-10);
            for j = 1:3
                [x, cost, r, flag, ~, ~, jac] = lsqnonlin(@(th)self.residual(th), starts(j, :), [.2, .6], ...
                    [1.15, 1.4], options);
                if cost < best
                    best = cost;
                    theta = x;
                    residual = r;
                    J = full(jac);
                    status = flag;
                end
            end
            jm = J(:, 1);
            jk = J(:, 2);
            info = jm'*jm-(jm'*jk)^2/max(jk'*jk, 1e-12);
            scale = max(cellfun(@(b)abs(b.force), self.history));
            rel = sqrt(mean(residual.^2))*30/scale;
            accepted = status > 0 && info >= 400 && rel <= .05 && theta(1) > .201 && theta(1) < 1.149 && ...
                theta(2) > .601 && theta(2) < 1.399;
            ev = struct('mu', theta(1), 'Kscale', theta(2), 'conditional_information', info, ...
                'relative_force_residual', rel, 'accept', accepted, 'blocks', numel(self.history), 'cost', ...
                best);
        end

        function r = residual(self, theta)
            gain = self.par(1);
            K0 = self.par(2);
            C = self.par(3);
            E = self.par(4);
            mu = theta(1);
            ks = theta(2);
            r = zeros(numel(self.history), 1);
            for j = 1:numel(self.history)
                b = self.history{j};
                z = ks*K0/(gain*C)*b.kappa/mu;
                fx = mu*gain*b.fz.*sin(C*atan(z-E*(z-atan(z))));
                r(j) = (sum(fx.*b.weight)-b.force)/30;
            end
        end
    end
end

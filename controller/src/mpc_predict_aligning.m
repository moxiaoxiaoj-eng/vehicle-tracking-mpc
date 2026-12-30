function [Y, info] = mpc_predict_aligning(s, U, M)
    % U = [front steer (rad), rear brake pressure (MPa), throttle]
    % Y = [vy, r, y, psi, v] at 1 ms intervals
    dt = .001;
    g = 9.80665;
    m = 1501;
    lf = 1.049562958;
    L = 2.910;
    lr = L-lf;
    Iz = 2192.089539;
    h = .5069120586;
    Fref = [m*g*lr/(2*L); m*g*lf/(2*L)];
    v = s.v;
    vy = s.vy;
    r = s.r;
    phi = s.phi;
    ay = s.ay;
    ax = s.ax;
    aa = s.alpha(:);
    om = s.omega(:);
    press = s.pressure(:);
    drive = s.drive;
    psi = 0;
    y = 0;
    C = s.predictionC(:);
    mu = s.predictionMu;
    K = s.predictionK;
    pResidual = s.p-(M.roll(1)*phi+M.roll(2)*ay);
    Y = zeros(size(U, 1), 5);
    info = struct('finite', true, 'domainOK', true, 'ready', s.ready, 'maxAlpha', 0, 'maxKappa', 0);
    goalCmd = s.command;
    act = s.steer;
    frontForce = s.frontForce;
    sy = M.saturation(:);
    for j = 1:size(U, 1)
        v0 = v;
        vy0 = vy;
        r0 = r;
        psi0 = psi;
        tau = j*dt;
        if mod(j-1, 20) == 0
            startCmd = goalCmd;
            goalCmd = U(j, 1);
        end
        cmd = startCmd+mod(j-1, 20)/20*(goalCmd-startCmd);
        eq = cmd-M.steering.compliance_rad_per_N*frontForce- ...
            M.steering.signed_force_offset_rad*tanh(frontForce/M.steering.force_smoothing_N);
        act = eq+(act-eq)*exp(-dt/M.steering.tau_s);
        delta = act;
        press = press+(U(j, 2)-press)*dt/.06;
        torque = -M.torqueGain*press;
        drive = drive+(s.drive+3000*(U(j, 3)-s.throttle)-drive)*dt/.1;
        fzr = max(300, (m*g*lf+m*h*ax)/(2*L)+s.loadResidual*exp(-tau/.1));
        fzf = (m*g-2*fzr)/2;
        fz = [fzf; fzr];
        pp = M.roll(1)*phi+M.roll(2)*ay+pResidual*exp(-tau/.1);
        X = [phi, ay, pp, 1];
        rear = X*M.geometry.rear(:);
        cam = 2*fz.*(M.geometry.camber*X').*M.geometry.camber_Knormalized(:);
        a = [delta-atan2(vy+lf*r+h*pp, v); rear-atan2(vy-lr*r+h*pp, v)];
        e = exp(-v*dt./M.lateral.responseLength(:));
        aa = e.*aa+(1-e).*a;
        if s.coldLinear
            pure = C.*fz./Fref.*aa+cam;
        else
            Dlat = 2*fz*mu.*sy(1:2);
            Cs = sy(3:4);
            Es = sy(5:6);
            B = (C.*fz./Fref)./(Cs.*Dlat);
            zz = B.*aa;
            pure = Dlat.*sin(Cs.*atan(zz-Es.*(zz-atan(zz))))+cam;
        end
        vw = v+s.vResidual*exp(-tau/.08)-r*[.75; -.75];
        kap = (.325*om-vw)./max(vw, 1);
        if s.coldLinear
            z = M.longJoint(:);
            lz = max(300, fzr+[-ay; ay]*z(1));
            fx = K*M.longitudinal(2)*lz.*kap;
            z = M.joint(:);
            fyr = pure(2);
        else
            z = M.longJoint(:);
            wx = cos(z(4)*atan(z(2)*aa(2)/mu./sqrt(1+(z(3)*kap/mu).^2)));
            lz = max(300, fzr+[-ay; ay]*z(1));
            mf = M.longitudinal(:);
            D = mf(1)*lz;
            B = K*mf(2)/(mf(1)*mf(3));
            zz = B*kap/mu;
            fx = mu*D.*sin(mf(3)*atan(zz-mf(4)*(zz-atan(zz)))).*wx;
            z = M.joint(:);
            wy = max(0, cos(z(4)*atan(z(2)*kap/mu./sqrt(1+(z(3)*aa(2)/mu).^2))));
            ly = max(300, fzr+[-ay; ay]*z(1));
            fyr = sum(pure(2)/2*ly/fzr.*wy);
        end
        fyf = pure(1)+drive*sin(delta);
        frontForce = fyf;
        fyr = fyr+sum(fx)*sin(rear);
        fsum = fyf+fyr;
        if s.coldLinear
            alignMoment = cold_aligning_slope(aa, C, fz, M.aligningPrior);
        else
            alignMoment = mpc_aligning_moment(aa, C, mu, fz, M.aligningPrior);
        end
        mom = lf*fyf-lr*fyr-alignMoment+.75*(fx(2)-fx(1))+z(6)*(pure(2)-fyr);
        dv = fsum/m-v*r;
        dr = mom/Iz;
        ay = fsum/m;
        ax = (drive+sum(fx))/m;
        v = v+dt*(ax+vy*r);
        vy = vy+dt*dv;
        r = r+dt*dr;
        phi = phi+dt*pp;
        om = om+dt*(torque-.325*(fx+lz*(.0038+.000026*v*3.6)))/1.6;
        psi = psi0+dt*(r0+r)/2;
        y = y+dt*((v0*sin(psi0)+vy0*cos(psi0))+(v*sin(psi)+vy*cos(psi)))/2;
        Y(j, :) = [vy, r, y, psi, v];
        info.maxAlpha = max(info.maxAlpha, max(abs(a)));
        info.maxKappa = max(info.maxKappa, max(abs(kap)));
    end
    info.finite = all(isfinite(Y(:)));
    info.domainOK = info.finite && (s.coldLinear || (s.mu >= .4 && s.mu <= .9 && mu >= .4 && mu <= .9)) && ...
        s.v >= M.minSpeed && s.v <= 30 && info.maxAlpha <= M.maxAlphaDeg*pi/180 && info.maxKappa <= .20;
end

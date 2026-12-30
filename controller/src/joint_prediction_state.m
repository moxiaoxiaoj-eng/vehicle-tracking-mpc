function s = joint_prediction_state(H, J, throttle, M)
    global COMMANDS;
    y = H(end, :)';
    dy = (y-H(end-10, :)')/.01;  % 10 ms backward difference
    m = 1501;
    g = 9.80665;
    h = .5069120586;
    lf = 1.049562958;
    L = 2.910;
    s = struct;
    s.v = y(1)/3.6;
    s.vy = y(2)/3.6;
    s.r = y(3)*pi/180;
    s.ay = y(4)*g;
    s.phi = y(5)*pi/180;
    s.p = y(6)*pi/180;
    s.ax = y(9)*g;
    s.C = J.cCore.C;
    s.mu = J.mu;
    s.K = J.K;
    s.alpha = J.cCore.alphaState;
    s.omega = y(14:15)*pi/30;
    s.pressure = -y(17:18)/M.torqueGain;
    fzt = m*g*(1+y(10));
    fzr = (fzt*lf+m*h*s.ax+2044.3154*dy(11)*pi/180+1.6*sum(dy(12:15))*pi/30)/(2*L);
    rr = fzr*(.0038+.000026*y(16));
    fx = (y(17:18)-1.6*dy(14:15)*pi/30)/.325-rr;
    s.drive = m*s.ax-sum(fx);
    s.throttle = throttle;
    s.loadResidual = fzr-(m*g*lf+m*h*s.ax)/(2*L);
    s.vResidual = (y(16)-y(1))/3.6+(.325-h)*y(11)*pi/180;
    s.ready = J.muReady && J.cReady && J.epoch == J.cEpoch;
    s.epoch = J.epoch;
    s.Cepoch = J.cEpoch;
    s.command = COMMANDS.goal*pi/180;
    s.steer = mean(y(7:8))*pi/180;
    s.frontForce = (2192.089539*dy(3)*pi/180+(L-lf+M.saturation(7))*m*s.ay)/L;
end

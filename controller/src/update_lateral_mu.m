function s = update_lateral_mu(controller, s, J, P, t)
    s.lateralMuAccepted = false;
    s.jumpAlarm = 0;
    s.gripEarlySeed = false;
    s.gripConfirmed = false;
    s.gripProvisional = false;
    s.lateralMuCandidate = [];
    s.gripFusedSeed = false;
    s.gripFusedSupport = [NaN, NaN];
    seed = NaN;
    if P.onlineLateralMu && ~J.muReady
        if isempty(controller.startupGrip)
            root = fileparts(fileparts(which('LateralMuShadow')));
            controller.startupGrip = StartupGrip(root, P);
        end
        [seed, s.gripFusedSupport] = controller.startupGrip.step(s, J.cReady, P);
    end
    if ~P.onlineLateralMu || ~J.cReady
        return
    end
    observerC = s.C(:)';
    nominalC = P.initialC(:)';
    if max(abs(observerC./nominalC-1)) <= P.observerCNominalTolerance
        observerC = nominalC;
    end
    if isempty(controller.gripObserver)
        root = fileparts(fileparts(which('LateralMuShadow')));
        controller.gripObserver = LateralMuShadow(root, observerC, s.K, NaN);
        controller.gripObserver.qualityGate = P.qualityGate;
        controller.gripObserver.shape(1:2) = P.observerPeakScale*controller.gripObserver.shape(1:2);
        controller.gripObserver.jumpConfig = P.jumpConfig;
        controller.gripObserver.slowGain = P.slowGain;
    end
    observer = controller.gripObserver;
    % Restart after a 3% change in either stiffness relative to the last reset.
    if max(abs(observerC(:)./observer.resetC(:)-1)) >= 0.03
        observer.resetC = observerC;
        observer.C = observerC;
        observer.cost(:) = 0;
        observer.total(:) = 0;
        observer.count = 0;
    end
    if P.useLatestC
        observer.C = observerC;
    end
    s.observerC = observer.C;
    observer.step(t, s);
    [s.gripEarlySeed, s.gripConfirmed] = early_grip_update(observer, s, P.earlyGrip);
    if ~observer.armed && isfinite(seed)
        observer.armed = true;
        observer.provisional = true;
        observer.mu = seed;
        observer.rows(end, 2) = seed;
        observer.rows(end, 4) = 1;
        s.gripEarlySeed = true;
        s.gripFusedSeed = true;
    end
    s.gripProvisional = observer.provisional;
    s.jumpAlarm = observer.alarm;
    entry = observer.rows(end, :);
    s.lateralMuAccepted = logical(entry(4));
    s.lateralMuCandidate = entry(3);
    if s.lateralMuAccepted
        J.mu = entry(2);
        J.muReady = true;
        J.lastMuTime = t;
    end
    s.mu = J.mu;
    s.muLearnedUsed = J.muReady;
end

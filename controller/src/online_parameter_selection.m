function [s, learned] = online_parameter_selection(s, J, P, method)
    adaptive = strcmp(method, 'ADAPTIVE');
    % The stiffness fit must match the current friction epoch.
    learned = adaptive && J.cReady && J.cEpoch == J.epoch;
    muLearned = adaptive && J.muReady;
    if ~learned
        s.C = P.initialC(:);
        s.mu = J.mu;
        s.K = P.initialK;
        s.ready = true;
        s.epoch = 0;
        s.Cepoch = 0;
    end
    if muLearned
        s.mu = J.mu;
        s.K = J.K;
    end
    s.muLearnedUsed = muLearned;
    s.cLearnedUsed = learned;
    s.muSourceEpoch = 0;
    if muLearned
        s.muSourceEpoch = J.epoch;
    end
end

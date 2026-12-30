function [seeded, confirmed] = early_grip_update(o, s, rule)
    seeded = false;
    confirmed = false;
    a = o.rows(end, :);
    if a(4)
        if o.provisional
            if o.alarm == 0
                o.mu = a(3);
                o.rows(end, 2) = o.mu;
            end
            o.provisional = false;
        end
        confirmed = true;
        return
    end
    if o.armed
        return;
    end
    if o.count == 1
        o.earlyCandidates = [];
    end
    peak = max(o.recentAy(1:min(o.count, size(o.cost, 1))));
    eligible = o.count >= 10 && a(3) > o.grid(1) && a(3) < o.grid(end) && a(6) <= 9 && ...
        abs(s.ay) >= rule.loadFraction*9.80665*a(3) && ...
        abs(s.ay) >= o.qualityGate.min_fraction_of_recent_peak_ay*peak && ...
        a(5) <= rule.relativeWidth*a(3)+1e-12;
    if ~eligible
        o.earlyCandidates = [];
        return;
    end
    o.earlyCandidates = [o.earlyCandidates, a(3)];
    if numel(o.earlyCandidates) < rule.votes
        return;
    end
    o.earlyCandidates = o.earlyCandidates(end-rule.votes+1:end);
    if max(o.earlyCandidates)-min(o.earlyCandidates) > rule.maxDrift+1e-12
        return;
    end
    o.mu = a(3);
    o.armed = true;
    o.provisional = true;
    seeded = true;
    o.rows(end, 2) = o.mu;
    o.rows(end, 4) = 1;
end

function s = mpc_parameter_adoption(s, P)
    s.predictionC = P.initialC(:)+P.modelCgain*(s.C(:)-P.initialC(:));
    s.predictionMu = s.mu;
    s.predictionK = P.initialK+P.modelMuKgain*(s.K-P.initialK);
end

function M = joint_prediction_model(root)
    M.lateral = jsondecode(fileread(fullfile(root, 'protocol/model_v2.json')));
    M.geometry = jsondecode(fileread(fullfile(root, 'protocol/geometry_v2.json')));
    a = jsondecode(fileread(fullfile(root, 'protocol/joint_fit_dev.json')));
    b = jsondecode(fileread(fullfile(root, 'protocol/long_joint_fit.json')));
    c = jsondecode(fileread(fullfile(root, 'protocol/tyre_model_v2.json')));
    M.joint = a.joint;
    M.roll = a.roll;
    M.longJoint = b.rear_combined_longitudinal;
    M.torqueGain = b.pressure_to_torque;
    M.longitudinal = c.parameters;
    v = jsondecode(fileread(fullfile(root, 'protocol/lateral_saturation.json')));
    M.saturation = v.parameters;
    M.minSpeed = 14.7;
    M.steering = jsondecode(fileread(fullfile(root, 'protocol/steering_prediction.json')));
end

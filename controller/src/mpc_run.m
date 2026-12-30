function mpc_run(name)
    root = fileparts(fileparts(mfilename('fullpath')));
    s = jsondecode(fileread(fullfile(root, 'protocol', [name '.case.json'])));
    assert(~bdIsLoaded('JointMPCPaths'), 'JointMPCPaths is already loaded.');
    assert(isfolder(getenv('CARSIM_ROOT')) && isfolder(getenv('CARSIM_DATA')), ...
        'Invalid CARSIM_ROOT or CARSIM_DATA directory.');
    addpath(fullfile(getenv('CARSIM_ROOT'), 'Programs', 'solvers', 'Matlab84+'));
    setenv('TEMP', fullfile(root, 'runtime/temp'));
    setenv('TMP', fullfile(root, 'runtime/temp'));
    Simulink.fileGenControl('set', 'CacheFolder', fullfile(root, 'runtime/cache'), 'CodeGenFolder', ...
        fullfile(root, 'runtime/codegen'), 'createDir', true);

    id = string(s.name)+"_R01";
    folder = fullfile(root, 'results', id);
    assert(~isfolder(folder), 'Results directory already exists.');
    mkdir(folder);
    ex = ["Xcg_TM", "Ycg_TM", "Yaw", "Vx", "Vy", "Vz", "Vx_Rd", "Ax", "Ax_Rd", "Ay", "Pitch", "Roll", ...
        "AVx", "AVy", "AVz", "Throttle", "Pbk_Con", "GearStat", "Fx_Air", "Az", "Az_Rd", "AAy", "My_Air", ...
        "Fz_Air", "Zcg_TM", "AAz", "Fy_Air", "Mz_Air", "Mx_Air", "Steer_SW"];
    wh = ["L1", "R1", "L2", "R2"];
    for w = wh
        ex = [ex, "AVy_"+w, "AAy_"+w, "My_Dr_"+w, "My_Bk_"+w, "My_WC_"+w, "My_US_"+w, "Fx_"+w, "Fy_"+w, ...
            "Fz_"+w, "Kappa_"+w, "RRE_"+w, "PbkCh_"+w, "PbkD_"+w, "Steer_"+w, "AVy_W_"+w, "Alpha_"+w, ...
            "Gamma_"+w, "Mz_"+w, "Mx_"+w];
    end
    ex = [ex, "MuX_"+wh, "MuY_"+wh];
    im = ["IMP_STEER_SW", "IMP_DSTEER_SW", "IMP_THROTTLE_ENGINE", "IMP_PCON_BK", "IMP_PDEL_L2", "IMP_PDEL_R2"];
    vehicleStep = s.vehicleStep;
    txt = string(fileread(fullfile(root, 'data/base.par')));
    txt = txt+newline+sprintf('TSTOP %.12g\nSSTOP 1000000\nOPT_SC 0\nSV_VXS %.12g\nMU_ROAD_CONSTANT %.12g\nOPT_ERROR_DIALOG 0\nOPT_ECHO_ICS 1\n', s.stop, s.kph, s.mu);
    txt = txt+newline+sprintf('opt_steer_ext(1) 0\nopt_steer_ext(2) 1\nOPT_STR_BY_TRQ 0\nOPT_DM 0\n');
    if isfield(s, 'muRoadTable')
        tab = s.muRoadTable;
        txt = txt+newline+"IROAD 1"+newline+"MU_ROAD_TABLE LINEAR_FLAT"+newline;
        for ti = 1:size(tab, 1)
            txt = txt+sprintf('%.15g, %.15g\n', tab(ti, 1), tab(ti, 2));
        end
        txt = txt+"ENDTABLE"+newline;
    end
    printStride = 1;
    if ~s.fineNativeOutput
        printStride = round(.001/vehicleStep);
    end
    txt = txt+sprintf('OPT_INT_METHOD %d\nTSTEP %.15g\nIPRINT %d\n', s.integrationMethod, vehicleStep, printStride);
    txt = txt+physical_tire_scaling(s.tyreStiffnessScale);
    txt = txt+strjoin("IMPORT "+im+" Replace 0.0! 1", newline)+newline+strjoin("EXPORT "+ex, ...
        newline)+newline+sprintf('PORTS_IMP 1,6\nPORTS_EXP 1,%d\nEND\n', numel(ex));
    f = fullfile(folder, 'Run_all.par');
    write_text(f, txt);
    sf = fullfile(folder, 'simfile.sim');
    st = sprintf('SIMFILE\nINPUT %s\nECHO %s\nFINAL %s\nLOGFILE %s\nERDFILE %s\nPROGDIR %s\nDATADIR %s\nPRODUCT_ID CarSim\nPRODUCT_VER 2021.0\nVEHICLE_CODE i_i\nEXT_MODEL_STEP %.15g\nPORTS_IMP 1,6\nPORTS_EXP 1,%d\nEND\n', f, fullfile(folder, 'echo.par'), fullfile(folder, 'end.par'), fullfile(folder, 'carsim.log'), fullfile(folder, 'output.vs'), getenv('CARSIM_ROOT'), [getenv('CARSIM_DATA') filesep], vehicleStep, numel(ex));
    write_text(sf, st);

    mn = 'JointMPCPaths';
    clear vs_sf;
    new_system(mn);
    cl = onCleanup(@()close_model(mn));

    ws = get_param(mn, 'ModelWorkspace');
    physicalFields = {'mu', 'name', 'muRoadTable', 'muProfileLabel', 'tyreStiffnessScale'};
    physicalFields = physicalFields(isfield(s, physicalFields));
    assignin(ws, 'CMD_CONFIG', rmfield(s, physicalFields));

    M = jsondecode(fileread(fullfile(root, 'protocol/tyre_model_v2.json')));
    C = jsondecode(fileread(fullfile(root, 'protocol/model_v2.json')));
    G = jsondecode(fileread(fullfile(root, 'protocol/geometry_v2.json')));
    Q = jsondecode(fileread(s.coordinatorConfig));
    assignin(ws, 'PRED_MODEL', joint_prediction_model(root));
    assignin(ws, 'MPC_CONFIG', jsondecode(fileread(s.controllerConfig)));
    assignin(ws, 'M_PARAMS', M.parameters);
    assignin(ws, 'C_PARAMS', C);
    assignin(ws, 'G_PARAMS', G);
    assignin(ws, 'Q_PARAMS', Q);
    add_block('simulink/User-Defined Functions/S-Function', [mn '/CarSim'], 'FunctionName', 'vs_sf', ...
        'Parameters', sprintf('''%s'',2,0', sf));
    add_block('simulink/Sinks/To Workspace', [mn '/Vehicle log'], 'VariableName', 'vehicleLog', ...
        'SaveFormat', 'Timeseries', 'SampleTime', '.001');
    sensors = ["Vx", "Vy", "AVz", "Ay", "Roll", "AVx", "Steer_L1", "Steer_R1", "Ax_Rd", "Az_Rd", "AVy", ...
        "AVy_L1", "AVy_R1", "AVy_L2", "AVy_R2", "Vx_Rd", "My_Bk_L2", "My_Bk_R2"];
    sel = zeros(18, numel(ex));
    for j = 1:18
        sel(j, find(ex == sensors(j))) = 1;
    end
    add_block('simulink/Math Operations/Gain', [mn '/Measured signals'], 'Gain', mat2str(sel), ...
        'Multiplication', 'Matrix(K*u)');
    add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function', [mn '/Joint estimator'], ...
        'FunctionName', 'joint_sensor_block', 'Parameters', 'M_PARAMS,C_PARAMS,G_PARAMS,Q_PARAMS');
    add_block('simulink/Sinks/To Workspace', [mn '/Joint log'], 'VariableName', 'jointLog', 'SaveFormat', ...
        'Timeseries');
    selV = zeros(3, numel(ex));
    selV(1, find(ex == "Vx_Rd")) = 1;
    selV(2, find(ex == "AVy_L2")) = 1;
    selV(3, find(ex == "AVy_R2")) = 1;
    add_block('simulink/Math Operations/Gain', [mn '/Probe speeds'], 'Gain', mat2str(selV), ...
        'Multiplication', 'Matrix(K*u)');
    selJ = zeros(1, 22);
    selJ(12) = 1;
    add_block('simulink/Math Operations/Gain', [mn '/Probe eligibility'], 'Gain', mat2str(selJ), ...
        'Multiplication', 'Matrix(K*u)');
    add_block('simulink/Signal Routing/Mux', [mn '/Feedback'], 'Inputs', '3');
    add_block('simulink/Discrete/Unit Delay', [mn '/Causal feedback'], 'SampleTime', '.001', ...
        'InitialCondition', '0');
    add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function', [mn '/Commands'], ...
        'FunctionName', 'engineering_command_block', 'Parameters', 'CMD_CONFIG');
    add_block('simulink/Sinks/To Workspace', [mn '/Command log'], 'VariableName', 'commandLog', ...
        'SaveFormat', 'Timeseries');
    add_line(mn, 'CarSim/1', 'Vehicle log/1');
    add_line(mn, 'CarSim/1', 'Measured signals/1');
    add_line(mn, 'Measured signals/1', 'Joint estimator/1');
    add_line(mn, 'Joint estimator/1', 'Joint log/1');
    add_line(mn, 'CarSim/1', 'Probe speeds/1');
    add_line(mn, 'Joint estimator/1', 'Probe eligibility/1');
    add_line(mn, 'Probe speeds/1', 'Feedback/1');
    add_line(mn, 'Probe eligibility/1', 'Feedback/2');
    add_line(mn, 'Feedback/1', 'Causal feedback/1');
    add_line(mn, 'Causal feedback/1', 'Commands/1');
    add_line(mn, 'Commands/2', 'Command log/1');
    add_line(mn, 'Commands/1', 'CarSim/1');
    poseSel = zeros(3, numel(ex));
    poseSel(1, find(ex == "Xcg_TM")) = 1;
    poseSel(2, find(ex == "Ycg_TM")) = 1;
    poseSel(3, find(ex == "Yaw")) = 1;
    add_block('simulink/Math Operations/Gain', [mn '/Measured pose'], 'Gain', mat2str(poseSel), ...
        'Multiplication', 'Matrix(K*u)');
    add_line(mn, 'CarSim/1', 'Measured pose/1');
    add_block('simulink/Signal Routing/Mux', [mn '/Controller inputs'], 'Inputs', '3');
    add_line(mn, 'Measured signals/1', 'Controller inputs/1');
    add_line(mn, 'Joint estimator/1', 'Controller inputs/2');
    add_line(mn, 'Measured pose/1', 'Controller inputs/3');
    add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function', [mn '/MPC'], 'FunctionName', ...
        'basic_mpc_block', 'Parameters', 'CMD_CONFIG,MPC_CONFIG,PRED_MODEL');
    add_line(mn, 'Controller inputs/1', 'MPC/1');
    add_line(mn, 'MPC/1', 'Feedback/3');
    add_block('simulink/Sinks/To Workspace', [mn '/MPC log'], 'VariableName', 'controlLog', 'SaveFormat', ...
        'Timeseries');
    add_line(mn, 'MPC/2', 'MPC log/1');

    set_param(mn, 'SolverType', 'Fixed-step', 'Solver', 'ode4', 'FixedStep', num2str(vehicleStep, '%.15g'), ...
        'StartTime', '0', 'StopTime', num2str(s.stop), 'ReturnWorkspaceOutputs', 'on', 'SignalLogging', 'off');
    save_system(mn, fullfile(folder, [mn '.slx']));
    write_json(fullfile(folder, 'submitted.json'), struct('scenario', s, 'exports', ex, 'imports', im, ...
        'onlineSensors', sensors, 'controlPoseSensors', ["Xcg_TM", "Ycg_TM", "Yaw"]));
    global MPC_CALLBACK_TIME;
    MPC_CALLBACK_TIME = zeros(round(s.stop*1000)+1, 6);
    timer = tic;
    so = sim(mn);

    wall = toc(timer);
    global JOINT COMMANDS CONTROL;
    result = struct('vehicle', so.vehicleLog, 'commands', so.commandLog, 'joint', so.jointLog, 'scenario', ...
        s, 'exports', ex, 'imports', im, 'wall_s', wall, 'events', {JOINT.eventLog}, 'commandEvents', ...
        {COMMANDS.eventLog}, 'maxJointStep_s', JOINT.maxTime);
    writematrix(MPC_CALLBACK_TIME, fullfile(folder, 'callback_seconds.csv'));
    result.callback_seconds = MPC_CALLBACK_TIME;
    result.control = so.controlLog;
    result.controlEvents = CONTROL.eventLog;
    result.maxControlStep_s = CONTROL.maxTime;
    result.referencePath = CONTROL.path;
    result.referenceOrigin = CONTROL.origin;
    save(fullfile(folder, 'raw.mat'), 'result', '-v7.3');
    cn = {'t', 'controlTime', 'delta', 'ey', 'epsi', 's', 'kappaRef', 'exitflag', 'primal', 'slackR', ...
        'slackBeta', 'fallback', 'learnedUsed', 'muUsed', 'CfUsed', 'CrUsed', 'predAlpha', 'predKappa', ...
        'predR', 'beta', 'cpu', 'muReady', 'Cready'};
    writetable(array2table([so.controlLog.Time, so.controlLog.Data], 'VariableNames', cn), fullfile(folder, ...
        'mpc.csv'));
    write_json(fullfile(folder, 'control_events.json'), struct('events', {CONTROL.eventLog}, 'maxTime', ...
        CONTROL.maxTime));
    write_json(fullfile(folder, 'reference.json'), struct('path', CONTROL.path, 'origin', CONTROL.origin, ...
        'definition', 'Double lane change anchored at the first MPC update'));
    writetable(array2table([so.vehicleLog.Time, so.vehicleLog.Data], 'VariableNames', cellstr(["t", ex])), ...
        fullfile(folder, 'native.csv'));
    names = {'t', 'mu', 'Kscale', 'Cf', 'Cr', 'muReady', 'Cready', 'epoch', 'muAccept', 'Caccept', ...
        'Celigible', 'muEligible', 'probeEligible', 'muActive', 'kappaF', 'kappaR', 'lateralUtil', 'state', ...
        'Cepoch', 'muAge', 'Cage', 'muRejected', 'Cblocks'};
    writetable(array2table([so.jointLog.Time, so.jointLog.Data], 'VariableNames', names), fullfile(folder, ...
        'joint.csv'));
    names = {'t', 'steerInput1', 'steerInput2', 'throttle', 'pressure_MPa', 'rearL_MPa', 'rearR_MPa', ...
        'slip', 'slipForecast', 'slipDerivative', 'releaseLatched', 'pressureType', 'pulseStart', ...
        'nextRequest', 'requestPending', 'probeEligible', 'eligibleTime'};
    writetable(array2table([so.commandLog.Time, so.commandLog.Data], 'VariableNames', names), ...
        fullfile(folder, 'commands.csv'));
    write_json(fullfile(folder, 'joint_events.json'), struct('events', {JOINT.eventLog}, 'coreMuEvents', ...
        {JOINT.muCore.eventLog}, 'maxJointStep_s', JOINT.maxTime, 'maxMuStep_s', JOINT.muCore.maxTime, ...
        'maxCStep_s', JOINT.cCore.maxTime));
    write_json(fullfile(folder, 'command_events.json'), struct('events', {COMMANDS.eventLog}));

    status = 'INCOMPLETE';
    if abs(so.vehicleLog.Time(end)-s.stop) < 1e-9
        status = 'COMPLETE';
    end
    write_json(fullfile(folder, 'commit.json'), struct('status', status, 'wall_s', wall, 'endTime', ...
        so.vehicleLog.Time(end), 'id', id));
    assert(strcmp(status, 'COMPLETE'), 'Integration did not reach configured stop time');
    fprintf('%s  t=%.3f s  wall=%.1f s\n', id, so.vehicleLog.Time(end), wall);
end

function close_model(mn)
    close_system(mn, 0);
    clear vs_sf;
end

function write_text(f, x)
    fid = fopen(f, 'wt');
    assert(fid > 0);
    cl = onCleanup(@()fclose(fid));
    fprintf(fid, '%s', x);
end

function write_json(f, x)
    write_text(f, jsonencode(x, 'PrettyPrint', true));
end

function joint_sensor_block(b)
    b.NumDialogPrms = 4;
    b.NumInputPorts = 1;
    b.NumOutputPorts = 1;
    b.SetPreCompInpPortInfoToDynamic;
    b.SetPreCompOutPortInfoToDynamic;
    b.InputPort(1).Dimensions = 18;
    b.InputPort(1).DirectFeedthrough = true;
    b.OutputPort(1).Dimensions = 22;
    b.SampleTimes = [.001 0];
    b.RegBlockMethod('InitializeConditions', @init);
    b.RegBlockMethod('Outputs', @outputs);
end

function init(b)
    global JOINT JOINT_T JOINT_Z;
    JOINT = JointIdentifier(b.DialogPrm(1).Data, b.DialogPrm(2).Data, b.DialogPrm(3).Data, ...
        b.DialogPrm(4).Data);
    JOINT_T = -inf;
    JOINT_Z = zeros(22, 1);
end

function outputs(b)
    global MPC_CALLBACK_TIME;
    cbtime = tic;
    global JOINT JOINT_T JOINT_Z;
    if b.CurrentTime > JOINT_T
        JOINT_Z = JOINT.step(b.CurrentTime, b.InputPort(1).Data);
        JOINT_T = b.CurrentTime;
    end
    b.OutputPort(1).Data = JOINT_Z;
    cbsecs = toc(cbtime);
    ci = 1+round(b.CurrentTime*1000);
    MPC_CALLBACK_TIME(ci, 1) = MPC_CALLBACK_TIME(ci, 1)+cbsecs;
    MPC_CALLBACK_TIME(ci, 4) = MPC_CALLBACK_TIME(ci, 4)+1;
end

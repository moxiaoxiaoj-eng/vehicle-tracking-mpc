function basic_mpc_block(b)
    b.NumDialogPrms = 3;
    b.NumInputPorts = 1;
    b.NumOutputPorts = 2;
    b.SetPreCompInpPortInfoToDynamic;
    b.SetPreCompOutPortInfoToDynamic;
    b.InputPort(1).Dimensions = 43;
    b.InputPort(1).DirectFeedthrough = true;
    b.OutputPort(1).Dimensions = 1;
    b.OutputPort(2).Dimensions = 22;
    b.SampleTimes = [.001 0];
    b.RegBlockMethod('InitializeConditions', @init);
    b.RegBlockMethod('Outputs', @outputs);
end

function init(b)
    global CONTROL;
    CONTROL = BasicMPC(b.DialogPrm(1).Data, b.DialogPrm(2).Data, b.DialogPrm(3).Data);
end

function outputs(b)
    global MPC_CALLBACK_TIME;
    cbtime = tic;
    global CONTROL JOINT;
    z = CONTROL.step(b.CurrentTime, b.InputPort(1).Data, JOINT);
    b.OutputPort(1).Data = z(2);
    b.OutputPort(2).Data = z;
    cbsecs = toc(cbtime);
    ci = 1+round(b.CurrentTime*1000);
    MPC_CALLBACK_TIME(ci, 2) = MPC_CALLBACK_TIME(ci, 2)+cbsecs;
    MPC_CALLBACK_TIME(ci, 5) = MPC_CALLBACK_TIME(ci, 5)+1;
end

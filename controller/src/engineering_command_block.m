function engineering_command_block(b)
    b.NumDialogPrms = 1;
    b.NumInputPorts = 1;
    b.NumOutputPorts = 2;
    b.SetPreCompInpPortInfoToDynamic;
    b.SetPreCompOutPortInfoToDynamic;
    b.InputPort(1).Dimensions = 5;
    b.InputPort(1).DirectFeedthrough = true;
    b.OutputPort(1).Dimensions = 6;
    b.OutputPort(2).Dimensions = 16;
    b.SampleTimes = [.001 0];
    b.RegBlockMethod('InitializeConditions', @init);
    b.RegBlockMethod('Outputs', @outputs);
end

function init(b)
    global COMMANDS;
    COMMANDS = EngineeringCommands(b.DialogPrm(1).Data);
end

function outputs(b)
    global MPC_CALLBACK_TIME;
    cbtime = tic;
    global COMMANDS;
    [u, z] = COMMANDS.step(b.CurrentTime, b.InputPort(1).Data);
    b.OutputPort(1).Data = u;
    b.OutputPort(2).Data = z;
    cbsecs = toc(cbtime);
    ci = 1+round(b.CurrentTime*1000);
    MPC_CALLBACK_TIME(ci, 3) = MPC_CALLBACK_TIME(ci, 3)+cbsecs;
    MPC_CALLBACK_TIME(ci, 6) = MPC_CALLBACK_TIME(ci, 6)+1;
end

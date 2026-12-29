function QSC = new_OrbitalPerturbations(tStart, tInt, tSpan, startPos, startVel, inputArray)



tInt = (tInt(1)*86400)+(tInt(2)*3600)+(tInt(3)*60)+(tInt(4));
tSpan = ((tSpan(3)*86400)+(tSpan(4)*3600)+(tSpan(5)*60)+(tSpan(6)))-((tStart(3)*86400)+(tStart(4)*3600)+(tStart(5)*60)+(tStart(6)));

% Pulling Ephemeris Info & ODE Inputs
odeTime = (0:tInt:tSpan)'; % finding integrating time span for ode
ephTime = tStart(ones(length(odeTime),1), :);
for i = 1:length(odeTime)
    ephTime(i,6) = ephTime(i,6) + ((i-1)*tInt);
end
ephTime = juliandate(ephTime); % Creating array of individual ephemeris times 

sunPos = planetEphemeris(ephTime,'Earth','Sun'); % Position of sun relative to Earth at all time indices
moonPos = planetEphemeris(ephTime,'Earth','Moon'); % Position of moon relative to Earth at all time indices

clear i ephTime;

initCond = [startPos;startVel]; % Setting initial conditions

% Integrating ODE

[~,QSC] = ode89(@(t,q) purtOrbit(t,q,inputArray,odeTime,sunPos,moonPos), odeTime, initCond); 

end





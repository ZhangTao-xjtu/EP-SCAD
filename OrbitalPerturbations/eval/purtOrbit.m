% Purturbed Orbit Function
function qdot = purtOrbit(t,q,inputArray,odeTime,sunPosArray,moonPosArray)
    % Pulling misc variables from inputArray
    muEarth = inputArray(1);
    ScMass = inputArray(2);
    angSpeedEarth = inputArray(3);
    ScCD = inputArray(4);
    ScDragArea = inputArray(5);      % Should hard code some values in here
    EarthRadAvg = inputArray(6);
    J2Earth = inputArray(7);
    cLight = inputArray(8);
    muMoon = inputArray(9);
    muSun = inputArray(10);
    RadiationIntensity = inputArray(11);
    solPCoeff = inputArray(12);
    solPArea = inputArray(13);

    % Pulling R and V vector from input q
    R = [q(1);q(2);q(3)]; % vector position
    x = R(1); y = R(2); z = R(3); % x,y,z components of position
    r = vecnorm(R); % magnitude of position
    V = [q(4);q(5);q(6)]; % vector of velocity
    v = vecnorm(V); % magnitude of velocity

    % Finding current index # for ephemeris data
    [~,ephIndex]=min(abs(odeTime-t));

    SunPos = sunPosArray(ephIndex,:)'; % Sun wrt Earth
    sunPos = vecnorm(SunPos);
    RSun = SunPos - R; % Sun wrt SC
    rSun = vecnorm(RSun);
    MoonPos = moonPosArray(ephIndex,:)'; % Moon wrt Earth
    moonPos = vecnorm(MoonPos);
    RMoon = MoonPos - R; % Moon wrt SC
    rMoon = vecnorm(RMoon);

    % ----------------------------------

    % All accelerations computed in [km/s^2]

    % Gravitational acceleration from Earth
    a = -(muEarth/(r^3))*R; % Keplerian acceleration from Earth

    % Gravitational acceleration from Moon
    MoonA = muMoon*((RMoon/(rMoon^3)) - (MoonPos/(moonPos^3)));
    a = a + MoonA; % [Comment if undesired] added 3rd body lunar acceleration

    % Gravitational acceleration from Sun
    SunA = muSun*((RSun/(rSun^3)) - (SunPos/(sunPos^3)));
    a = a + SunA; % [Comment if undesired] added 3rd body solar acceleration

    % Atmospheric Drag
    VrelAtm = V - cross(angSpeedEarth*[0;0;1],R); % Velocity relative to atmosphere's air (due to Earths rotation)
    rho = (atmosphere((vecnorm(R)-EarthRadAvg))) * 1000^3; % Air density at altitude (USSA76) in [kg/km^3]
    Drag = (-0.5 *rho*vecnorm(VrelAtm)*ScCD*ScDragArea)*VrelAtm;
    DragA = Drag/ScMass;
    a = a + DragA; % [Comment if undesired] added atmospheric acceleration

    % Earth Oblateness (J2)
    J2A = [ (x/r)*(5*((z^2)/(r^2))-1)  ; ...
            (y/r)*(5*((z^2)/(r^2))-1)  ; ...
            (z/r)*(5*((z^2)/(r^2))-3) ];
    J2A = (3*J2Earth*muEarth*(EarthRadAvg^2))/(2*(r^4)) * J2A;
    a = a + J2A; % [Comment if undesired] added oblateness acceleration

    % Solar Pressure
    solPTheta = acos(( (dot(RSun,R))/(rSun*r) ));
    solPTheta1 = acos(EarthRadAvg/r);
    solPTheta2 = acos(EarthRadAvg/rSun);
    if (solPTheta1 + solPTheta2) <= solPTheta
        shadow = 0;
    else
        shadow = 1;
    end
    SolarPressure = ((-shadow*RadiationIntensity*solPCoeff*solPArea)/(cLight*ScMass));
    SolPA = SolarPressure*(RSun/rSun);
    a = a + SolPA; % [Comment if undesired] added solar pressure acceleration

    % Relativistic Acceleration
    RelA = (muEarth/((cLight^2)*(r^3)))*(((4*muEarth/r)-v^2)*R+(4*dot(R,V)*V));
    a = a + RelA; % [Comment if undesired] added relativistic acceleration

    % ----------------------------------

    % Sending new velocity & acceleration data into loop
    qdot = [q(4);q(5);q(6);a(1);a(2);a(3)];
end

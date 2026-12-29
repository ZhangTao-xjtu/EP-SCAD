function inputArray = paraset(EarthRadAvg)

ScMass = 451378; % [kg]
ScCD = 1.8; % Drag coefficient of spacecraft
ScDragArea = 2040.50; % Area inducing drag [m^2]
solPArea = 1500; % Solar Pressure Area [m^2]
solPCoeff = 1.8; % Radiation pressure coefficient

%% ===================== DO NOT EDIT =================================
% Adjusting inputs
muEarth = (3.986004418e14)/(1e9); % [km^3/s^2]
angSpeedEarth = 7.2921159e-5; % Rotation speed of Earth [rad/s]
J2Earth = 0.00108263; % J2 constant of Earth

muMoon = (4.9048695e12)/(1e9); % [km^3/s^2]
muSun = (1.32712440018e20)/(1e9); % [km^3/s^2]

cLight = 299792.458; % Speed of light in [km/s]
RadiationIntensity = 1367; % Radiation intensity [W/m^2] (m in W cancels with denominator)

solPArea = solPArea/(1e6);
ScDragArea = ScDragArea/(1e6); % Converting to [km^2]



inputArray = [muEarth; ScMass; angSpeedEarth; ScCD; ScDragArea; ...
              EarthRadAvg; J2Earth; cLight; muMoon; muSun; ...
              RadiationIntensity; solPCoeff; solPArea];

end

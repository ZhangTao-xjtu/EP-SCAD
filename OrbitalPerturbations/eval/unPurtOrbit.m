% Unpurturbed Orbit Function
function qdot = unPurtOrbit(~,q,muEarth)
    % Pulling R and V vector from input q
    R = [q(1);q(2);q(3)];
    % V = [q(4);q(5);q(6)];

% ----------------------------------
    % Gravitational force from Earth
    rEarth = vecnorm(R);
    a = -(muEarth/(rEarth^3))*R;
% ----------------------------------

    % Sending new velocity & acceleration data into loop
    qdot = [q(4);q(5);q(6);a(1);a(2);a(3)];
end
 function [Pmax,ksq] = CollisionProbability(r1,v1,cov1,r2,v2,cov2,rA)  

covsum = cov1(1:3,1:3) + cov2(1:3,1:3);

if size(r1,1)==3
  r1 = r1';
  v1 = v1';
  r2 = r2';
  v2 = v2';
end

% Construct relative encounter frame
r = r2 - r1;
v = v2 - v1;
h = cross(r,v);

y = v / vecnorm(v);
z = h / vecnorm(h);
x = cross(y,z);

% Transformation matrix from ECI to relative encounter plane
eciToEnc = [x; y; z];

% Transform combined ECI covariance into encounter frame  
covsumEnc = eciToEnc * covsum * eciToEnc';
rEnc = eciToEnc*r';
rxz = rEnc([1 3]);

% Projection onto xz-plane in the relative encounter frame
Cxz = covsumEnc([1 3],[1 3]);
Cd = det(Cxz);
s = r([1 3]);

% Center of primary in the relative encounter plane
x0sq = dot(r,r);

% scaling factor for covariance for max probability
ksq = rxz'/Cxz*rxz; % factor of 2 difference from reference

if vecnorm(r)<rA
  Pmax = 1;
  return;
end

Pmax = rA.^2/exp(1)*sqrt(Cd)/x0sq/Cxz(2,2);



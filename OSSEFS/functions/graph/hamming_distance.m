function [ Dist ] = hamming_distance( X,Xtrain )

% Function calculates Hamming distances of elements in set X from elements in set Xtrain. Distances of objects are returned as matrix Dist

% X - set of objects we are comparing N1xD

% Xtrain - set of objects to which X objects are compared N2xD

% Dist - matrix of distances between X and Xtrain objects N1xN2

% N1 - number of elements in X

% N2 - number of elements in Xtrain

% D - number of features (key words)

N1 = size(X,1);

N2 = size(Xtrain,1);

Dist = zeros(N1,N2);

D1 = size(X,2);

for i=1:N1

    for j=1:N2

        temp_matrix = xor(X(i,1:D1),Xtrain(j,1:D1));

        Dist(i,j) = sum(temp_matrix);

    end

end

end

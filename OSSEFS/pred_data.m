function ypre = pred_data(xtest, node, localmean, localvar, Total_Para)

x = xtest';
[X_Dim, KK] = size(x);
Y_Dim = 6;
ypre = zeros(Y_Dim,KK);

for k = 1:KK
    temp = localvar-sum(localmean.^2,1)';
    localgama = temp./(sum((repmat(x(:,k),1,node)-localmean).^2,1)'+temp+0.00001);
    lemta = localgama./(sum(localgama)+0.00001);
    xe = [1;x(:,k)];
    temp=zeros(Y_Dim,1);
    for i = 1:node
        temp = temp+lemta(i,1)*Total_Para((i-1)*(X_Dim+1)+1:i*(X_Dim+1),:)'*xe;
    end
    ypre(:,k) = temp;
end

end


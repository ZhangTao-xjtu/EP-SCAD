function [yctest, R2, RMSE, NDEI] = pred_AnYa(xtest, y, node, localmean, localvar, Total_Para)

x = xtest';
y = y';
[X_Dim, KK] = size(x);
[Y_Dim, ~] = size(y);
yctest = zeros(Y_Dim,KK);

for k = 1:KK
    temp = localvar-sum(localmean.^2,1)';
    localgama = temp./(sum((repmat(x(:,k),1,node)-localmean).^2,1)'+temp+0.00001);
    lemta = localgama./(sum(localgama)+0.00001);
    xe = [1;x(:,k)];
    temp=zeros(Y_Dim,1);
    for i = 1:node
        temp = temp+lemta(i,1)*Total_Para((i-1)*(X_Dim+1)+1:i*(X_Dim+1),:)'*xe;
    end
    yctest(:,k) = temp;
end

%%%%%%%%%%%% 评价指标 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
R2 = zeros(1,6);
RMSE = zeros(1,6);
NDEI = zeros(1,6);
for i = 1:6

    R2(1,i) = 1 - (sum((y(i,:)- yctest(i,:)).^2) / sum((y(i,:) - mean(y(i,:))).^2));
    RMSE(1,i) = sqrt(mse(y(i,:) - yctest(i,:)));
    NDEI(1,i) = (RMSE(1,i))/std(y(i,:));

end


end


%% smooth asperity boundaries to avoid weird kinks 
windowWidth = 7;
polynomialOrder = 2;

for k=1:length(Dasp)

    smoothX = sgolayfilt(Dasp{k}, polynomialOrder, windowWidth);
    smoothY = sgolayfilt(Zasp{k}, polynomialOrder, windowWidth);
    asp_boundary1 = [smoothX' smoothY'];
    
    PG = polyshape(asp_boundary1(:,1),asp_boundary1(:,2));
    [X, Y] = centroid(PG);
    center_asp1 = [X Y];  %center asperity on centroid
    asp_boundary{k} = asp_boundary1 - repmat(center_asp1,size(asp_boundary1,1),1);
    asp_boundary{k} = asp_boundary{k}*scale_asp(k);
    patch_centers{k} = [D_centers' centerz] - repmat(center_asp1,length(D_centers),1);
    
    %original asperity size, R, based on coseismic slip area
    R1 = mean(sqrt((asp_boundary{k}(:,1)).^2 + (asp_boundary{k}(:,2)).^2));
    R(k) = R1*1000; %convert to m

end


%This script builds a patch model (pm) for the fault using the geometric
%parameters defined below. 

faults=[length_fault W W dip strike  centerx centery];
    
    
pm=[];
pmss=[];
pmds=[];

for k=1:size(faults,1)

    %specify components of slip to be calculate ([strike-slip,dip-slip,opening]) -- e.g. [0 1 0] means dip slip only
    dis_geom  = [faults(k,:), [1 1 0]];
  
    
    pm1=patchfault(dis_geom(1,1:7),nhe,nve);

    %% Create slip patches
    for j=1:nhe
        pm = [pm; pm1(1+nve*(j-1):nve*j,:)];
    end %j

end





%calculate patch centers
strike=90-pm(:,5);
centerx=pm(:,6)-.5*pm(:,2).*cos(pm(:,4)*pi/180).*cos(strike*pi/180);
centery=pm(:,7)+.5*pm(:,2).*cos(pm(:,4)*pi/180).*sin(strike*pi/180);
centerz=pm(:,3)-.5*pm(:,2).*sin(pm(:,4)*pi/180);
centers=[centerx';centery';-centerz'];
centers = centers - repmat(mean(centers,2),1,size(centers,2));
D_centers = sign(centers(2,:)).*sqrt(centers(1,:).^2 + centers(2,:).^2);




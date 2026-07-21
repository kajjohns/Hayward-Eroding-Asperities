

%% find extent of astperity at time T1 
T = Ts(1);  %first time
T1 = T-dT;


asp_scale = sqrt(max(0, 1-T1.*rc(1)./R(1)))*ratescale;
asp_boundary_1 = asp_scale*asp_boundary{1};
asp_index =  inpoly(patch_centers{1},asp_boundary_1);  %asperity for first time

for k=2:num_asperities

    asp_scale = sqrt(max(0, 1-T1.*rc(k)./R(k)))*ratescale;
    asp_boundary_1 = asp_scale*asp_boundary{k};
    asp_index1 =  inpoly(patch_centers{k},asp_boundary_1);  %asperity for first time
   
    asp_index = asp_index | asp_index1;

end

bslip = zeros(size(pm,1),1);
bslip(asp_index) = srate;  %m/yr, backslip rate
dtau_rate =  hm_mvp('mvp',gamb.hmat.id,bslip);
dtau = dtau_rate*T1; %accumulated stress (stressing rate times T1)


%contribution from co+afterslip
dtau_coafter =  costress;
 
%total stress load (co+after + interseismic cumulative stress)
%minus on dtau because this is backslip and the total forward slip will be
%srate*T - backslip_rate, so minus backslip rate is added to srate*T
dtau_1 = -dtau + dtau_coafter;

%increment of displacement due to far field load and co+after stress
rs = num(~asp_index);
s = gmres(@(x)mvp(x,gamb.hmat.id,rs,rs,~asp_index),-dtau_1(~asp_index),[],tol,maxit);
inc_slip = zeros(size(pm,1),1);
inc_slip(~asp_index)=s; %increment of forward slip
U1 = srate*T1 + inc_slip;  %srate*T1 to convert to displacement over time T1
U1(asp_index)=0;  %locked asperity




asp1 = asp_index;

%% second time
T2 = Ts(2);


asp_scale = sqrt(max(0, 1-T2.*rc(1)./R(1)))*ratescale;
asp_boundary_1 = asp_scale*asp_boundary{1};
asp_index =  inpoly(patch_centers{1},asp_boundary_1);  %asperity for first time

for k=2:num_asperities

    asp_scale = sqrt(max(0, 1-T2.*rc(k)./R(k)))*ratescale;
    asp_boundary_1 = asp_scale*asp_boundary{k};
    asp_index1 =  inpoly(patch_centers{k},asp_boundary_1);  %asperity for first time
   
    asp_index = asp_index | asp_index1;

end


asp2 = asp_index;

bslip = zeros(size(pm,1),1);
bslip(asp_index) = srate;  %m/yr, backslip rate
dtau_rate =  hm_mvp('mvp',gamb.hmat.id,bslip);
dtau = dtau_rate*T2; %accumulated stress (stressing rate times T2)

 
%total stress load (co+after + interseismic cumulative stress)
%minus on dtau because this is backslip and the total forward slip will be
%srate*T - backslip_rate, so minus backslip rate is added to srate*T
dtau_2 = -dtau + dtau_coafter;

%increment of displacement due to far field load and co+after stress
rs = num(~asp_index);
s = gmres(@(x)mvp(x,gamb.hmat.id,rs,rs,~asp_index),-dtau_2(~asp_index),[],tol,maxit);
inc_slip = zeros(size(pm,1),1);
inc_slip(~asp_index)=s; %increment of forward slip
U2 = srate*T2 + inc_slip;  %srate*T2 to convert to displacement over time T2
U2(asp_index)=0;  %locked asperity



%difference and divide by time increment to get average creep rate over
%time interval
creep_rates(:,1) = (U2 - U1)/dT;
U_prev = U2;
U_all = U2;
asp_indices = asp2;

for loop=3:length(Ts)

    %% third time
    T3 = Ts(loop) ;
    
    
     
    asp_scale = sqrt(max(0, 1-T3.*rc(1)./R(1)))*ratescale;
    asp_boundary_1 = asp_scale*asp_boundary{1};
    asp_index =  inpoly(patch_centers{1},asp_boundary_1);  %asperity for first time
    
    for k=2:num_asperities
    
        asp_scale = sqrt(max(0, 1-T3.*rc(k)./R(k)))*ratescale;
        asp_boundary_1 = asp_scale*asp_boundary{k};
        asp_index1 =  inpoly(patch_centers{k},asp_boundary_1);  %asperity for first time
       
        asp_index = asp_index | asp_index1;
    
    end


    asp3 = asp_index;
    
    %asp_index =  coslip>co3;  %asperity for first time
    bslip = zeros(size(pm,1),1);
    bslip(asp_index) = srate;  %m/yr, backslip rate
    dtau_rate =  hm_mvp('mvp',gamb.hmat.id,bslip);
    dtau = dtau_rate*T3; %accumulated stress (stressing rate times T3)
    
     
    %total stress load (co+after + interseismic cumulative stress)
    %minus on dtau because this is backslip and the total forward slip will be
    %srate*T - backslip_rate, so minus backslip rate is added to srate*T
    dtau_3 = -dtau + dtau_coafter;
    
    %increment of displacement due to far field load and co+after stress
    rs = num(~asp_index);
    s = gmres(@(x)mvp(x,gamb.hmat.id,rs,rs,~asp_index),-dtau_3(~asp_index),[],tol,maxit);
    inc_slip = zeros(size(pm,1),1);
    inc_slip(~asp_index)=s; %increment of forward slip
    U3 = srate*T3 + inc_slip;  %srate*T3 to convert to displacement over time T3
    U3(asp_index)=0;  %locked asperity
    
    creep_rates(:,end+1) = (U3 - U_prev)/dT;
    U_all(:,end+1) = U3;
    
    asp_indices(:,end+1) =  asp3;

    U_prev = U3;
    
    fprintf('Completed model time %.1f years after the earthquake.\n', T3);



end


Ts_avg = (Ts(1:end-1) + Ts(2:end))/2;

%% Plot creep rates 

figure

for loop=2:size(creep_rates,2)

subplot(7,4,loop)

imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(reshape(creep_rates(:,loop)*1000,nve,nhe)));
          colormap(jet)
%colorbar
axis equal
axis tight      
caxis([0 1.25*srate*1000])
set(gca,'fontsize',10)
title(num2str(1868+Ts_avg(loop)))

end


subplot(7,4,1)
imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(reshape(coslip,nve,nhe)));
          colormap(jet)
%colorbar
axis equal
axis tight      
set(gca,'fontsize',10)
title('1868, Coseismic Slip')




%% Plot accelerations

figure

for loop=2:size(creep_rates,2)-2

subplot(7,4,loop)

imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(1000*reshape(creep_rates(:,loop+2)-creep_rates(:,loop),nve,nhe)));
          colormap(jet)
%colorbar
axis equal
axis tight      
caxis([-2 2])
set(gca,'fontsize',10)
title(num2str(1868+Ts_avg(loop)))

end


subplot(7,4,1)
imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(reshape(coslip,nve,nhe)));
          colormap(jet)
%colorbar
axis equal
axis tight      
set(gca,'fontsize',10)
title('1868, Coseismic Slip')



%% Plot pre-2010 to post-2010 percent creep rate change
figure
pre_2010_creeprate = mean(creep_rates(:,21),2);
post_2010_creeprate = mean(creep_rates(:,25),2);

%pre_2010_creeprate = (U_all(:,22)-U_all(:,19))/(Ts_avg(22)-Ts_avg(19));
%post_2010_creeprate = (U_all(:,26)-U_all(:,23))/(Ts_avg(26)-Ts_avg(23));


percent_diff = (post_2010_creeprate-pre_2010_creeprate)./(.5*(post_2010_creeprate+pre_2010_creeprate));
%zero out locked area
percent_diff(asp_indices(:,25)) = 0;


load cmap
imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(reshape(percent_diff*100,nve,nhe)));
colormap(cmap)
colormap(slanCM('seismic'));
colorbar
caxis([-200 200])
axis equal
axis tight      
set(gca,'fontsize',10)
title('Percent change in creep rate (pre 2010 to post 2010)')
set(gca,'fontsize',15)

%plot boxes for slip histories (below)
hold on
plot([7 20 20 7 7],[13 13 2 2 13],'k','linewidth',1)
text(7,4,'Box 1')
plot([30 45 45 30 30],[8 8 2 2 8],'k','linewidth',1)
text(30,2,'Box 2')
ylim([0 15])


%% Plot slip histories in boxes corresponding with RES
figure
ind = (D_centers-D_centers(1))>5 & (D_centers-D_centers(1))<20 & centerz'>5  & centerz'<10;
trend = movmean(mean(creep_rates(ind,:)),4);  %a little bit of smoothing to avoid wiggles from numerial noise
plot(Ts_avg+1868,trend,'linewidth',2)
hold on
ind = (D_centers-D_centers(1))>30 & (D_centers-D_centers(1))<45 & centerz'>3  & centerz'<7;
trend = movmean(mean(creep_rates(ind,:)),4);  %a little bit of smoothing to avoid wiggles from numerial noise
plot(Ts_avg+1868,trend,'linewidth',2)
title('creep rates averaged within boxes')
set(gca,'fontsize',15)
grid on
legend('Box 1', 'Box 2')
xlabel('Year')
ylabel('Creep rate, m/yr')

figure
ind = (D_centers-D_centers(1))>5 & (D_centers-D_centers(1))<20 & centerz'>5  & centerz'<10;
slip = 100*(mean(U_all(ind,:))); slip = slip - interp1(Ts_avg+1868,slip,1983);
plot(Ts_avg+1868,slip,'linewidth',2)
hold on
ind = (D_centers-D_centers(1))>30 & (D_centers-D_centers(1))<70 & centerz'>1  & centerz'<6;
creep = U_all(ind,:); %creep(creep==0) = nan;
slip = 100*(nanmean(creep)); slip = slip - interp1(Ts_avg+1868,slip,1983);
plot(Ts_avg+1868,slip,'linewidth',2)
title('cumulative slip averaged within boxes')
set(gca,'fontsize',15)
grid on
legend('Box 1', 'Box 2')
xlabel('Year')
ylabel('Cumulative slip, cm')
xlim([1983 2020])

%% Plot slip histories

%surface creep
dists = D_centers(1:20*nve:end)-D_centers(1);

figure
hold on
C = colormap(hot);
step = floor(256/length(dists));
C = C(1:step:end,:);
depth = .25;

%plot relative to 1980;
j = (Ts(2:end)+1868)>1975
%j = (Ts(2:end)+1868)>1930
j = find(j);  j=j(1);

for k=1:length(dists)-1

    start = ceil(depth/pm(1,2));
    
    i = start+20*k*nve;
    plot(Ts(2:end)+1868,U_all(i,:)'-U_all(i,j)','color',C(k,:),'linewidth',1)

    
end

hold on
plot([1930 2040], [0 srate*(2040-1930)],'k:','linewidth',1)
xlim([1930 2035])
caxis([0 max(dists)])
grid on
h = colorbar;
set(get(h,'label'),'string','Distance from Pt. Pinole (km)');
xlabel('year')
ylabel('cumulative slip since 1930 (meters)')
set(gca,'fontsize',15)




figure
hold on
C = colormap(hot);
step = floor(256/length(dists));
C = C(1:step:end,:);
depth = .25;


for k=1:length(dists)-1

    start = ceil(depth/pm(1,2));
    
    i = start+20*k*nve;
    plot(Ts(2:end)+1868,movmean(creep_rates(i,:)',6),'color',C(k,:),'linewidth',1)

    
end

hold on
xlim([1930 2035])
caxis([0 max(dists)])
grid on
h = colorbar;
set(get(h,'label'),'string','Distance from Pt. Pinole (km)');
xlabel('year')
ylabel('surface creep rate (m/yr)')
set(gca,'fontsize',15)

%%plot surface creep rates
figure
hold on
for k=10:length(Ts_avg)
plot(D_centers(1:nve:end)-D_centers(1),creep_rates(1:nve:end,k))
end
legend(num2str(1868+Ts_avg(10:end)'))
title('surface creeprate')
grid on

figure
hold on
k=21;
plot(D_centers(1:nve:end)-D_centers(1),creep_rates(1:nve:end,k)*1000,'LineWidth',2)
k=25;
plot(D_centers(1:nve:end)-D_centers(1),creep_rates(1:nve:end,k)*1000,'LineWidth',2)
legend('2000','2018')
title('surface creeprate')
grid on
xlabel('Distance from Pt. Pinole (km)')
ylabel('creep rate, mm/yr')
set(gca,'fontsize',10)

figure
loop=21;
imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(reshape(creep_rates(:,loop)*1000,nve,nhe)));
colormap(jet)
%colorbar
axis equal
axis tight      
caxis([0 1.25*srate*1000])
set(gca,'fontsize',10)
title(num2str(1868+Ts_avg(loop)))

figure
loop=25;
imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),(reshape(creep_rates(:,loop)*1000,nve,nhe)));
colormap(jet)
%colorbar
axis equal
axis tight      
caxis([0 1.25*srate*1000])
set(gca,'fontsize',10)
title(num2str(1868+Ts_avg(loop)))

figure
loop2=25;
loop1=21;
diff = (reshape(creep_rates(:,loop2)*1000,nve,nhe))-(reshape(creep_rates(:,loop1)*1000,nve,nhe));
percent_diff = diff./(reshape(creep_rates(:,loop1)*1000,nve,nhe))*100;
imagesc(D_centers(1:nve:end)-D_centers(1),centerz(1:nve),percent_diff);
axis equal
axis tight      
colorbar
colormap(cmap)
caxis([-100 100])


figure
plot(creep_rates(:,loop1)*1000,creep_rates(:,loop2)*1000,'.')
axis equal
xlim([0 20])
ylim([0 20])


%Creep rates at repeater depths
ind = centerz>4 & centerz<10;
figure
c = D_centers(ind)-D_centers(1);
scatter(creep_rates(ind,loop1)*1000,creep_rates(ind,loop2)*1000,10,c,'filled')
axis equal
xlim([0.01 20])
ylim([0 20])
cb = colorbar;
cb.Label.String = 'Distance From Pt. Pinole (km)';  % set label text
hold on
plot([0 20], [0 20],'k:','LineWidth',2)
grid on
set(gca,'fontsize',15)
xlabel('creep rate in 2000')
ylabel('creep rate in 2010')
title('Eroding Asperity Model Creep Rates at repeater depths (4-10 km)')
colormap(cool)


%surface creep rates
figure
c = D_centers(1:nve:end)-D_centers(1);
scatter(creep_rates(1:nve:end,loop1)*1000,creep_rates(1:nve:end,loop2)*1000,10,c,'filled')
axis equal
xlim([0.01 20])
ylim([0 20])
cb = colorbar;
cb.Label.String = 'Distance From Pt. Pinole (km)';  % set label text
hold on
plot([0 20], [0 20],'k:','LineWidth',2)
grid on
set(gca,'fontsize',15)
xlabel('creep rate in 2000')
ylabel('creep rate in 2010')
title('Eroding Asperity Model Surface Creep Rates')
colormap(cool)

%depth averaged rates


dx = 30;
x = 1:80;
for k=1:length(x)

    dist = D_centers-D_centers(1);
    ind = centerz'<12 & dist>(x(k)-dx/2) & dist(:,1)<(x(k)+dx/2);
   
    cr2000 = creep_rates(:,loop1)*1000;
    cr2010 = creep_rates(:,loop2)*1000;
    
    depth_avg_2000(k) = mean(cr2000(ind));
    depth_avg_2010(k) = mean(cr2010(ind));
end

figure
plot(x,depth_avg_2000)
hold on
plot(x,depth_avg_2010)

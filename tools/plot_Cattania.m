for loop = 1:num_asperities


    %Camilla rule
    dtau = deltaus(loop);
    mu = 3*10^10;  %pa
    
    %adjust mup for geometric factor 
    mup = .5*mu/(1-0.25);


    rc(loop) = pi*mup*srate./(4*dtau);  %m/yr
   

    figure
    hold on
    tf = R(loop)./rc(loop);
    ts = linspace(0,max(tf)+10);
   
    rs = sqrt(max(0, 1-ts.*rc(loop)./R(loop)))*ratescale;
    plot(ts,rs)
    

    xlabel('time since earthquake')
    ylabel('asperity radius normalized by original radius')
    ys = ylim;
    hold on
    title(['Asperity' num2str(loop)])
    grid on

end

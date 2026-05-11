function ouv_fig(nfig,lx,ly)
    
fig = figure(nfig);
colordef(fig,'none');
whitebg(fig,'w');
orient portrait;
set(fig,'papertype','a4letter');
set(fig,'units','centimeters','paperunits','centimeters');
set(fig,'paperposition',[1. 1. lx+4 ly+4]);
set(fig,'position',[1. 1. lx+4 ly+4]);
colormap(jet)
    
end    
